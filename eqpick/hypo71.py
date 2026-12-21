"""Run HYPO71PC and read its results.  No GUI code here.

The program is the HYPO71PC of Earthworm (source in third_party/hypo71pc, built by install.sh).  It takes stations, velocity
model, control card and phases from one input file, and its file names may have at most 14 characters, so it always runs as
'run' in a temporary folder.
"""
import os
import re
import shutil
import subprocess
import tempfile

PROGRAM = "Hypo71PC"

SUMMARY_RE = re.compile(
    r"^\s*(?P<date>\d{6})\s+(?P<hm>\d{4})\s+(?P<sec>\d+\.\d+)\s+"
    r"(?P<lad>\d+)(?P<lah>[-SN ])\s*(?P<lam>\d+\.\d+)\s+(?P<lod>\d+)(?P<loh>[-WE ])\s*(?P<lom>\d+\.\d+)\s+"
    r"(?P<depth>-?\d+\.\d+)\s+(?P<mag>-?\d+\.\d+)?\s*(?P<no>\d+)\s+(?P<gap>\d+)\s+(?P<dmin>\d+\.\d+)\s+(?P<rms>\d+\.\d+)\s+"
    r"(?P<erh>\S+)\s+(?P<erz>\S+)\s+(?P<qm>\S+)")

# the solution line above the station table; the summary line is only printed with 5 or more first motions (Fortran format 86)
SOLUTION_RE = re.compile(
    r"^ (?P<date>\d{6}).(?P<hm>[ \d]\d[ \d]\d)(?P<sec>[ \d.]{6})(?P<lad>[ \d]{3})-(?P<lam>[ \d.]{5})(?P<lod>[ \d]{4})-(?P<lom>[ \d.]{5}) "
    r"(?P<depth>[- \d.]{6}).(?P<mag>[- \d.]{6})(?P<no>[ \d]{3})(?P<dmin>[ \d]{3})(?P<gap>[ \d]{4})..(?P<rms>[ \d.]{5})"
    r"(?P<erh>.{5})(?P<erz>.{5}) (?P<qm>\S)")

STATION_RE = re.compile(r"^ {2}\S.{3}[ \d]{2}[ \d]\d\.\d\d[NS]")      # station line of the model file


def available():
    return shutil.which(PROGRAM) is not None


def _num(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def parse_summary(text):
    """The hypocentre line printed on the screen -> dict, or None when HYPO71 found no solution."""
    lines = text.splitlines()
    for pattern in (SUMMARY_RE, SOLUTION_RE):
        for i, ln in enumerate(lines):
            if "DATE" in ln and "ORIGIN" in ln and "LAT" in ln:
                for nxt in lines[i + 1:i + 4]:
                    m = pattern.match(nxt)
                    if m:
                        g = m.groupdict()
                        lat = int(g["lad"]) + float(g["lam"]) / 60.0
                        lon = int(g["lod"]) + float(g["lom"]) / 60.0
                        if g.get("lah") == "S" or "LAT S" in ln:
                            lat = -lat
                        if g.get("loh") == "W" or "LONG W" in ln:
                            lon = -lon
                        d, hm = g["date"], g["hm"].replace(" ", "0")
                        return dict(date=f"20{d[:2]}-{d[2:4]}-{d[4:6]}", time=f"{hm[:2]}:{hm[2:]}:{float(g['sec']):05.2f}",
                                    lat=lat, lon=lon, lat_text=f"{int(g['lad'])}°{g['lam'].strip()}'", lon_text=f"{int(g['lod'])}°{g['lom'].strip()}'",
                                    depth=float(g["depth"]), mag=_num(g["mag"]), n=int(g["no"]), gap=int(g["gap"]),
                                    dmin=float(g["dmin"]), rms=float(g["rms"]), erh=_num(g["erh"]), erz=_num(g["erz"]),
                                    qm=g["qm"], raw=nxt.strip())
    return None


def parse_residuals(prt):
    """Station table of the print file -> list of dicts (sta, dist, az, prmk, pres, pwt, srmk, sres, swt)."""
    lines = prt.splitlines()
    for i, ln in enumerate(lines):
        if re.match(r"^\s+STN\s+DIST\s+AZM\s+AIN\s+PRMK", ln):
            cols, prev = [], 0
            for m in re.finditer(r"\S+", ln):
                cols.append((m.group(), prev, m.end()))
                prev = m.end()
            out = []
            for row in lines[i + 1:]:
                if not row.strip():
                    break
                rec = {name: row[a:b].strip() for name, a, b in cols}
                if _num(rec.get("DIST")) is None:          # the table is followed by the next block, without a blank line
                    break
                out.append(dict(sta=rec.get("STN", ""), dist=_num(rec.get("DIST")), az=_num(rec.get("AZM")),
                                prmk=rec.get("PRMK", ""), pres=_num(rec.get("P-RES")), pwt=_num(rec.get("P-WT")),
                                srmk=rec.get("SRMK", ""), sres=_num(rec.get("S-RES")), swt=_num(rec.get("S-WT"))))
            return out
    return []


def control_card(model_file):
    """ZTR, XNEAR, XFAR, POS from the control card (the last non-blank line of the model file) or None."""
    try:
        lines = [ln for ln in open(model_file, encoding="latin-1").read().splitlines() if ln.strip()]
        v = [float(x) for x in lines[-1].split()[:4]]
        return dict(ztr=v[0], xnear=v[1], xfar=v[2], pos=v[3])
    except (OSError, ValueError, IndexError):
        return None


def deck(model, phases):
    """Text of the input file: stations and model, then the phases.  TEST(20)=0 switches the correction for station elevation off:
    the original HYPO71 has none, and the travel times of a model that starts at sea level do not include it."""
    lines = model.splitlines()
    lines.insert(1 if lines[0].startswith("HEAD") else 0, "RESET TEST(20)=0.")
    return "\n".join(lines) + "\n" + phases


def run(phase_file, model_file, timeout=60):
    """Locate the earthquake(s) in `phase_file`.  The print file is copied next to it as <name>.prt.
    -> dict(ok, error, summary, rows, prt)"""
    res = dict(ok=False, error="", summary=None, rows=[], prt="")
    if not available():
        res["error"] = "HYPO71PC was not found. Run install.sh again."
        return res
    for what, p in (("phase file", phase_file), ("station/model file", model_file)):
        if not os.path.isfile(p):
            res["error"] = f"The {what} was not found:\n{p}"
            return res
    with open(model_file, encoding="latin-1") as m, open(phase_file, encoding="latin-1") as p:
        text = deck(m.read(), p.read())
    with tempfile.TemporaryDirectory(prefix="hypo71_") as tmp:
        with open(os.path.join(tmp, "run.inp"), "w", encoding="latin-1") as f:
            f.write(text)
        try:                                           # it asks for four file names: input, print, punch and resume
            r = subprocess.run([PROGRAM], input=b"run.inp\nrun.prt\nrun.pun\nrun.res\n\n\n", cwd=tmp, capture_output=True, timeout=timeout)
        except subprocess.TimeoutExpired:
            res["error"] = f"HYPO71PC did not finish within {timeout} s."
            return res
        prt = os.path.join(tmp, "run.prt")
        if os.path.isfile(prt):
            with open(prt, encoding="latin-1") as f:
                res["prt"] = f.read()
            shutil.copy(prt, os.path.splitext(phase_file)[0] + ".prt")
    if r.returncode and not res["prt"]:
        res["error"] = "HYPO71PC stopped with an error:\n" + (r.stdout + r.stderr).decode("latin-1").strip()[-600:]
        return res
    res["summary"], res["rows"] = parse_summary(res["prt"]), parse_residuals(res["prt"])
    res["ok"] = res["summary"] is not None
    if not res["ok"]:
        res["error"] = "HYPO71 found no solution. Its last messages:\n" + "\n".join([ln for ln in res["prt"].splitlines() if ln.strip()][-6:])
    return res
