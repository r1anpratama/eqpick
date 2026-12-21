"""SAC file names, and picking in SAC's own window (ppk).  No GUI code here."""
import fnmatch
import os
import shutil
import subprocess

MAX_LINE = 900        # SAC's command buffer is 1001 characters


def available():
    return shutil.which("sac") is not None


def run(macro, folder):
    """Run the SAC commands in the folder -> CompletedProcess"""
    return subprocess.run(["sac"], input="\n".join(macro) + "\n", cwd=folder, capture_output=True, text=True, errors="replace")


def parse_name(fname):
    """TW.ANP.10.HHZ.SAC -> (net, sta, loc, chan) or None."""
    parts = fname.split(".")
    return tuple(parts[:4]) if len(parts) >= 5 else None


def component_of(chan):
    c = chan[-1:].upper()
    return "Z" if c == "Z" else "N" if c in "N1" else "E" if c in "E2" else "?"


def scan_folder(folder, pattern="*.SAC"):
    """-> sorted list of (filename, station, component)"""
    out = []
    for f in sorted(os.listdir(folder)):
        if fnmatch.fnmatch(f, pattern) and os.path.isfile(os.path.join(folder, f)):
            p = parse_name(f)
            out.append((f, p[1] if p else f, component_of(p[3]) if p else "?"))
    return out


def group_key(fname):
    """station + location, e.g. 'ELD.10' (some stations have two sensors)."""
    p = parse_name(fname)
    return f"{p[1]}.{p[2]}" if p else fname


def chunk_lines(prefix, names, first_prefix=None):
    lines, cur, cur_prefix = [], "", first_prefix or prefix
    for n in names:
        if cur and len(cur_prefix) + len(cur) + len(n) + 2 > MAX_LINE:
            lines.append(cur_prefix + cur)
            cur, cur_prefix = "", prefix
        cur += " " + n
    if cur:
        lines.append(cur_prefix + cur)
    return lines


def ppk_macro(files, hpf, band=None):
    """The filter only changes what is shown: 'wh' writes the headers with the picks, not the data."""
    m = chunk_lines("r more", files, first_prefix="r") + ["rtrend", "rmean"]
    if band:
        low, high, zero = band
        kind = f"bandpass butter corners {low:g} {high:g}" if low and high else f"highpass butter corner {low:g}" if low else f"lowpass butter corner {high:g}"
        m.append(f"{kind} npoles 3 passes {2 if zero else 1}")
    return m + ["qdp off", "bg x", f"ohpf {hpf}", "ppk perplot 3 markall on", "chpf", "wh", "quit"]
