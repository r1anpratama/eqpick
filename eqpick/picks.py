"""Reading SAC files, storing picks, writing picks into SAC headers and HYPO71 pick files.
The HYPO71 line has the layout of SAC's own WHPF1 routine (src/eam/whpf1.c in github.com/LLNL/SAC2000).
"""
import array
import datetime as dt
import json
import math
import os
import struct
import sys

import numpy as np

UNSET = -12345.0

# pick type -> (float header index, character header offset, SAC header name)
PICK_TYPES = {"P": (8, 480, "a"), "S": (10, 488, "t0"), "F": (20, 568, "f")}


def _endian(head):
    for e in ("<", ">"):
        if struct.unpack(e + "i", head[304:308])[0] in (6, 7):
            return e
    raise ValueError("not a SAC file")


def read_sac(path, want_data=True):
    """-> (info dict, array('f') of samples or None)"""
    with open(path, "rb") as f:
        head = f.read(632)
        if len(head) < 632:
            raise ValueError("not a SAC file")
        end = _endian(head)
        fl = struct.unpack(end + "70f", head[:280])
        it = struct.unpack(end + "40i", head[280:440])
        npts = it[9]
        a = None
        if want_data:
            a = array.array("f")
            a.frombytes(f.read(4 * npts))
            if (end == ">") == (sys.byteorder == "little"):
                a.byteswap()
    picks = {name: fl[i] for i, _, name in PICK_TYPES.values() if fl[i] != UNSET}
    return dict(delta=fl[0], b=fl[5], npts=npts, picks=picks,
                ka=head[480:488].decode("ascii", "replace").strip(), kt0=head[488:496].decode("ascii", "replace").strip(),
                ref=tuple(it[:6]),
                sta=head[440:448].decode("ascii", "replace").strip()), a


def envelope(data, bins):
    """lowest and highest sample of every screen column"""
    edges = np.linspace(0, len(data), max(1, min(bins, len(data))), endpoint=False).astype(int)
    return np.minimum.reduceat(data, edges).tolist(), np.maximum.reduceat(data, edges).tolist()


def ref_datetime(ref):
    y, j, h, m, s, ms = ref
    return dt.datetime(y, 1, 1) + dt.timedelta(days=j - 1, hours=h, minutes=m, seconds=s, milliseconds=ms)


def clock(ref, t):
    d = ref_datetime(ref) + dt.timedelta(seconds=t)
    return d.strftime("%H:%M:%S.") + f"{d.microsecond // 10000:02d}"


# --------------------------------------------------------------------------
# writing into SAC headers (only the pick fields are touched)
# --------------------------------------------------------------------------
def kpkid(ptype, p):
    """SAC's pick id: onset, phase, direction, quality, e.g. 'IPU0' (blank direction -> 'IP 0')."""
    return f"{p.get('onset', 'I')}{ptype}{p.get('pol', '') or ' '}{p.get('w', 0)}"


def parse_kpkid(text, default=None):
    """'IPU0' / 'EP 2' -> dict(onset, pol, w); anything else -> default"""
    d = dict(default or {"onset": "I", "pol": "U", "w": 0})
    t = (text or "").ljust(4)
    if t[1] not in "PS":          # unset (-12345), a plain 'P' or any text SAC did not write: keep the defaults
        return d
    if t[0] in "IE":
        d["onset"] = t[0]
    if len(t.strip()) == 3 and t[2] in "01234":        # compact form such as 'IP1'
        d["pol"], d["w"] = "", int(t[2])
        return d
    if len(t) > 2 and t[2] in "UD+-":
        d["pol"] = t[2]
    elif len(t) > 2 and t[2] == " ":
        d["pol"] = ""
    if len(t) > 3 and t[3] in "01234":
        d["w"] = int(t[3])
    return d


def write_header_picks(path, picks):
    """picks: {'P': {'t':..,'onset':'I','pol':'U','w':0}, ...}.
    P, S and F that are missing from `picks` are reset to undefined; other header times (t1..t9 set by
    other SAC commands) are left alone."""
    with open(path, "r+b") as f:
        head = f.read(632)
        end = _endian(head)
        for ptype, (idx, kofs, _name) in PICK_TYPES.items():
            p = picks.get(ptype)
            f.seek(4 * idx)
            f.write(struct.pack(end + "f", p["t"] if p else UNSET))
            f.seek(kofs)
            # SAC writes the pick id into KA (P) and KT0 (S); F keeps its character header undefined
            label = kpkid(ptype, p) if (p and ptype in ("P", "S")) else "-12345"
            f.write(label.ljust(8)[:8].encode("ascii"))


# --------------------------------------------------------------------------
# store
# --------------------------------------------------------------------------
class PickStore:
    """picks[group] = {"ref": [y, j, h, m, s, ms], "sta": "CHKH", "picks": {"P": {...}, ...}}"""

    def __init__(self, path):
        self.path = path
        self.data = {}
        if os.path.isfile(path):
            with open(path, encoding="utf-8") as f:
                self.data = json.load(f)              # a damaged file must stop here: the next save would replace it

    def save(self, path=None):
        path = path or self.path
        with open(path + ".tmp", "w", encoding="utf-8") as f:
            json.dump(self.data, f, indent=1)
        os.replace(path + ".tmp", path)

    def get(self, group):
        return self.data.get(group, {}).get("picks", {})

    def set(self, group, sta, ref, ptype, t, onset="I", pol="", w=0):
        g = self.data.setdefault(group, {"sta": sta, "ref": list(ref), "picks": {}})
        g["picks"][ptype] = dict(t=round(float(t), 4), onset=onset, pol=pol, w=int(w))

    def remove(self, group, ptype):
        g = self.data.get(group)
        if g and ptype in g["picks"]:
            del g["picks"][ptype]
            if not g["picks"]:
                del self.data[group]

    def clear(self, group):
        self.data.pop(group, None)

    def count(self):
        return sum(1 for g in self.data.values() if "P" in g["picks"])


def load_copy(path, refs):
    """The picks in a saved copy.  refs = {station: reference times of its SAC files}: with other records the times would be wrong."""
    try:
        data = PickStore(path).data
        ok = data and all(
            tuple(g["ref"]) in refs.get(k, ()) and isinstance(g["sta"], str) and set(g["picks"]) <= set(PICK_TYPES)
            and all(math.isfinite(p["t"]) and p["onset"] in ("I", "E") and p["pol"] in ("", "U", "D", "+", "-") and p["w"] in range(5)
                    for p in g["picks"].values()) for k, g in data.items())
    except (AttributeError, KeyError, TypeError, ValueError):
        ok = False
    if not ok:
        raise ValueError("This file does not hold manual picks for the SAC files in this folder.")
    return data


# --------------------------------------------------------------------------
# HYPO71 pick file (same layout as SAC's WHPF1)
# --------------------------------------------------------------------------
def hypo_card(sta, kp, yy, mo, dd, hh, mi, psec, ssec=None, ks="", fmp=None):
    s_secs = f"{ssec:5.2f}" if ssec is not None else "     "
    kswave = ks.ljust(4)[:4] if ssec is not None else "    "
    f5 = f"{fmp:5.1f}"[:5] if fmp is not None else "     "
    # zeros in front, where SAC writes blanks: HYPO71PC reads the date as one number, and '24 1 1' would be 2411
    return (f"{sta[:4]:<4}{kp[:4]:<4} {yy:02d}{mo:02d}{dd:02d}{hh:02d}{mi:02d}{psec:5.2f}       "
            f"{s_secs}{kswave}   {'0':<4}{'0.0':<3}                    {f5}")


def hypo_lines(store):
    out = []
    for group in sorted(store.data):
        g = store.data[group]
        p = g["picks"].get("P")
        if not p:
            continue
        base = ref_datetime(g["ref"])
        tp = base + dt.timedelta(seconds=p["t"])
        psec = tp.second + tp.microsecond / 1e6
        kp = f"{p.get('onset', 'I')}P{p.get('pol', ' ') or ' '}{p.get('w', 0)}"
        s = g["picks"].get("S")
        ssec = ks = None
        if s:
            ssec = psec + (s["t"] - p["t"])
            ks = f"{s.get('onset', 'I')}SN{s.get('w', 0)}"      # as SAC does: 'N' in place of the motion of S, which HYPO71 does not use
        fm = g["picks"].get("F")
        fmp = (fm["t"] - p["t"]) if fm else None
        out.append(hypo_card(g.get("sta", group.split(".")[0]), kp, tp.year % 100, tp.month, tp.day, tp.hour,
                             tp.minute, psec, ssec, ks or "", fmp))
    return out


def write_hypo(store, path):
    lines = hypo_lines(store)
    with open(path, "w") as f:
        for ln in lines:
            f.write(ln + "\n")
        f.write(" " * 17 + "10\n")
    return len(lines)


if __name__ == "__main__":
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        s, copy, other = PickStore(os.path.join(d, "a.json")), os.path.join(d, "copy.json"), os.path.join(d, "other.json")
        s.set("E01.00", "E01", (2024, 1, 0, 0, 0, 0), "P", 12.3, "I", "U", 1)
        s.save(copy)
        assert load_copy(copy, {"E01.00": [(2024, 1, 0, 0, 0, 0)]}) == s.data and not os.path.exists(s.path)
        for text, refs in ((open(copy).read(), {"E01.00": [(2024, 2, 0, 0, 0, 0)]}), (open(copy).read(), {}), ('[{"name": "USGS"}]', {}),
                           ('{"PhaseNet": {"picks": {}}}', {}), ("{", {}), ("{}", {})):      # other event, other stations, other files
            with open(other, "w") as f:
                f.write(text)
            try:
                load_copy(other, refs)
            except ValueError:
                continue
            raise AssertionError(f"accepted: {text}")
    print("picks: ok")
