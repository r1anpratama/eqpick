"""Magnitudes: MD from the coda length (F - P), ML from Wood-Anderson amplitudes.  No GUI code here.

The SAC files must hold ground velocity in m/s.  The attenuation functions are for Taiwan.

Run:   python -m eqpick.magnitude        (self-check)
"""
import functools
import glob
import math
import os

import numpy as np

from . import gridloc
from .sac import group_key
from .picks import read_sac

# MD to ML conversions published for Taiwan (slope, intercept)
MD_ML = [("Liaw & Tsai (1981)", 1.04, 0.33), ("Yeh et al. (1982)", 0.93, 1.10), ("Shin (1993)", 1.12, 0.03),
         ("Pu (2010), Eq. 3.37", 1.10, 0.46), ("Pu (2010), Fig. 3.24", 0.73, 0.99), ("Chang et al. (2021)", 1.21, -0.44)]


def md_to_ml(depth):
    """MD_ML with the relation of Liaw & Tsai (1981, Eqs. 4-6) for this focal depth (km)"""
    a, b = (1.06, 0.26) if depth < 15 else (0.98, 0.61) if depth < 50 else (0.93, 0.70)
    return [("Liaw & Tsai (1981)", a, b), *MD_ML[1:]]


def duration_magnitude(fmp, dist):
    """HYPO71 default FMAG (TEST 7-9); HYPO71 reads the duration as whole seconds."""
    return -0.87 + 2.0 * math.log10(int(fmp)) + 0.0035 * dist


def log_a0(dist, depth, guan=False):
    """Attenuation of Shin (1993), or of Guan et al. (2020) for shallow events; dist = epicentral, km"""
    r = math.hypot(dist, depth)
    if depth > 35:                                     # shortcut: no Guan curve for deep events, add its Eqs. 9-10 when one is needed
        return -0.00326 * r - 0.83 * math.log10(r) - 1.01
    if dist <= 80:
        a, c = (-0.00401, 0.58) if guan else (-0.00716, 0.39)
        return a * r - math.log10(r) - c
    a, c = (-0.00234, 1.11) if guan else (-0.00261, 1.07)
    return a * r - 0.83 * math.log10(r) - c


def wood_anderson(v, dt):
    """Ground velocity (m/s) -> Wood-Anderson record (mm): period 0.8 s, damping 0.8, magnification 2800"""
    n = len(v)
    x = np.arange(n)
    v = v - np.polyval(np.polyfit(x, v, 1), x)
    k = n // 20
    taper = 0.5 - 0.5 * np.cos(np.pi * np.arange(k) / k)
    v[:k] *= taper
    v[-k:] *= taper[::-1]
    s, w = 2j * np.pi * np.fft.rfftfreq(2 * n, dt), 2 * np.pi / 0.8
    return 1000 * np.fft.irfft(np.fft.rfft(v, 2 * n) * 2800 * s / (s * s + 1.6 * w * s + w * w), 2 * n)[:n]


@functools.lru_cache(maxsize=4)
def _amplitudes(files):
    out = {}
    for f in files:
        info, a = read_sac(f)
        out.setdefault(group_key(os.path.basename(f)), []).append(float(np.abs(wood_anderson(np.asarray(a, float), info["delta"])).max()))
    return {k: a for k, a in out.items() if len(a) == 2}


def amplitudes(folder):
    """{sensor: peak Wood-Anderson amplitude (mm) of its two horizontals}; the SAC files hold ground velocity in m/s"""
    return _amplitudes(tuple(f for f in sorted(glob.glob(os.path.join(glob.escape(folder), "*.SAC"))) if f[-5] != "Z"))


def event(sol, picks, coords, amps):
    """Magnitudes for one hypocentre -> dict(md, md_sd, md_n, ml, ml_sd, ml_n, guan, stations={name: {"MD": , "ML": }})"""
    dist = lambda k: float(gridloc.distance(sol["lat"], sol["lon"], *coords[k.split(".")[0][:4]]))         # noqa: E731
    md = {}
    for k, g in picks.items():
        p = g["picks"]
        if k.split(".")[0][:4] in coords and "P" in p and "F" in p and p["F"]["t"] - p["P"]["t"] >= 1:
            md[k] = duration_magnitude(p["F"]["t"] - p["P"]["t"], dist(k))
    ml, guan = {}, {}
    for k, a in amps.items():
        if k.split(".")[0][:4] in coords and min(a) > 0.1 * max(a):                  # otherwise one horizontal is dead
            d = dist(k)
            ml[k] = math.log10(math.hypot(*a)) - log_a0(d, sol["depth"])             # CWA and Guan: root sum of squares of the two peaks
            guan[k] = math.log10(math.hypot(*a)) - log_a0(d, sol["depth"], True)
    mid = np.median(list(ml.values())) if ml else 0
    ml = {k: v for k, v in ml.items() if abs(v - mid) <= 1}                          # more than 1 unit off: dead sensor
    out = dict(stations={})
    for name, v in (("md", md), ("ml", ml), ("guan", {k: guan[k] for k in ml})):
        x = list(v.values())
        out.update({name: float(np.mean(x)) if x else None, name + "_sd": float(np.std(x, ddof=1)) if len(x) > 1 else None, name + "_n": len(x)})
    for name, v in (("MD", md), ("ML", ml)):
        for k, x in v.items():
            out["stations"].setdefault(k.split(".")[0][:4], {}).setdefault(name, x)
    return out


if __name__ == "__main__":
    assert abs(duration_magnitude(100, 20) - 3.20) < 0.005                           # worked example
    assert [md_to_ml(d)[0][1] for d in (10, 15.8, 60)] == [1.06, 0.98, 0.93]
    assert abs(log_a0(100, 0.001) + 3) < 0.1                                         # Richter: 1 mm at 100 km is ML 3
    t = np.arange(0, 100, 0.01)                                                      # 5 Hz, 1 mm/s: displacement v/w times 2800 times the response
    w, w0 = 2 * np.pi * 5, 2 * np.pi / 0.8
    want = 2800 * w / abs(complex(w0 ** 2 - w ** 2, 1.6 * w0 * w))
    assert abs(np.abs(wood_anderson(1e-3 * np.sin(w * t), 0.01)).max() / want - 1) < 0.01
    here = {"A": (23.0, 121.0), "B": (23.5, 121.0), "C": (24.0, 121.0)}
    e = event(dict(lat=23.0, lon=121.2, depth=10), {"A.00": dict(picks=dict(P=dict(t=1), F=dict(t=101)))}, here,
              {"A.00": [10, 12], "B.00": [5, 5], "C.00": [3, 0.01]})
    assert e["md_n"] == 1 and e["ml_n"] == 2 and "C" not in e["stations"]            # C has a dead horizontal
    print("ok")
