"""A synthetic earthquake with a known answer: something to try the program on, and the test of the installation.

Run:  python -m eqpick.example        makes the folder example/ if there is none, then locates the earthquake and checks the result
"""
import datetime as dt
import json
import os
import tempfile

import numpy as np
from scipy.signal import butter, sosfilt

from . import EXAMPLE, autopick, gridloc, magnitude, solutions
from .picks import ref_datetime

LAT, LON, DEPTH, MAG, ORIGIN = 23.52, 121.28, 14.0, 3.6, 30.0          # ORIGIN in seconds after REF
REF = (2024, 1, 0, 0, 0, 0)                                           # year, day of the year, hour, minute, second, ms
RATE, LENGTH, VPVS = 100, 300, 1.73
LAYERS = [(4.0, 0), (5.5, 4), (6.0, 12), (6.6, 22), (7.8, 35)]
STATIONS = [(23.70, 121.45), (23.35, 121.32), (23.48, 121.10), (23.85, 121.35), (23.15, 121.15), (23.62, 120.90), (24.05, 121.55),
            (23.90, 121.00), (23.30, 120.70), (22.95, 120.85), (24.25, 121.25), (24.35, 120.75), (23.70, 120.45), (22.65, 120.65),
            (24.60, 121.60), (24.80, 121.10)]


def model_text():
    card = lambda v, w: f"{int(v):{w}d}{v % 1 * 60:5.2f}"                                                # noqa: E731
    sta = [f"  E{i:02d} {card(la, 2)}N{card(lo, 3)}E   0  0.00     0.00   0.00 0 0.00   0.00 0          0   0"
           for i, (la, lo) in enumerate(STATIONS, 1)]
    return "\n".join(["HEAD                    SYNTHETIC EXAMPLE", "RESET TEST(05)=30.", "", *sta, "",
                      *[f"{v:7.3f}{z:7.3f}" for v, z in LAYERS], "",
                      f"  10.   5. 150. {VPVS:4.2f}    4    1    5    0    1    0    1 0011   0  0.00   0  0.00"]) + "\n"


def build(folder):
    """SAC files (ground velocity, m/s), model.inp, example picks for all but the last three stations, and the true solution"""
    from obspy.io.sac import SACTrace
    os.makedirs(folder, exist_ok=True)
    rng, t = np.random.default_rng(7), np.arange(LENGTH * RATE) / RATE
    tt, picks = gridloc.TravelTime(LAYERS, VPVS), {}

    def wave(start, corner, decay):                    # noise under an envelope that starts sharply, like P, S and their codas
        x = np.maximum(t - start, 0)
        env = (1 - np.exp(-x / 0.05)) * (np.exp(-x / decay) + 0.03 * np.exp(-x / 45))
        return sosfilt(butter(4, [0.8, corner], "band", fs=RATE, output="sos"), rng.normal(size=len(t))) * env

    for i, (la, lo) in enumerate(STATIONS, 1):
        d = float(gridloc.distance(LAT, LON, la, lo))
        p, s = (ORIGIN + float(tt(d, DEPTH, is_s)) for is_s in (False, True))
        corner, tail = 3 + 9 * np.exp(-d / 80), 3 + d / 25
        part = {c: a * wave(p, corner, tail) + b * wave(s, 0.6 * corner, 2 * tail) for c, a, b in (("Z", 0.5, 0.4), ("N", 0.2, 1), ("E", 0.2, 1))}
        peak = np.hypot(*[np.abs(magnitude.wood_anderson(part[c], 1 / RATE)).max() for c in "NE"])
        size = 10 ** (MAG + magnitude.log_a0(d, DEPTH)) / peak          # the size that gives this magnitude at this distance
        for c, x in part.items():
            noise = sosfilt(butter(2, 0.3, fs=RATE, output="sos"), rng.normal(0, 3e-6, len(t))) + rng.normal(0, 2e-8, len(t))
            SACTrace(data=(size * x + noise).astype("f4"), delta=1 / RATE, b=0.0, knetwk="XX", kstnm=f"E{i:02d}", khole="00", kcmpnm="HH" + c,
                     nzyear=REF[0], nzjday=REF[1], nzhour=0, nzmin=0, nzsec=0, nzmsec=0).write(os.path.join(folder, f"XX.E{i:02d}.00.HH{c}.SAC"))
        if i <= len(STATIONS) - 3:
            w = min(int(d // 50), 3)
            q = lambda x, sd, pol, w: dict(t=round(x + rng.normal(0, sd), 4), onset="I" if w < 2 else "E", pol=pol, w=w)      # noqa: E731
            picks[f"E{i:02d}.00"] = dict(sta=f"E{i:02d}", ref=list(REF), picks=dict(
                P=q(p, 0.04, "", w), S=q(s, 0.08, "", min(w + 1, 3)), F=q(p + 10 ** ((MAG + 0.87 - 0.0035 * d) / 2), 5, "", 0)))
    with open(os.path.join(folder, "model.inp"), "w") as f:
        f.write(model_text())
    truth = dict(name="True solution", utc=ref_datetime(REF[:5] + (int(ORIGIN * 1000),)).isoformat(), lat=LAT, lon=LON, depth=DEPTH, mag=MAG,
                 magtype="ML", url="the generator, eqpick/example.py", retrieved=dt.date.today().isoformat())
    for name, data in ((solutions.PICKS_FILE, picks), ("references.json", [truth])):
        with open(os.path.join(folder, name), "w") as f:
            json.dump(data, f, indent=1)


def check(folder, methods=("STA/LTA + AIC",)):
    """Pick automatically, locate every pick set with both locators, and compare with the true solution"""
    model = os.path.join(folder, "model.inp")
    coords, tt = gridloc.station_coords(model), gridloc.TravelTime(gridloc.read_layers(model), VPVS)
    groups = autopick.load_groups(folder)
    for m in methods:
        autopick.save_result(folder, m, autopick.run(m, groups, coords, tt))
    for name in (solutions.MANUAL, *methods):
        for locator in solutions.LOCATORS:
            solutions.solve(folder, model, name, locator)
    for (name, locator), s in solutions.load(folder, model).items():
        off, ml = float(gridloc.distance(s["lat"], s["lon"], LAT, LON)), s["magnitude"]["ml"]
        print(f"  {name:14} {locator:18} {off:4.1f} km off, depth {s['depth']:4.1f} km (true {DEPTH:.0f}), ML {ml:.2f} (true {MAG})")
        assert off < 4 and abs(s["depth"] - DEPTH) < 6 and abs(ml - MAG) < 0.2, "The example was not located correctly."


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        build(tmp)
        check(tmp)
    if not os.path.isdir(EXAMPLE):                     # never over somebody's own picks
        build(EXAMPLE)
