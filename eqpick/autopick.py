"""Automatic P and S pickers, association with gridloc, and comparison with the manual picks.  No GUI code here.

Conventional (numpy and scipy only): STA/LTA, STA/LTA + AIC, kurtosis.  With ObsPy also AR-AIC (ar_pick).
AI (SeisBench and PyTorch): PhaseNet and EQTransformer.

Every picker returns candidates (phase, time in trace seconds, quality), where quality is the signal-to-noise ratio for the
conventional pickers and the probability for AI.  gridloc.associate() keeps the ones that belong to one earthquake.

Run:  python -m eqpick.autopick      (self-check)
"""
import glob
import importlib.util
import json
import os
import tempfile
import zipfile

import numpy as np
from scipy.signal import butter, sosfilt
from scipy.stats import kurtosis

from . import gridloc
from .picks import read_sac, ref_datetime

BAND = (1.0, 10.0)                  # Hz, causal filter: no energy is moved in front of the onset
STA, LTA, ON, OFF = 0.5, 10.0, 5.0, 2.0
AI_WEIGHTS = "original"             # SeisBench weight set
AI_THRESHOLD = 0.3
AI_DT = 0.01                        # s, both models work at 100 samples per second


def _has(*mods):
    return all(importlib.util.find_spec(m) for m in mods)


METHODS = {"STA/LTA": (), "STA/LTA + AIC": (), "Kurtosis": (), "AR-AIC": ("obspy",),
           "PhaseNet": ("seisbench", "torch"), "EQTransformer": ("seisbench", "torch")}
AI = ("PhaseNet", "EQTransformer")


def missing(method):
    """Python packages that must be installed before this method can be used"""
    return [m for m in METHODS[method] if not _has(m)]


def quality(value, ai):
    """-> (onset, HYPO71 weight) from a probability (AI) or a signal-to-noise ratio.  shortcut: these limits are a convention
    of this program, not a published scale; calibrate them on the manual picks before using them elsewhere."""
    limits = (0.8, 0.6, 0.45) if ai else (20, 10, 5)
    w = next((i for i, x in enumerate(limits) if value >= x), 3)
    return ("I" if w < 2 else "E"), w


# --------------------------------------------------------------------------
# data
# --------------------------------------------------------------------------
def load_groups(folder):
    """{station.location: dict(sta, ref, delta, b, Z, N, E)}; only groups with a vertical component"""
    out = {}
    for f in sorted(glob.glob(os.path.join(glob.escape(folder), "*.SAC"))):
        p = os.path.basename(f).split(".")
        if len(p) < 5:
            continue
        info, a = read_sac(f)
        g = out.setdefault(f"{p[1]}.{p[2]}", dict(sta=info["sta"], ref=info["ref"], delta=info["delta"], b=info["b"]))
        a = np.asarray(a, float)
        g[{"1": "N", "2": "E"}.get(p[3][-1], p[3][-1])] = a - a[:max(1, int(5 / info["delta"]))].mean()
    return {k: g for k, g in out.items() if "Z" in g}


def _filtered(a, dt):
    return sosfilt(butter(4, BAND, "band", fs=1 / dt, output="sos"), a)


def _horizontal(g):
    h = [g[c] for c in "NE" if c in g]
    n = min(map(len, h)) if h else 0
    return [x[:n] for x in h]


# --------------------------------------------------------------------------
# conventional pickers
# --------------------------------------------------------------------------
def _ratio(e, dt, sta=STA, lta=LTA):
    """energy in the next-to-last sta seconds over the energy in the lta seconds before them"""
    ns, nl = int(sta / dt), int(lta / dt)
    c = np.concatenate(([0.0], np.cumsum(e)))
    r = np.zeros(len(e))
    i = np.arange(nl + ns, len(e))
    r[i] = ((c[i + 1] - c[i + 1 - ns]) / ns) / np.maximum((c[i + 1 - ns] - c[i + 1 - ns - nl]) / nl, 1e-20)
    return r


def _triggers(r):
    """sample numbers where the ratio rises above ON, one for every time it fell below OFF before"""
    out, armed = [], True
    for i in np.flatnonzero((r > ON) | (r < OFF)):
        if armed and r[i] > ON:
            out.append(int(i))
            armed = False
        elif not armed and r[i] < OFF:
            armed = True
    return out


def _aic(x):
    """index of the minimum of the Akaike function (Maeda 1985)"""
    n = len(x)
    if n < 40:
        return None
    k = np.arange(1, n)
    c1, c2 = np.cumsum(x)[:-1], np.cumsum(x * x)[:-1]
    s1, s2 = x.sum(), (x * x).sum()
    v1 = c2 / k - (c1 / k) ** 2
    v2 = (s2 - c2) / (n - k) - ((s1 - c1) / (n - k)) ** 2
    f = k * np.log(np.maximum(v1, 1e-30)) + (n - k - 1) * np.log(np.maximum(v2, 1e-30))
    return int(f[10:-10].argmin()) + 11


def _kurt(x, dt, win=2.0):
    """onset = steepest rise of the kurtosis in a sliding window (after Saragiotis et al. 2002)"""
    n = int(win / dt)
    if len(x) < 2 * n:
        return None
    w = np.lib.stride_tricks.sliding_window_view(x, n)
    return int(np.diff(kurtosis(w, axis=1)).argmax()) + n


def _snr(x, i, dt):
    """amplitude ratio, 1 s after against 3 s before sample i"""
    a, b = x[max(0, i - int(3 / dt)):max(1, i - int(0.1 / dt))], x[i:i + int(1 / dt)]
    return float(np.sqrt((b ** 2).mean() / max((a ** 2).mean(), 1e-30))) if len(a) and len(b) else 0.0


def pick_conventional(g, method):
    dt = g["delta"]
    z = _filtered(g["Z"], dt)
    hs = [_filtered(h, dt) for h in _horizontal(g)]
    eh = sum(h ** 2 for h in hs) if hs else None
    sec = lambda s: int(s / dt)                                                           # noqa: E731
    out = []
    trig = _triggers(_ratio(z ** 2, dt))
    for k, i in enumerate(trig):
        p = i
        if method != "STA/LTA":
            a = max(0, i - sec(4))
            seg = z[a:i + sec(1)]
            q = _aic(seg) if method == "STA/LTA + AIC" else _kurt(seg, dt)
            p = a + q if q is not None else i
        out.append(("P", g["b"] + p * dt, _snr(z, p, dt)))
        if eh is None:
            continue
        # S: between P and the largest horizontal amplitude of the next 45 s (and before the next trigger)
        end = min(len(eh), p + sec(45), trig[k + 1] if k + 1 < len(trig) else len(eh))
        a = p + sec(0.7)
        if end - a < sec(3):
            continue
        smooth = np.convolve(eh[a:end], np.ones(sec(0.5)) / sec(0.5), "same")
        top = a + int(smooth.argmax())
        if method == "STA/LTA":
            r = _ratio(eh[p:top + sec(0.5)], dt, 0.5, max(0.5, min(3.0, (top - p) * dt / 3)))
            s = p + int(r.argmax()) if r.any() else None
        else:
            a = max(a, top - sec(8))
            seg = np.sqrt(eh[a:top + 1])
            q = _aic(seg) if method == "STA/LTA + AIC" else _kurt(seg, dt, min(2.0, len(seg) * dt / 3))
            s = a + q if q is not None else None
        if s is not None and s > p + sec(0.5):
            out.append(("S", g["b"] + s * dt, _snr(np.sqrt(eh), s, dt)))
    return out


def pick_ar(g):
    """AR-AIC of ObsPy (Akazawa 2004): one P and one S per record, started from the largest STA/LTA trigger"""
    from obspy.signal.trigger import ar_pick
    dt, hs = g["delta"], _horizontal(g)
    if len(hs) < 2:
        return []
    n = min(len(g["Z"]), len(hs[0]))
    z = _filtered(g["Z"], dt)
    r = _ratio(z ** 2, dt)
    i = int(r.argmax())
    a, b = max(0, i - int(30 / dt)), min(n, i + int(60 / dt))
    p, s = ar_pick(g["Z"][a:b], hs[0][a:b], hs[1][a:b], 1 / dt, 1.0, 20.0, 1.0, 0.1, 4.0, 1.0, 2, 8, 0.1, 0.2)
    eh = np.sqrt(sum(_filtered(h, dt) ** 2 for h in hs))
    out = [("P", g["b"] + a * dt + p, _snr(z, a + int(p / dt), dt))] if p > 0 else []
    return out + ([("S", g["b"] + a * dt + s, _snr(eh, a + int(s / dt), dt))] if s > p > 0 else [])


# --------------------------------------------------------------------------
# AI pickers
# --------------------------------------------------------------------------
def ai_model(method):
    import seisbench.models as sbm
    return getattr(sbm, method).from_pretrained(AI_WEIGHTS)                   # downloaded once, then kept in ~/.seisbench


def pick_ai(g, model):
    """-> (candidates, {"P", "S" and, with EQTransformer, "Detection": probability in percent, every AI_DT from the first sample})"""
    import obspy
    t0 = obspy.UTCDateTime(ref_datetime(g["ref"])) + g["b"]
    st = obspy.Stream([obspy.Trace(g[c].astype("float32"), dict(network="XX", station="X", channel="HH" + c, starttime=t0,
                                                               delta=round(g["delta"], 6))) for c in "ZNE" if c in g])
    prob = model.annotate(st)
    res = model.classify_aggregate(prob, dict(P_threshold=AI_THRESHOLD, S_threshold=AI_THRESHOLD))
    curves = {}
    for tr in prob:
        name = tr.stats.channel.split("_")[-1]
        if name != "N":                                                       # noise = 1 - P - S
            c = curves.setdefault(name, np.zeros(int(len(g["Z"]) * g["delta"] / AI_DT) + 1, "uint8"))
            i = max(0, round((tr.stats.starttime - t0) / AI_DT))
            v = np.nan_to_num(np.asarray(tr.data))[:len(c) - i]
            c[i:i + len(v)] = np.round(100 * v)
    return [(p.phase, g["b"] + (p.peak_time - t0), float(p.peak_value)) for p in res.picks], curves


# --------------------------------------------------------------------------
# run, associate, store
# --------------------------------------------------------------------------
def run(method, groups, coords, tt, progress=lambda i, n: None):
    """-> dict(raw, used, picks, curves): the associated picks, in the layout of PickStore.data, and the probability curves of AI"""
    model = ai_model(method) if method in AI else None
    arr, curves = [], {}
    for i, (key, g) in enumerate(groups.items()):
        progress(i, len(groups))
        if model:
            cand, curves[key] = pick_ai(g, model)
        else:
            cand = pick_ar(g) if method == "AR-AIC" else pick_conventional(g, method)
        base = ref_datetime(g["ref"]).timestamp()
        for phase, t, q in cand:
            onset, w = quality(q, method in AI)
            arr.append(dict(key=key, sta=g["sta"][:4], phase=phase, t=base + t, w=w, onset=onset, q=round(q, 3)))
    event = gridloc.associate(arr, coords, tt)
    picks = {}
    for a in event:
        g = groups[a["key"]]
        d = picks.setdefault(a["key"], dict(sta=g["sta"], ref=list(g["ref"]), picks={}))
        d["picks"][a["phase"]] = dict(t=round(a["t"] - ref_datetime(g["ref"]).timestamp(), 4), onset=a["onset"], pol="",
                                      w=a["w"], q=a["q"])
    return dict(raw=len(arr), used=len(event), picks=picks, curves=curves)


def store_path(folder):
    return os.path.join(folder, "auto_picks.json")


def load_store(folder):
    try:
        with open(store_path(folder)) as f:
            return json.load(f)
    except FileNotFoundError:
        return {}


def curves_path(folder, method):
    return os.path.join(folder, f"probability_{method.lower()}.npz")


def load_curves(folder, method):
    """{station.location: {curve: percent}} as pick_ai made them; empty when this method was not used here yet"""
    out = {}
    try:
        with np.load(curves_path(folder, method)) as z:
            for name in z.files:
                key, curve = name.split("|")
                out.setdefault(key, {})[curve] = z[name]
    except (OSError, ValueError, zipfile.BadZipFile):                         # no file, or a damaged one: picking again replaces it
        return {}
    return out


def save_result(folder, method, result):
    if result["curves"]:
        np.savez_compressed(curves_path(folder, method), **{f"{k}|{c}": v for k, d in result["curves"].items() for c, v in d.items()})
    d = load_store(folder)
    d[method] = {k: v for k, v in result.items() if k != "curves"}
    with open(store_path(folder), "w") as f:
        json.dump(d, f, indent=1)


def arrivals(data):
    """PickStore.data layout -> arrivals for gridloc (time = POSIX seconds)"""
    return [dict(key=k, sta=g["sta"][:4].strip(), phase=p, w=g["picks"][p].get("w", 0),
                 t=ref_datetime(g["ref"]).timestamp() + g["picks"][p]["t"])
            for k, g in data.items() if "P" in g["picks"] for p in "PS" if p in g["picks"]]


def compare(manual, auto):
    """{phase: dict(n_manual, n_auto, both, mean, std, mae, within)}; differences are automatic minus manual, matched by station"""
    out = {}
    for ph in "PS":
        m = {g["sta"]: ref_datetime(g["ref"]).timestamp() + g["picks"][ph]["t"] for g in manual.values() if ph in g["picks"]}
        a = {g["sta"]: ref_datetime(g["ref"]).timestamp() + g["picks"][ph]["t"] for g in auto.values() if ph in g["picks"]}
        d = np.array([a[s] - m[s] for s in sorted(set(a) & set(m))])
        out[ph] = dict(n_manual=len(m), n_auto=len(a), both=len(d), diffs=d.tolist())
        if len(d):
            out[ph].update(median=float(np.median(d)), mean=float(d.mean()), std=float(d.std()), mae=float(np.abs(d).mean()),
                           within=float((np.abs(d) <= 0.5).mean()))
    return out


if __name__ == "__main__":
    x = np.random.default_rng(0).normal(0, 1, 3000)                            # self-check: onset at sample 1500
    x[1500:] *= 12
    assert abs(_aic(x[1000:1700]) - 500) < 15 and abs(_triggers(_ratio(x ** 2, 0.01, 0.5, 8))[0] - 1500) < 60
    with tempfile.TemporaryDirectory() as d:                                   # the curves go to their own file and come back
        save_result(d, "PhaseNet", dict(raw=0, used=0, picks={}, curves={"A.00": {"P": np.array([0, 100], "uint8")}}))
        assert load_curves(d, "PhaseNet")["A.00"]["P"][1] == 100 and "curves" not in load_store(d)["PhaseNet"] and not load_curves(d, "EQTransformer")
    print("autopick: ok")
