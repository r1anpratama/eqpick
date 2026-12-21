"""Phase association and non-linear location in a 1-D layered model.  No GUI code here.

associate()  finds the automatic picks that belong to one earthquake: every grid node votes for an origin time (the idea of REAL, Zhang et al. 2019).
locate()     global grid search with the equal-differential-time (EDT) likelihood, the method used by NonLinLoc
             (Zhou 1994; Lomax et al. 2000).  It is this program's own code, not the NonLinLoc program itself.

An arrival is dict(key, sta, phase, t, w): t in seconds on any common clock, w the HYPO71 weight 0 (best) to 4 (not used).
Stations are placed at sea level, as in HYPO71.
"""
import math
import re

import numpy as np

from . import hypo71

PICK_ERROR = {0: 0.1, 1: 0.2, 2: 0.4, 3: 0.8}       # s, assumed standard error of each HYPO71 weight
MODEL_ERROR = 0.05                                   # travel-time error of the 1-D model, fraction of the travel time
MAX_DEPTH = 100.0                                    # km
MARGIN = 1.0                                         # degrees searched outside the station network


def read_layers(model):
    """[(P velocity, depth of layer top)] from a HYPO71 model file"""
    out = []
    for ln in open(model, encoding="latin-1"):
        m = re.match(r"^\s*(\d+\.\d{3})\s*(\d+\.\d{3})\s*$", ln)        # fixed columns: '8.350110.000' is 8.350 and 110.000
        if m:
            out.append((float(m[1]), float(m[2])))
    if not out:
        raise ValueError(f"No velocity layers in {model}")
    return out


def station_coords(model):
    """{station: (lat, lon)} from a HYPO71 model file"""
    out = {}
    for ln in open(model, encoding="latin-1"):
        if hypo71.STATION_RE.match(ln):
            lat, lon = int(ln[6:8]) + float(ln[8:13]) / 60, int(ln[14:17]) + float(ln[17:22]) / 60
            out[ln[2:6].strip()] = (-lat if ln[13] == "S" else lat, -lon if ln[22] == "W" else lon)
    return out


def first_arrival(x, z, layers):
    """First P time (s) at distances x (km) from a source at depth z (km): direct ray and head waves."""
    v = np.array([a for a, _ in layers])
    top = np.array([b for _, b in layers])
    bottom = np.append(top[1:], np.inf)
    above = np.clip(np.minimum(bottom, z) - top, 0, None)                 # thickness between surface and source
    j = max(int(np.searchsorted(top, z, side="right")) - 1, 0)
    if z <= 0:
        best = x / v[0]
    else:
        h, u = above[above > 0], v[above > 0]
        p = (1 - np.append(1 - np.linspace(0, 0.99, 200), np.geomspace(0.01, 1e-12, 400))) / u.max()
        c = np.sqrt(1 - (p[:, None] * u) ** 2)
        best = np.interp(x, (h * p[:, None] * u / c).sum(1), (h / (u * c)).sum(1))
    for n in range(max(j if z <= top[j] else j + 1, 1), len(v)):        # a source on a boundary also travels along it
        if v[n] <= v[:n].max():
            continue
        full = bottom[:n] - top[:n]
        path = 2 * full - above[:n]                                       # down from the source and up to the surface
        s = v[:n] / v[n]
        c = np.sqrt(1 - s ** 2)
        t = x / v[n] + (path * c / v[:n]).sum()
        best = np.where(x >= (path * s / c).sum(), np.minimum(best, t), best)
    return best


class TravelTime:
    """Table of P times; S = P * Vp/Vs"""
    DX, DZ = 1.0, 0.5

    def __init__(self, layers, vpvs):
        self.vpvs = vpvs
        x = np.arange(0, 700, self.DX)
        self.tab = np.array([first_arrival(x, z, layers) for z in np.arange(0, MAX_DEPTH + 2 * self.DZ, self.DZ)])

    def __call__(self, dist, depth, is_s):
        a, b = np.broadcast_arrays(dist / self.DX, depth / self.DZ)
        i = np.clip(a.astype(int), 0, self.tab.shape[1] - 2)
        k = np.clip(b.astype(int), 0, self.tab.shape[0] - 2)
        fa, fb, T = a - i, b - k, self.tab
        t = (T[k, i] * (1 - fa) + T[k, i + 1] * fa) * (1 - fb) + (T[k + 1, i] * (1 - fa) + T[k + 1, i + 1] * fa) * fb
        return t * np.where(is_s, self.vpvs, 1.0)


def distance(lat1, lon1, lat2, lon2):
    a, b, c, d = map(np.radians, (lat1, lon1, lat2, lon2))
    return 2 * 6371 * np.arcsin(np.sqrt(np.sin((c - a) / 2) ** 2 + np.cos(a) * np.cos(c) * np.sin((d - b) / 2) ** 2))


def _grid(lat, lon, dep):
    return (g.ravel()[:, None] for g in np.meshgrid(lat, lon, dep, indexing="ij"))


def _region(coords):
    """lat, lon limits of the search.  shortcut: networks across the 180 degree meridian are not supported"""
    la, lo = zip(*coords.values())
    return min(la) - MARGIN, max(la) + MARGIN, min(lo) - MARGIN, max(lo) + MARGIN


def _setup(arr, coords):
    xy = np.array([coords[a["sta"]] for a in arr])
    return xy[:, 0], xy[:, 1], np.array([a["phase"] == "S" for a in arr]), np.array([a["t"] for a in arr])


def associate(arrivals, coords, tt, tol=2.5, min_stations=6):
    """-> the arrivals of the largest event (at most one P and one S per station), or [] when no node collects enough.
    shortcut: one event per data folder, loop over the arrivals that are left when several earthquakes are needed."""
    arr = [a for a in arrivals if a["sta"] in coords]
    if len({a["sta"] for a in arr}) < min_stations:
        return []
    south, north, west, east = _region(coords)
    la, lo, z = _grid(np.arange(south, north, 0.1), np.arange(west, east, 0.1), np.array([5.0, 15, 30, 60]))
    sla, slo, s, t = _setup(arr, coords)
    o = t - np.array([tt(distance(la[:, 0], lo[:, 0], sla[i], slo[i]), z[:, 0], s[i]) for i in range(len(arr))]).T
    srt = np.sort(o, axis=1)                                              # origin time every arrival asks for, per node
    votes = np.array([np.searchsorted(r, r + 2 * tol, side="right") for r in srt]) - np.arange(len(arr))
    node = int(votes.max(1).argmax())
    k = int(votes[node].argmax())
    off = np.abs(o[node] - np.median(srt[node, k:k + votes[node, k]]))
    chosen = {}
    for i in np.argsort(off):
        if off[i] <= tol:
            chosen.setdefault((arr[i]["sta"], arr[i]["phase"]), arr[i])
    return list(chosen.values()) if len({k[0] for k in chosen}) >= min_stations else []


def _log_edt(la, lo, z, sla, slo, s, t, err, tt):
    """log-likelihood of every node: (sum over arrival pairs of their EDT probability) ^ number of arrivals"""
    i, j = np.triu_indices(len(t), 1)
    out = np.empty(len(la))
    for a in range(0, len(la), 2000):
        b = slice(a, a + 2000)
        T = tt(distance(la[b], lo[b], sla, slo), z[b], s)
        var = err ** 2 + (MODEL_ERROR * T) ** 2
        o = t - T
        vv = var[:, i] + var[:, j]
        out[b] = len(t) * np.log((np.exp(-(o[:, i] - o[:, j]) ** 2 / vv) / np.sqrt(vv)).sum(1) + 1e-300)
    return out


def locate(arrivals, coords, tt, max_km=None):
    """-> dict(lat, lon, depth, t0, rms, erh, erz, n, gap, dmin, rows).  Arrivals beyond max_km get weight 0."""
    use = [a for a in arrivals if a["sta"] in coords and a["w"] < 4]
    res = None
    for _ in range(3 if max_km else 1):                # with a distance limit: locate, drop far stations, locate again
        arr = use if res is None else [a for a in use if distance(res["lat"], res["lon"], *coords[a["sta"]]) <= max_km]
        if len({a["sta"] for a in arr}) < 4:
            raise ValueError("At least 4 stations with usable picks are needed.")
        sla, slo, s, t = _setup(arr, coords)
        err = np.array([PICK_ERROR[a["w"]] for a in arr])
        south, north, west, east = _region(coords)
        c = [(south + north) / 2, (west + east) / 2, MAX_DEPTH / 2]
        half = [(north - south) / 2, (east - west) / 2, MAX_DEPTH / 2]
        for n in (31, 21, 21, 21, 25):                  # each pass zooms in on the best node of the last one
            ax = [np.linspace(c[k] - half[k], c[k] + half[k], n) for k in range(3)]
            ax[2] = np.unique(np.clip(ax[2], 0, MAX_DEPTH))
            la, lo, z = _grid(*ax)
            ll = _log_edt(la, lo, z, sla, slo, s, t, err, tt)
            m = int(ll.argmax())
            c = [la[m, 0], lo[m, 0], z[m, 0]]
            half = [max(h / 3.5, f) for h, f in zip(half, (0.12, 0.12, 12.0))]
        p = np.exp(ll - ll.max())
        p /= p.sum()
        ckm = math.cos(math.radians(c[0])) * 111.2
        sd = lambda q, f: f * math.sqrt(max((p * q[:, 0] ** 2).sum() - (p * q[:, 0]).sum() ** 2, 0))     # noqa: E731
        erh, erz = math.hypot(sd(la, 111.2), sd(lo, ckm)), sd(z, 1.0)
        for half in ((0.03, 0.03, 4.0), (0.01, 0.01, 1.5), (0.003, 0.003, 0.4)):      # that grid has 1 km steps: go on to about 0.1 km
            ax = [np.linspace(c[k] - half[k], c[k] + half[k], 13) for k in range(3)]
            la, lo, z = _grid(ax[0], ax[1], np.unique(np.clip(ax[2], 0, MAX_DEPTH)))
            m = int(_log_edt(la, lo, z, sla, slo, s, t, err, tt).argmax())
            c = [la[m, 0], lo[m, 0], z[m, 0]]
        T = tt(distance(c[0], c[1], sla, slo), c[2], s)
        sig = np.hypot(err, MODEL_ERROR * T)
        o = t - T
        cand = np.linspace(o.min(), o.max(), 4001)
        t0 = cand[(np.exp(-(o - cand[:, None]) ** 2 / (2 * sig ** 2)) / sig).sum(1).argmax()]
        res = dict(lat=c[0], lon=c[1], depth=c[2], t0=float(t0), erh=erh, erz=erz)
    inside = {id(a) for a in arr}
    rows = {}
    for a in use:
        la1, lo1 = coords[a["sta"]]
        d = float(distance(res["lat"], res["lon"], la1, lo1))
        r = rows.setdefault(a["key"], dict(sta=a["sta"], key=a["key"], dist=d, az=azimuth(res["lat"], res["lon"], la1, lo1)))
        r[a["phase"]] = (float(a["t"] - t0 - tt(d, res["depth"], a["phase"] == "S")), id(a) in inside)
    res["rows"] = sorted(rows.values(), key=lambda r: r["dist"])
    near = [r for r in res["rows"] if any(r.get(p, (0, False))[1] for p in "PS")]
    az = np.sort([r["az"] for r in near])
    w = 1 / sig ** 2
    res.update(n=len(arr), dmin=near[0]["dist"], gap=float(np.diff(np.append(az, az[0] + 360)).max()),
               rms=float(np.sqrt((w * (o - t0) ** 2).sum() / w.sum())))
    return res


def azimuth(lat1, lon1, lat2, lon2):
    a, b, c, d = map(math.radians, (lat1, lon1, lat2, lon2))
    return math.degrees(math.atan2(math.sin(d - b) * math.cos(c),
                                   math.cos(a) * math.sin(c) - math.sin(a) * math.cos(c) * math.cos(d - b))) % 360


if __name__ == "__main__":                              # self-check on synthetic picks with two outliers and noise picks
    L = [(3.48, 0), (4.48, 2), (5.25, 4), (5.83, 9), (6.21, 13), (6.41, 17), (6.83, 25), (7.29, 30), (7.77, 35), (8.05, 50)]
    tt = TravelTime(L, 1.78)
    rng = np.random.default_rng(1)
    C = {f"S{i}": (23.3 + a, 121.2 + b) for i, (a, b) in enumerate(rng.uniform(-0.8, 0.8, (20, 2)))}
    A = [dict(key=k, sta=k, phase=p, w=0, t=50 + float(tt(distance(23.4, 121.1, *C[k]), 12.0, p == "S")) + rng.normal(0, 0.05))
         for k in C for p in "PS"]
    A[0]["t"] += 4
    A[9]["t"] -= 5
    noise = [dict(key=k, sta=k, phase="P", w=0, t=float(x)) for k, x in zip(C, rng.uniform(200, 600, 20))]
    ev = associate(A + noise, C, tt)
    assert len(ev) >= 37 and all(a["t"] < 190 for a in ev), len(ev)
    r = locate(A, C, tt)
    assert distance(r["lat"], r["lon"], 23.4, 121.1) < 1.5 and abs(r["depth"] - 12) < 2 and abs(r["t0"] - 50) < 0.3, r
    print("gridloc: ok")
