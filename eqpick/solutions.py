"""Locations of every pick set (manual or automatic) with every locator, and published solutions.  No GUI code here."""
import datetime as dt
import hashlib
import html
import json
import os
import re
import ssl
import urllib.parse
import urllib.request
from types import SimpleNamespace

from . import autopick
from . import gridloc
from . import hypo71
from . import magnitude
from .picks import write_hypo

MANUAL = "Manual"
LOCATORS = ("HYPO71", "Grid search (EDT)")
PICKS_FILE = "manual_picks.json"


def _read(path, default):
    try:
        with open(path, encoding="utf-8") as f:
            return json.load(f)
    except FileNotFoundError:
        return default


def _write(path, data):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=1, ensure_ascii=False)


# ---- published solutions ----
def parse_cwa(page):
    """Parameters on a CWA earthquake page (time is Taiwan time, UTC+8; years are ROC years). The page is in Chinese, so its labels are too."""
    text = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", page)))
    t = re.search(r"發震時間： ?(\d+)年 ?(\d+)月 ?(\d+)日 ?(\d+)時 ?(\d+)分 ?(\d+)秒", text)      # origin time: year month day hour minute second
    p = re.search(r"北緯 ?([\d.]+) ?° ?東經 ?([\d.]+) ?°", text)      # latitude N, longitude E
    d = re.search(r"地震深度： ?([\d.]+)", text)      # depth
    m = re.search(r"芮氏規模： ?([\d.]+)", text)      # Richter (local) magnitude
    n = re.search(r"第 ?(\d+) ?號", text)      # report number
    if not (t and p and d and m):
        raise ValueError("This page does not look like a CWA earthquake report.")
    y, *rest = map(int, t.groups())
    utc = dt.datetime(y + 1911, *rest) - dt.timedelta(hours=8)
    return dict(name=f"CWA No. {n[1]}" if n else "CWA", utc=utc.isoformat(), lat=float(p[1]), lon=float(p[2]), depth=float(d[1]),
                mag=float(m[1]), magtype="ML")


def parse_usgs(text):
    """GeoJSON of one event from the USGS event service"""
    d = json.loads(text)
    lon, lat, depth = d["geometry"]["coordinates"]
    p = d["properties"]
    utc = dt.datetime(1970, 1, 1) + dt.timedelta(milliseconds=p["time"])
    return dict(name=f"USGS {d['id']}", utc=utc.isoformat(timespec="milliseconds" if utc.microsecond else "auto"), lat=lat, lon=lon,
                depth=round(depth, 1), mag=p["mag"], magtype=p["magType"].replace("ml", "ML").replace("mw", "Mw"))


def fetch_reference(folder, url):
    """Read a published solution from the CWA or USGS web site and keep it in references.json, which may hold several"""
    u = urllib.parse.urlparse(url)
    ctx = ssl.create_default_context()
    usgs = re.fullmatch(r"/earthquakes/eventpage/(\w+)(/.*)?", u.path) if u.hostname == "earthquake.usgs.gov" else None
    if u.scheme == "https" and u.hostname == "scweb.cwa.gov.tw":
        ctx.verify_flags &= ~ssl.VERIFY_X509_STRICT    # CWA's certificate has no key identifier; chain and host name are still checked
        source, parse = url, parse_cwa
    elif u.scheme == "https" and usgs:
        source, parse = f"https://earthquake.usgs.gov/fdsnws/event/1/query?format=geojson&eventid={usgs[1]}", parse_usgs
    else:
        raise ValueError("Use the https address of an earthquake page on scweb.cwa.gov.tw or earthquake.usgs.gov/earthquakes/eventpage/")
    req = urllib.request.Request(source, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=30, context=ctx) as r:
        new = parse(r.read().decode("utf-8", "replace"))
    new.update(url=url, retrieved=dt.date.today().isoformat())
    refs = references(folder)
    at = next((i for i, x in enumerate(refs) if x["name"] == new["name"]), len(refs))
    refs[at:at + 1] = [new]
    _write(os.path.join(folder, "references.json"), refs)


def references(folder):
    """[dict(name, utc, lat, lon, depth, mag, magtype, url, retrieved)]; distances are measured from the first one"""
    return _read(os.path.join(folder, "references.json"), [])


# ---- locations ----
def pick_sets(folder):
    """{name: picks in the layout of PickStore.data}"""
    out = {MANUAL: _read(os.path.join(folder, PICKS_FILE), {})}
    out.update({m: r["picks"] for m, r in autopick.load_store(folder).items()})
    return out


def _signature(picks):
    return hashlib.md5(json.dumps(picks, sort_keys=True).encode()).hexdigest()


def phase_base(name):
    return "picks" if name == MANUAL else "picks_" + re.sub(r"\W+", "", name).lower()


def _from_hypo71(prt):
    s = hypo71.parse_summary(prt)
    if not s:
        return None
    rows = [dict(sta=r["sta"], dist=r["dist"], az=r["az"], **{p: (r[k], bool(r[w])) for p, k, w in
                 (("P", "pres", "pwt"), ("S", "sres", "swt")) if r[k] is not None}) for r in hypo71.parse_residuals(prt)]
    return dict(utc=f"{s['date']}T{s['time']}", lat=s["lat"], lon=s["lon"], depth=s["depth"], n=s["n"], gap=s["gap"],
                dmin=s["dmin"], rms=s["rms"], erh=s["erh"], erz=s["erz"], quality=s["qm"][:1], rows=rows)


def solve(folder, model, name, locator):
    """Locate one pick set and store the result in solutions.json"""
    picks = pick_sets(folder).get(name) or {}
    if sum("P" in g["picks"] for g in picks.values()) < 4:
        raise ValueError(f"{name}: P picks at 4 stations or more are needed.")
    if locator == "HYPO71":
        phase = os.path.join(folder, phase_base(name) + ".hpf")
        write_hypo(SimpleNamespace(data=picks), phase)
        res = hypo71.run(phase, model)
        if not res["ok"]:
            raise RuntimeError(res["error"])
        out = _from_hypo71(res["prt"])
        if not out:
            raise RuntimeError("HYPO71 ran, but its print file has no solution.")
    else:
        cc = hypo71.control_card(model)
        tt = gridloc.TravelTime(gridloc.read_layers(model), cc["pos"])
        r = gridloc.locate(autopick.arrivals(picks), gridloc.station_coords(model), tt, cc["xfar"])
        t0 = dt.datetime.fromtimestamp(r.pop("t0")).isoformat(timespec="milliseconds")       # same local clock as arrivals()
        out = dict({k: float(v) if not isinstance(v, (list, int)) else v for k, v in r.items()}, utc=t0[:-1], quality="")
    out["sig"] = _signature(picks)
    path = os.path.join(folder, "solutions.json")
    d = _read(path, {})
    d[f"{name}|{locator}"] = out
    _write(path, d)
    return out


def load(folder, model):
    """{(pick set, locator): solution with its magnitudes}, without the ones whose picks have changed since"""
    sets = pick_sets(folder)
    out = {}
    for k, v in _read(os.path.join(folder, "solutions.json"), {}).items():
        name, locator = k.split("|")
        if name in sets and v["sig"] == _signature(sets[name]):
            out[name, locator] = v
    prt, store = os.path.join(folder, "picks.prt"), os.path.join(folder, PICKS_FILE)
    if (MANUAL, "HYPO71") not in out and os.path.isfile(prt) and os.path.isfile(store) and os.path.getmtime(store) <= os.path.getmtime(prt) + 1:
        with open(prt, encoding="latin-1") as f:
            s = _from_hypo71(f.read())
        if s:
            out[MANUAL, "HYPO71"] = s
    if out and os.path.isfile(model):
        skip = _read(os.path.join(folder, "ml_exclude.json"), [])                # sensors the user leaves out of ML
        coords, amps = gridloc.station_coords(model), {k: a for k, a in magnitude.amplitudes(folder).items() if k not in skip}
        for (name, _), v in out.items():
            v["magnitude"] = magnitude.event(v, sets[name], coords, amps)
    order = [MANUAL, *autopick.METHODS]
    return dict(sorted(out.items(), key=lambda kv: (order.index(kv[0][0]), LOCATORS.index(kv[0][1]))))
