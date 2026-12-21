"""The report: figures, tables and text from the manual picks and their HYPO71 solution (picks.prt).  No GUI code here.

Writes <data folder>/report/: fig1..fig5 (png), stations.csv, report.md and, with pandoc, Report_<time>.docx.
The report is one page: Figures 1 and 2, and Table 1 with the result. The other figures, tables and values are there for your own text.
Figures and report.md are replaced on every run; a .docx is never overwritten, so your edits are safe.
The text comes from report_template.md, or from a file with that name in the data folder; the page layout from reference.docx.
"""
import csv
import datetime as dt
import glob
import json
import math
import os
import re
import shutil
import subprocess

from . import autopick
from . import gridloc
from . import hypo71
from . import magnitude
from . import solutions
from .picks import kpkid, ref_datetime, read_sac

HERE = os.path.dirname(os.path.abspath(__file__))
COLORS = {"P": "#16a34a", "S": "#dc2626"}


def load(folder, model):
    """-> dict(summary, rows, coords, control); every row also gets its picks, file group and magnitudes."""
    prt = os.path.join(folder, "picks.prt")
    store = os.path.join(folder, solutions.PICKS_FILE)
    for p in (prt, store, model):
        if not os.path.isfile(p):
            raise FileNotFoundError(f"{p} was not found. Pick the stations and press 'Locate with HYPO71' first.")
    if os.path.getmtime(store) > os.path.getmtime(prt) + 1:
        raise RuntimeError("The picks are newer than the HYPO71 result. Press 'Locate with HYPO71' again first.")
    with open(prt, encoding="latin-1") as f:
        text = f.read()
    s, rows = hypo71.parse_summary(text), hypo71.parse_residuals(text)
    if not s or not rows:
        raise RuntimeError(f"No HYPO71 solution in {prt}.")
    by_sta = {}
    with open(store, encoding="utf-8") as f:
        manual = json.load(f)
    for key, g in manual.items():
        if "P" in g["picks"]:
            by_sta.setdefault(g["sta"][:4].strip(), []).append((key, g))
    # shortcut: a station picked on two sensors shows the first one only, match on arrival time if that is ever needed
    for r in rows:
        r["key"], g = by_sta[r["sta"]][0]
        r["picks"], r["ref"] = g["picks"], g["ref"]
        if "S" in g["picks"]:
            r["srmk"] = kpkid("S", g["picks"]["S"])            # HYPO71 prints N for the motion of S
        head = read_sac(glob.glob(os.path.join(glob.escape(folder), f"*.{r['key']}.*Z.SAC"))[0], want_data=False)[0]
        r["end"] = head["b"] + head["npts"] * head["delta"]
        f = r["picks"].get("F")
        r["fmp"] = f["t"] - r["picks"]["P"]["t"] if f else None
        r["fmag"] = magnitude.duration_magnitude(r["fmp"], r["dist"]) if f and r["fmp"] >= 1 else None
    found = solutions.load(folder, model)
    mag = found[solutions.MANUAL, "HYPO71"]["magnitude"]
    for r in rows:
        r["ml"] = mag["stations"].get(r["sta"], {}).get("ML")
    # published solutions are only compared when they are the same earthquake
    origin = dt.datetime.fromisoformat(f"{s['date']}T{s['time']}0")
    refs = [r for r in solutions.references(folder) if abs((origin - dt.datetime.fromisoformat(r["utc"])).total_seconds()) < 60]
    return dict(summary=s, rows=rows, coords=gridloc.station_coords(model), control=hypo71.control_card(model), refs=refs,
                n_layers=len(gridloc.read_layers(model)), solutions=found, magnitude=mag,
                auto={m: autopick.compare(manual, r["picks"]) for m, r in autopick.load_store(folder).items()})


def trace(folder, key, comp):
    """time (s after the reference time) and demeaned samples of one component ('Z' or 'H' = first horizontal)"""
    import numpy as np
    files = sorted(glob.glob(os.path.join(glob.escape(folder), f"*.{key}.*.SAC")))
    files = [f for f in files if (f.split(".")[-2][-1] == "Z") == (comp == "Z")]
    if not files:
        return None
    info, a = read_sac(files[0])
    a = np.asarray(a, float)
    return info["b"] + np.arange(len(a)) * info["delta"], a - a.mean(), files[0].split(".")[-2]


def figures(d, folder, out, pending):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from scipy.signal import butter, sosfiltfilt
    s, rows = d["summary"], d["rows"]
    origin = dt.datetime.fromisoformat(f"{s['date']}T{s['time']}0")

    def rel(r):                                       # trace time -> seconds after the origin
        return (ref_datetime(r["ref"]) - origin).total_seconds()

    def save(fig, name):
        fig.tight_layout()
        fig.savefig(os.path.join(out, name), dpi=300)
        plt.close(fig)

    # 1 map
    matplotlib.rcParams["font.size"] = 8               # Figures 1 and 2 stand side by side and fill the page; the height follows the map
    la, lo = zip((s["lat"], s["lon"]), *(d["coords"][r["sta"]] for r in rows if r["sta"] in d["coords"]))
    lim = min(la) - 0.3, max(la) + 0.3, min(lo) - 0.3, max(lo) + 0.3
    squeeze = math.cos(math.radians(s["lat"]))
    height = min(7.4, max(5.2, 1.2 + 3.25 * (lim[1] - lim[0]) / (lim[3] - lim[2]) / squeeze))
    fig, ax = plt.subplots(figsize=(3.85, height))
    with open(os.path.join(HERE, "taiwan_coast.json")) as f:       # shortcut: only Taiwan has a coastline, add a world file when needed
        for line in json.load(f):
            ax.plot(*zip(*line), color="0.45", lw=0.8)
    used = {r["sta"] for r in rows if r["pwt"]}                    # sets: a station picked on two sensors counts once
    for names, face, lab in ((used, "#2563eb", "weight > 0"), ({r["sta"] for r in rows} - used, "white", "weight 0")):
        p = [d["coords"][x] for x in sorted(names) if x in d["coords"]]
        if p:
            ax.scatter([q[1] for q in p], [q[0] for q in p], marker="^", s=20, c=face, edgecolors="#2563eb", lw=0.8, label=f"{len(p)} stations, P {lab}")
    if pending:
        p = [d["coords"][x] for x in pending if x in d["coords"]]
        far = sum(not (lim[0] < la < lim[1] and lim[2] < lo < lim[3]) for la, lo in p)
        ax.scatter([q[1] for q in p], [q[0] for q in p], marker="^", s=20, c="0.8", edgecolors="0.5", lw=0.8, 
                   label=f"{len(p)} stations, not picked" + (f" ({far} off the map)" if far else ""))
    for name in used & set(d["coords"]):
        la, lo = d["coords"][name]
        ax.annotate(name, (lo, la), xytext=(3, 2), textcoords="offset points", fontsize=6)
    ax.plot(s["lon"], s["lat"], "*", c="#dc2626", ms=11, mec="k", mew=0.5, label="This study (HYPO71)")
    for c, m in zip(d["refs"], "oDs^v"):
        ax.plot(c["lon"], c["lat"], m, mfc="none", mec="k", ms=4.5, mew=0.8, label=c["name"])
    ax.set(xlabel="Longitude (°E)", ylabel="Latitude (°N)", xlim=lim[2:], ylim=lim[:2], aspect=1 / squeeze)
    ax.locator_params(nbins=6)
    ax.legend(fontsize=6.5, loc="upper center", bbox_to_anchor=(0.45, 0), borderaxespad=4.6, ncol=2, frameon=False)      # below the map: it hides nothing
    save(fig, "fig1_station_map.png")

    # 2 record section
    sos, size = {}, rows[-1]["dist"] / 45
    end = max(max(p["t"] for ph, p in r["picks"].items() if ph != "F") + rel(r) for r in rows) + 15
    fig, ax = plt.subplots(figsize=(3.1, height))
    named = -math.inf
    for r in rows:
        tr = trace(folder, r["key"], "Z")
        if tr is None:
            continue
        t, a, _ = tr
        fs = round(1 / (t[1] - t[0]))
        if fs not in sos:
            sos[fs] = butter(4, [1, 10], "band", fs=fs, output="sos")
        t = t + rel(r)
        m = (t > -5) & (t < end)
        a = sosfiltfilt(sos[fs], a)[m]
        ax.plot(t[m], r["dist"] + size * a / np.abs(a).max(), "k", lw=0.25)
        for ph, c in COLORS.items():
            if ph in r["picks"]:
                x = r["picks"][ph]["t"] + rel(r)
                ax.plot([x, x], [r["dist"] - 0.75 * size, r["dist"] + 0.75 * size], c=c, lw=1)
        if r["dist"] - named > rows[-1]["dist"] / (12 * height):                   # no room for the names of stations at almost the same distance
            ax.text(end * 1.01, r["dist"], r["sta"], fontsize=5, va="center")
            named = r["dist"]
    for ph, c in COLORS.items():
        ax.plot([], [], c=c, label=f"{ph} pick")
    ax.set(xlabel="Time after origin (s)", ylabel="Epicentral distance (km)", xlim=(-5, end))
    ax.legend(loc="lower right", fontsize=6)
    save(fig, "fig2_record_section.png")
    matplotlib.rcParams["font.size"] = 10

    # 3 picks at the three nearest stations that have P and S
    near = [r for r in rows if "S" in r["picks"]][:3]
    if not near:
        raise RuntimeError("Pick S at one station or more first.")
    end = max(r["picks"]["S"]["t"] + rel(r) for r in near) + 8
    fig, axs = plt.subplots(2 * len(near), 1, figsize=(7, 1.35 * 2 * len(near)), sharex=True, squeeze=False)
    for i, r in enumerate(near):
        for j, comp in enumerate("ZH"):
            ax = axs[2 * i + j, 0]
            tr = trace(folder, r["key"], comp)
            if tr is None:
                continue
            t, a, chan = tr
            t = t + rel(r)
            m = (t > 0) & (t < end)
            ax.plot(t[m], a[m] / np.abs(a[m]).max(), "k", lw=0.5)
            for ph, c in COLORS.items():
                ax.axvline(r["picks"][ph]["t"] + rel(r), c=c, lw=1.2)
            ax.set_ylabel(f"{r['sta']}\n{chan}", fontsize=8)
            ax.set_yticks([])
    axs[-1, 0].set(xlabel="Time after origin (s); green = P pick, red = S pick", xlim=(0, end))
    save(fig, "fig3_near_station_picks.png")

    # 4 residuals
    fig, ax = plt.subplots(figsize=(7, 3.6))
    for ph, rk, wk in (("P", "pres", "pwt"), ("S", "sres", "swt")):
        for used in (True, False):
            q = [r for r in rows if r[rk] is not None and bool(r[wk]) == used]
            ax.scatter([r["dist"] for r in q], [r[rk] for r in q], s=26, c=COLORS[ph] if used else "none", edgecolors=COLORS[ph],
                       label=f"{ph}, weight {'> 0' if used else '0'}")
    ax.axhline(0, c="k", lw=0.8)
    ax.axvline(d["control"]["xfar"], c="0.5", ls="--", lw=0.8)
    ax.set(xlabel="Epicentral distance (km); dashed line = XFAR", ylabel="Residual, observed - calculated (s)")
    ax.legend(fontsize=7, ncol=2)
    save(fig, "fig4_residuals.png")

    # 5 automatic minus manual picks, one row per method
    if d["auto"]:
        fig, axs = plt.subplots(1, 2, figsize=(7, 0.8 + 0.38 * len(d["auto"])), sharey=True)
        for ax, ph in zip(axs, "PS"):
            ax.axvspan(-0.5, 0.5, color="0.92")
            for i, c in enumerate(d["auto"].values()):
                v = np.array(c[ph]["diffs"])
                ax.plot(np.clip(v, -4, 4), np.full(len(v), i), "|", ms=9, c=COLORS[ph])
                if len(v):
                    ax.plot(np.clip(np.median(v), -4, 4), i, "o", ms=5, mfc="white", mec="k")
            ax.set(title=f"{ph} picks", xlabel="Automatic - manual (s)", xlim=(-4.2, 4.2))
        axs[0].set(yticks=range(len(d["auto"])), yticklabels=list(d["auto"]), ylim=(len(d["auto"]) - 0.5, -0.5))
        save(fig, "fig5_auto_vs_manual.png")


def report_text(d, folder, n_folder, pending):
    s, rows, cc = d["summary"], d["rows"], d["control"]
    fm = lambda v, p=2: "" if v is None else f"{v:.{p}f}"                       # noqa: E731
    table = lambda head, body: "\n".join(["| " + " | ".join(head) + " |",                                    # noqa: E731
                                          "|" + "".join("-" * max(3, *(len(str(r[i])) for r in [head, *body])) + "|" for i in range(len(head)))]    # widths
                                         + ["| " + " | ".join(map(str, b)) + " |" for b in body])
    used = [r for r in rows if r["pwt"]]
    nP, nS = len(used), sum(1 for r in rows if r["swt"])
    big = [r["sta"] for r in used if abs(r["pres"]) > 1 or (r["swt"] and abs(r["sres"]) > 1)]
    far = [r["pres"] for r in rows if not r["pwt"]]
    mags = {r["sta"]: r["fmag"] for r in rows if r["fmag"] is not None}
    vals = list(mags.values())
    md, mag = s["mag"], d["magnitude"]
    ml = lambda near: [r["ml"] for r in rows if r["ml"] is not None and (r["dist"] <= 80) == near]           # noqa: E731
    mean = lambda v: fm(sum(v) / len(v)) if v else "-"                                                      # noqa: E731
    cap = [magnitude.duration_magnitude(r["end"] - r["picks"]["P"]["t"], r["dist"]) for r in rows if r["fmag"] is not None]
    low = [k for k, v in mags.items() if v < (md or 0) - 0.5]
    ends = {}
    for r in rows:
        if "F" in r["picks"]:
            ends.setdefault((tuple(r["ref"]), round(r["picks"]["F"]["t"], 2)), []).append(r["sta"])
    shared = [x for v in ends.values() if len(v) > 2 for x in v]
    conv = [fm(a * md + b) for _, a, b in magnitude.MD_ML] if md else ["-"]
    comp = [["**This study (HYPO71)**", s["time"], f"{s['lat']:.4f}", f"{s['lon']:.4f}", fm(s["depth"], 1), ", ".join(f"{n} {fm(v)}" for n, v in (("MD", md), ("ML", mag["ml"])) if v is not None), "-"]]
    off = lambda lat, lon: fm(float(gridloc.distance(s["lat"], s["lon"], lat, lon)), 1)                    # noqa: E731
    refs, auto = d["refs"], d["auto"]
    comp += [[c["name"], c["utc"][11:22], c["lat"], c["lon"], c["depth"], f"{c['magtype']} {c['mag']}", off(c["lat"], c["lon"])] for c in refs]
    ref = refs[0] if refs else dict(name="-", url="-", retrieved="-", mag=0, lat=0, lon=0)                  # only used inside <!--ref-->
    from_ref = lambda x: fm(float(gridloc.distance(x["lat"], x["lon"], ref["lat"], ref["lon"])), 1)        # noqa: E731
    best = {ph: max(((c[ph]["within"], m) for m, c in auto.items() if c[ph]["both"] >= 5), default=None) for ph in "PS"}
    values = dict(
        date=s["date"], time=s["time"], lat=f"{s['lat']:.4f}", lon=f"{s['lon']:.4f}", lat_text=s["lat_text"], lon_text=s["lon_text"],
        depth=fm(s["depth"], 1), md=fm(md), n=s["n"], gap=s["gap"], dmin=fm(s["dmin"], 1), rms=fm(s["rms"]), erh=s["erh"], erz=s["erz"],
        q=s["qm"][:1], n_folder=n_folder, n_picked=len({r["sta"] for r in rows}), n_pending=len(pending), pending=", ".join(pending) or "none", nP=nP, nS=nS,
        ztr=cc["ztr"], xnear=cc["xnear"], xfar=cc["xfar"], pos=cc["pos"],
        table_result=table(["Solution", "Origin (UTC)", "Lat °N", "Lon °E", "Depth km", "Magnitude", "Offset km"], comp),
        table_ml=table(["Relation", "Equation", "ML"], [[n, f"ML = {a:.2f} MD {b:+.2f}", c] for (n, a, b), c in zip(magnitude.MD_ML, conv) if md]
                       + [["**Amplitude, Shin (1993)**", "ML = log10 A - log10 A0, A = vector sum", f"{fm(mag['ml'])}\u00a0±\u00a0{fm(mag['ml_sd'])}"],
                          ["**Amplitude, Guan et al. (2020)**", "ML = log10 A - log10 A0, A = mean", f"{fm(mag['guan'])}\u00a0±\u00a0{fm(mag['guan_sd'])}"]]),
        ml=fm(mag["ml"]), ml_sd=fm(mag["ml_sd"]), ml_n=mag["ml_n"], guan=fm(mag["guan"]), ml_near=mean(ml(True)), ml_far=mean(ml(False)),
        md_cap=mean(cap), md_need=fm((ref["mag"] - 0.03) / 1.12), ml_ref=ref["mag"], ml_low=min(conv), ml_high=max(conv),
        n_layers=d["n_layers"],
        table_used=table(["Station", "Dist km", "Azim °", "P pick", "P res s", "P wt", "S pick", "S res s", "S wt", "MD", "ML"],
                         [[r["sta"], r["dist"], int(r["az"]), r["prmk"], fm(r["pres"]), fm(r["pwt"]), r["srmk"], fm(r["sres"]),
                           fm(r["swt"], 1), fm(r["fmag"]), fm(r["ml"])] for r in rows if r["pwt"]]),
        big=", ".join(big) or "none", far_mean=fm(sum(far) / len(far)) if far else "-", n_far=len(far),
        n_md=len(vals), md_min=fm(min(vals, default=None)), md_max=fm(max(vals, default=None)), low=", ".join(low) or "none",
        shared_note=(f"At {len(shared)} stations ({', '.join(shared)}) the coda end F has the same clock time as at other stations, so these "
                     "durations are not independent measurements and should be picked again." if shared else
                     "No coda end time is shared by more than two stations."),
        compare=("The epicentre is " + ", ".join(f"{c[-1]} km from {c[0]}" for c in comp[1:]) + ". The depth differs from "
                 + ", ".join(f"{c['name']} by {abs(s['depth'] - c['depth']):.1f} km" for c in refs) + f", against a vertical standard error of "
                 f"{s['erz']} km." if refs else "[AUTHOR: compare with a published solution of this earthquake.]"),
        ref_name=ref["name"], ref_url=ref["url"], ref_date=ref["retrieved"],
        table_auto=table(["Method", "Phase", "Auto", "Both", "Median s", "Mean s", "Std s", "≤ 0.5 s"],
                         [[m, ph, c["n_auto"], c["both"], *([f"{c['median']:+.2f}", f"{c['mean']:+.2f}", fm(c["std"]),
                                                            f"{c['within']:.0%}"] if c["both"] else [""] * 4)]
                          for m, phases in auto.items() for ph, c in phases.items()]),
        table_solutions=table(["Picks", "Locator", "Origin (UTC)", "Lat °N", "Lon °E", "Depth km", "ML"] + ["Offset km"] * bool(refs),
                              [[n, loc.split()[-1].strip("()"), x["utc"][11:], fm(x["lat"]), fm(x["lon"]),
                                fm(x["depth"], 1) + ("" if x["erz"] is None else f"\u00a0±\u00a0{x['erz']:.1f}"), fm(x["magnitude"]["ml"])] + [from_ref(x)] * bool(refs)
                               for (n, loc), x in d["solutions"].items()]),
        best=" ".join(f"For {ph}, {b[1]} is closest to the manual picks: {b[0]:.0%} within 0.5 s at the {auto[b[1]][ph]['both']} "
                      f"stations that have both, out of {auto[b[1]][ph]['n_manual']} manual picks."
                      for ph, b in best.items() if b))
    own = os.path.join(folder, "report_template.md")
    with open(own if os.path.isfile(own) else os.path.join(HERE, "report_template.md"), encoding="utf-8") as f:
        text = f.read()
    for part, there in (("auto", auto), ("ref", refs), ("md", md), ("ml", mag["ml"])):        # parts of the text for things a report may not have
        if not there:
            text = re.sub(f"<!--{part}-->.*?<!--/{part}-->", "", text, flags=re.S)
        text = re.sub(f"<!--/?{part}-->", "", text)
    return text.format(**values)


def make(folder, model):
    """-> (output folder, docx path or None)"""
    d = load(folder, model)
    stations = sorted({os.path.basename(f).split(".")[1] for f in glob.glob(os.path.join(glob.escape(folder), "*.SAC"))})
    picked = {r["sta"] for r in d["rows"]}
    pending = [x for x in stations if x[:4] not in picked]
    out = os.path.join(folder, "report")
    os.makedirs(out, exist_ok=True)
    figures(d, folder, out, pending)
    cols = ["sta", "dist", "az", "prmk", "pres", "pwt", "srmk", "sres", "swt", "fmp", "fmag", "ml"]
    with open(os.path.join(out, "stations.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, cols, extrasaction="ignore")
        w.writeheader()
        w.writerows({k: round(v, 2) if isinstance(v, float) else v for k, v in r.items()} for r in d["rows"])
    with open(os.path.join(out, "report.md"), "w", encoding="utf-8") as f:
        f.write(report_text(d, folder, len(stations), pending))
    docx = None
    if shutil.which("pandoc"):
        docx = f"Report_{dt.datetime.now():%Y%m%d-%H%M%S}.docx"
        subprocess.run(["pandoc", "report.md", "--reference-doc", os.path.join(HERE, "reference.docx"), "-o", docx], cwd=out, check=True, capture_output=True)
        docx = os.path.join(out, docx)
    return out, docx

