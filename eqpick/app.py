"""The window of eqpick.

1 Picking                manual P, S and F picks with onset (I/E), first motion and weight (0-4), here or in SAC's own window
2 Automatic picking      conventional and AI pickers, associated to one earthquake and compared with the manual picks
3 Location and report    HYPO71 and grid search for every pick set, compared with published solutions
"""
import datetime as dt
import json
import math
import os
import queue
import shutil
import threading
import tkinter as tk
from tkinter import filedialog, messagebox

import customtkinter as ctk
import numpy as np
from PIL import Image
from scipy.signal import butter, sosfilt, sosfiltfilt

from . import EXAMPLE, LOGO, autopick, gridloc, hypo71, magnitude, report, sac, solutions
from .picks import PickStore, clock, envelope, kpkid, load_copy, parse_kpkid, read_sac, write_header_picks, write_hypo

OK, BAD, WARN = "#16a34a", "#dc2626", "#d97706"
CONFIG = os.path.expanduser("~/.config/eqpick.json")
PICK_COL = {"P": "#16a34a", "S": "#dc2626", "F": "#0891b2"}
CURVES = (("Detection", "earthquake", "#2563eb"), ("P", "P", PICK_COL["P"]), ("S", "S", PICK_COL["S"]))
# low and high corner in Hz; "" = open.  The band-passes and HP 3 Hz are defaults of SeisComP's picker, HP 0.5 Hz is the example in its
# manual; it has no low-pass by default, so these two have the upper corners of the band-passes.
FILTERS = {"LP 2 Hz": ("", "2"), "LP 5 Hz": ("", "5"), "BP 0.7 - 2 Hz": ("0.7", "2"), "BP 1 - 5 Hz": ("1", "5"),
           "HP 0.5 Hz": ("0.5", ""), "HP 3 Hz": ("3", "")}
SAC_DIR = "sac_ppk"                    # copies of the files for SAC's own picking window; the originals are never changed

PICK_HELP = """A pick is written as in SAC and HYPO71: onset, phase, first motion, weight. Examples: IPU0, EP 2, ISD1.
  Onset     I = impulsive (sharp), E = emergent (gradual)
  Weight    0 = full weight, 1 = 3/4, 2 = 1/2, 3 = 1/4, 4 = not used
  F         end of the coda, for the duration magnitude

Mouse
  Navigate: drag = move, wheel = zoom, Ctrl+drag = zoom to a box, double-click = show all
  P, S or F: click = set the pick, drag its line = move it. Right-click a line = delete it

Keys over the traces, the same as in SAC
  P S F = pick at the mouse      I E = onset      U D + - space = first motion      0 to 4 = weight
  As in SAC, onset, motion and weight come before P or S: i u 0 p, then e d 2 s. They stay for the next picks until you
  change them. To correct a pick, use the P and S boxes above the traces, or pick again.
  Delete = remove the nearest pick      arrows = other station, amplitude      Page Up, Page Down = zoom      R = show all

Filter
  Choose one from the list, or type your own corners in Hz and press Enter. Leave the first one empty for a low-pass, the second
  one for a high-pass. Filters are Butterworth, 3rd order as in SeisComP, and only change what you see, never the files.
  Zero phase can move the onset earlier, so check the pick without a filter.

Save
  Every change is saved at once in manual_picks.json, and in picks.hpf for HYPO71. Ctrl+S saves again and shows where.
  Save a copy (Ctrl+Shift+S) keeps this version under another name. Open a copy (Ctrl+O) brings it back."""


# --------------------------------------------------------------------------
# three components of one station on one canvas
# --------------------------------------------------------------------------
class TraceView:
    LEFT, RIGHT, TOP, BOT = 62, 14, 8, 24

    def __init__(self, app, parent):
        self.app = app
        self.cv = tk.Canvas(parent, highlightthickness=0)
        self.key = None
        self.x0 = self.x1 = None          # visible time window; None = whole trace
        self.gain = 1.0
        self.n = 3                        # panels, one below the other
        self.cache = {}
        self.geom = None
        self.drag = self.pan = self.zbox = None
        self.mouse = None                 # where the mouse is over the traces
        self._pending = False
        self.cv.bind("<Configure>", lambda e: self.cv.after_idle(self.draw))
        c = self.cv
        c.bind("<Enter>", lambda e: c.focus_set())
        c.bind("<Button-1>", lambda e: c.focus_set(), add="+")
        c.bind("<Motion>", self._motion)
        c.bind("<Leave>", self._leave)
        c.bind("<Button-1>", self._down)
        c.bind("<B1-Motion>", self._move)
        c.bind("<ButtonRelease-1>", self._up)
        c.bind("<Double-Button-1>", self._dbl)
        c.bind("<Control-Button-1>", self._zb_start)
        c.bind("<Control-B1-Motion>", self._zb_move)
        c.bind("<Control-ButtonRelease-1>", self._zb_end)
        c.bind("<Button-3>", self._right)
        c.bind("<Button-2>", self._pan_start)
        c.bind("<B2-Motion>", self._move)
        c.bind("<ButtonRelease-2>", lambda e: setattr(self, "pan", None))
        c.bind("<MouseWheel>", lambda e: self._wheel(1 if e.delta > 0 else -1, e.x))
        c.bind("<Shift-MouseWheel>", lambda e: self._wheel(1 if e.delta > 0 else -1, e.x, True))
        c.bind("<Button-4>", lambda e: self._wheel(1, e.x))
        c.bind("<Button-5>", lambda e: self._wheel(-1, e.x))
        c.bind("<Shift-Button-4>", lambda e: self._wheel(1, e.x, True))
        c.bind("<Shift-Button-5>", lambda e: self._wheel(-1, e.x, True))
        c.bind("<KeyPress>", self._key)

    # ---- data ----
    def load(self, path):
        """(header info, samples to show); the filter only changes the picture, never the file"""
        band = self.app.band()
        try:
            sig = (path, os.stat(path).st_mtime, band)
            if sig not in self.cache:
                if len(self.cache) > 60:
                    self.cache.clear()
                info, data = read_sac(path)
                data = np.asarray(data, float)
                if band:
                    low, high, zero = band
                    corners, kind = ((low, high), "band") if low and high else (low, "high") if low else (high, "low")
                    sos = butter(3, corners, kind, fs=1 / info["delta"], output="sos")
                    data = (sosfiltfilt if zero else sosfilt)(sos, data - data[:100].mean())
                self.cache[sig] = (info, data)
            return self.cache[sig]
        except (OSError, ValueError) as e:
            self.app.status(f"{os.path.basename(path)}: {e}", BAD)
            return None

    def set_group(self, key, reset=True):
        self.key = key
        if reset:
            self.x0 = self.x1 = None
        self.draw()

    # ---- geometry ----
    def x2t(self, x):
        g = self.geom
        return g["t0"] + (x - g["left"]) / max(g["W"] - g["left"] - g["right"], 1) * (g["t1"] - g["t0"])

    def t2x(self, t):
        g = self.geom
        return g["left"] + (t - g["t0"]) / max(g["t1"] - g["t0"], 1e-9) * (g["W"] - g["left"] - g["right"])

    def window(self, data, b, dt):
        """the samples in the visible time window, and the x of the first and the last one; a component can be shorter than the others"""
        g = self.geom
        i0, i1 = max(0, math.ceil((g["t0"] - b) / dt - 1e-6)), min(len(data) - 1, math.floor((g["t1"] - b) / dt + 1e-6))
        return data[i0:max(i0, i1 + 1)], self.t2x(b + i0 * dt), self.t2x(b + i1 * dt)

    # ---- drawing ----
    def draw(self):
        cv = self.cv
        cv.delete("all")
        fg, grid = "#5b6075", "#d8dbe8"
        cv.configure(bg="#ffffff")
        W, H = max(cv.winfo_width(), 200), max(cv.winfo_height(), 200)
        self.geom = None
        names = self.app.group_files(self.key) if self.key else {}
        if not names:
            cv.create_text(W / 2, H / 2, text="Choose a station", fill=fg)
            return
        loaded = {c: self.load(os.path.join(self.app.folder, names[c])) for c in "ZNE" if c in names}
        infos = [d[0] for d in loaded.values() if d]
        if not infos:
            cv.create_text(W / 2, H / 2, text="The files of this station could not be shown.", fill=fg)
            return
        tmin = min(i["b"] for i in infos)
        tmax = max(i["b"] + i["delta"] * (i["npts"] - 1) for i in infos)
        t0 = max(self.x0, tmin) if self.x0 is not None else tmin
        t1 = min(self.x1, tmax) if (self.x1 is not None and self.x1 > t0) else tmax
        left, right, top, bot = self.LEFT, self.RIGHT, self.TOP, self.BOT
        ph = (H - top - bot) / self.n
        self.geom = dict(t0=t0, t1=t1, tmin=tmin, tmax=tmax, left=left, right=right, top=top, ph=ph, W=W, H=H,
                         ref=infos[0]["ref"], sta=infos[0]["sta"])
        for i, comp in enumerate("ZNE"):
            y0 = top + i * ph
            cv.create_rectangle(left, y0 + 2, W - right, y0 + ph - 2, outline=grid)
            pn = sac.parse_name(names.get(comp, ""))
            cv.create_text(8, y0 + ph / 2, anchor="w", text=pn[3] if pn else comp, fill=fg, font=("TkDefaultFont", 11, "bold"))
            if not loaded.get(comp):
                cv.create_text(left + 10, y0 + ph / 2, anchor="w", text="no file", fill=fg)
                continue
            info, data = loaded[comp]
            seg, xa, xb = self.window(data, info["b"], info["delta"])
            if len(seg) < 2:
                continue
            seg = seg - np.median(seg)                                    # raw counts have an offset
            lo, hi = envelope(seg, int(xb - xa))
            mx = np.abs(seg).max() or 1.0
            ymid, k, m, lim = y0 + ph / 2, self.gain / mx * (ph / 2 - 6), len(lo), ph / 2 - 3
            span = (xb - xa) / max(m - 1, 1)
            pts = [(xa + j * span, ymid - max(-lim, min(lim, hi[j] * k))) for j in range(m)]
            pts += [(xa + j * span, ymid - max(-lim, min(lim, lo[j] * k))) for j in range(m - 1, -1, -1)]
            cv.create_polygon([c for p in pts for c in p], fill="#1e293b", outline="#1e293b")
            cv.create_text(W - right - 4, y0 + 10, anchor="e", fill=fg, font=("TkDefaultFont", 9), text=f"peak {mx:.2e}")
        # time axis
        ya = H - bot
        step = 10 ** int(len(str(int(max(t1 - t0, 1)))) - 1)
        for mult in (1, 2, 5, 10):
            if (t1 - t0) / (step * mult) <= 10:
                step *= mult
                break
        t = (int(t0 / step) + (1 if t0 % step else 0)) * step
        while t <= t1:
            x = self.t2x(t)
            cv.create_line(x, ya - 3, x, ya + 3, fill=fg)
            cv.create_text(x, ya + 12, text=f"{t:g}", fill=fg, font=("TkDefaultFont", 9))
            t += step
        cv.create_text(8, ya + 12, anchor="w", text="seconds", fill=fg, font=("TkDefaultFont", 9))
        self.draw_picks()
        self.draw_line()

    def draw_picks(self):
        """manual picks: solid line, SAC name at the top.  Automatic picks: dashed line, method at the bottom."""
        cv, g = self.cv, self.geom
        cv.delete("pk")
        if not g:
            return
        y1, y2 = g["top"] + 2, g["H"] - self.BOT - 2
        for n, (method, picks) in enumerate(self.app.auto_picks_of(self.key)):
            for name, p in picks.items():
                if g["t0"] <= p["t"] <= g["t1"]:
                    x = self.t2x(p["t"])
                    cv.create_line(x, y1, x, y2, fill=PICK_COL[name], dash=(4, 4), tags="pk")
                    cv.create_text(x + 3, y2 - 8 - 13 * n, anchor="w", text=f"{method} {kpkid(name, p)}",
                                   fill=PICK_COL[name], font=("TkDefaultFont", 8), tags="pk")
        for name, p in self.app.pickstore.get(self.key).items():
            if g["t0"] <= p["t"] <= g["t1"]:
                x, col = self.t2x(p["t"]), PICK_COL.get(name, "#d97706")
                cv.create_line(x, y1, x, y2, fill=col, width=2, tags="pk")
                cv.create_text(x + 4, y1 + (25 if name == "S" else 9), anchor="w", text=kpkid(name, p) if name in ("P", "S") else name, fill=col,
                               font=("TkDefaultFont", 10, "bold"), tags="pk")

    # ---- interaction ----
    # Navigate mode (default): left-drag pans, wheel zooms, Ctrl+drag zooms a box, double-click resets.
    # Pick mode (P / S / F chosen): click sets the pick, drag a pick line moves it.
    def request_draw(self):
        if not self._pending:
            self._pending = True
            self.cv.after(25, self._do_draw)

    def _do_draw(self):
        self._pending = False
        self.draw()

    def _inside(self, x):
        g = self.geom
        return bool(g) and g["left"] <= x <= g["W"] - g["right"]

    def _nearest(self, x, maxpx=5, only=None):
        picks = self.app.pickstore.get(self.key)
        best, bd = None, maxpx + 1
        for name, p in picks.items():
            if only and name != only:
                continue
            d = abs(self.t2x(p["t"]) - x)
            if d < bd:
                best, bd = name, d
        return best

    def _motion(self, e):
        self.mouse = e.x
        self.draw_line()

    def _leave(self, _):
        self.mouse = None
        self.draw_line()

    def draw_line(self):
        """One vertical line in place of the mouse pointer: it marks where a pick would go."""
        cv, g, x = self.cv, self.geom, self.mouse
        cv.delete("xh")
        inside = x is not None and self._inside(x)
        cv.configure(cursor="none" if inside else "")
        if inside:
            cv.create_line(x, g["top"], x, g["H"] - self.BOT, fill="#f59e0b", tags="xh")
            self.app.on_hover(self.x2t(x), g)

    def _down(self, e):
        if not self.geom:
            return
        mode = self.app.v_ptype.get()
        if mode == "Navigate":
            self.pan = (e.x, self.geom["t0"], self.geom["t1"])
            return
        if not self._inside(e.x):
            return
        near = self._nearest(e.x, only=mode)
        if near:
            self.drag = near
        else:
            self.app.pick_set(mode, self.x2t(e.x), persist=True)
            self.draw_picks()
            self.app.pick_oneshot()

    def _move(self, e):
        if self.pan:
            self._pan_to(e.x)
        elif self.drag and self.geom:
            x = min(max(e.x, self.geom["left"]), self.geom["W"] - self.geom["right"])
            self.app.pick_set(self.drag, self.x2t(x), persist=False)
            self.draw_picks()
        self._motion(e)

    def _up(self, e):
        if self.pan:
            self.pan = None
        elif self.drag:
            self.app.pick_done()
            self.drag = None
            self.app.pick_oneshot()

    def _dbl(self, e):
        if self.app.v_ptype.get() == "Navigate":
            self.x0 = self.x1 = None
            self.pan = None
            self.draw()

    def _right(self, e):
        if self.geom:
            near = self._nearest(e.x, 10)
            if near:
                self.app.pick_del(near)
                self.draw_picks()

    def _pan_start(self, e):
        if self.geom:
            self.pan = (e.x, self.geom["t0"], self.geom["t1"])

    def _pan_to(self, x):
        g = self.geom
        if not (self.pan and g):
            return
        span = self.pan[2] - self.pan[1]
        a = self.pan[1] - (x - self.pan[0]) / max(g["W"] - g["left"] - g["right"], 1) * span
        b = a + span
        if a < g["tmin"]:
            a, b = g["tmin"], g["tmin"] + span
        if b > g["tmax"]:
            a, b = g["tmax"] - span, g["tmax"]
        self.x0, self.x1 = a, b
        self.request_draw()

    # box zoom (Ctrl + drag)
    def _zb_start(self, e):
        if self._inside(e.x):
            self.zbox = e.x

    def _zb_move(self, e):
        if self.zbox is not None and self.geom:
            g = self.geom
            self.cv.delete("zb")
            self.cv.create_rectangle(self.zbox, g["top"], e.x, g["H"] - self.BOT, outline="#f59e0b", dash=(4, 3),
                                     tags="zb")
        self._motion(e)

    def _zb_end(self, e):
        if self.zbox is None or not self.geom:
            return
        a, b = sorted((self.x2t(self.zbox), self.x2t(e.x)))
        self.zbox = None
        self.cv.delete("zb")
        if b - a > 0.05:
            self.x0, self.x1 = max(a, self.geom["tmin"]), min(b, self.geom["tmax"])
            self.draw()

    def _wheel(self, direction, x, shift=False):
        g = self.geom
        if not g:
            return
        if shift:   # shift + wheel = pan sideways
            step = (g["t1"] - g["t0"]) * 0.2 * (-direction)
            a, b = g["t0"] + step, g["t1"] + step
            if a < g["tmin"]:
                a, b = g["tmin"], g["tmin"] + (g["t1"] - g["t0"])
            if b > g["tmax"]:
                a, b = g["tmax"] - (g["t1"] - g["t0"]), g["tmax"]
            self.x0, self.x1 = a, b
            self.draw()
            return
        self.zoom(0.7 if direction > 0 else 1 / 0.7, self.x2t(min(max(x, g["left"]), g["W"] - g["right"])))

    def amp(self, f):
        self.gain = max(0.1, min(200.0, self.gain * f))
        self.draw()

    def show_all(self):
        self.x0 = self.x1 = None
        self.gain = 1.0
        self.draw()

    def zoom(self, factor, centre=None):
        g = self.geom
        if not g:
            return
        c = (g["t0"] + g["t1"]) / 2 if centre is None else centre
        a, b = c - (c - g["t0"]) * factor, c + (g["t1"] - c) * factor
        a, b = max(a, g["tmin"]), min(b, g["tmax"])
        if b - a < 0.05:
            return
        self.x0, self.x1 = (None, None) if (a <= g["tmin"] and b >= g["tmax"]) else (a, b)
        self.draw()

    def _key(self, e):
        """Same keys as SAC's own picking window, plus arrows for amplitude and station."""
        if e.state & 4:                   # Ctrl+S is Save, not a pick of S
            return
        k, ch, app, g = e.keysym, e.char, self.app, self.geom
        kl = k.lower()
        mx = self.cv.winfo_pointerx() - self.cv.winfo_rootx()
        here = bool(g) and self._inside(mx)
        if kl in ("p", "s", "f") and here:
            app.pick_set(kl.upper(), self.x2t(mx), persist=True)
            self.draw_picks()
        elif kl in ("i", "e"):
            app.set_next(onset=kl.upper())
        elif kl in ("u", "d"):
            app.set_next(pol=kl.upper())
        elif ch in ("+", "-"):
            app.set_next(pol=ch)
        elif k == "space":
            app.set_next(pol="")
        elif ch and ch in "01234":
            app.set_next(w=int(ch))
        elif kl in ("delete", "backspace") and g:
            near = self._nearest(mx, 10) or (app.v_ptype.get() if app.v_ptype.get() != "Navigate" else None)
            if near:
                app.pick_del(near)
                self.draw_picks()
        elif k == "backslash":
            app.pick_clear()
        elif k == "Escape":
            app.v_ptype.set("Navigate")
        elif k == "Left":
            app.pick_nav(-1)
        elif k == "Right":
            app.pick_nav(1)
        elif k == "Up":
            self.amp(1.25)
        elif k == "Down":
            self.amp(1 / 1.25)
        elif k == "Prior":
            self.zoom(0.7)
        elif k == "Next":
            self.zoom(1 / 0.7)
        elif kl in ("home", "r"):
            self.x0 = self.x1 = None
            self.draw()


class AutoView(TraceView):
    """The waveforms with the picks of one automatic method and, for AI, its probability curves.  Only to look at: nothing is picked here."""
    fit = False                           # True: the next drawing zooms to the picks of the station

    def set_group(self, key, reset=True):
        self.fit = True
        super().set_group(key, reset)

    def picks(self):
        """(manual picks, picks of the chosen method) at this station"""
        m = self.app.auto_method
        return self.app.pickstore.get(self.key), self.app.auto[m]["picks"].get(self.key, {"picks": {}})["picks"] if m else {}

    def draw(self):
        if self.cv.winfo_viewable():                                          # hidden: the tab draws it when it opens
            t = [d[ph]["t"] for d in self.picks() for ph in "PS" if ph in d]
            if self.fit and t:
                self.x0, self.x1 = min(t) - 10, max(min(t) + 50, max(t) + 20)
            self.fit = False
            self.curves = self.app.auto_curves(self.key)
            self.n = 3 if self.curves is None else 4
            super().draw()

    def draw_picks(self):
        cv, g = self.cv, self.geom
        cv.delete("pk")
        if not g:
            return
        if self.curves is not None:
            self._draw_curves(g["top"] + 3 * g["ph"])
        y1, y2 = g["top"] + 2, g["H"] - self.BOT - 2
        method, (manual, found) = self.app.auto_method, self.picks()
        if method and not found:
            cv.create_text(g["left"] + 8, y1 + 9, anchor="w", text=f"{method}: no pick kept at this station", fill="#5b6075", tags="pk")
        for name in "PS":
            for p, by_hand in ((manual.get(name), True), (found.get(name), False)):
                if p and g["t0"] <= p["t"] <= g["t1"]:
                    x, col = self.t2x(p["t"]), PICK_COL[name]
                    cv.create_line(x, y1, x, y2, fill=col, width=1 if by_hand else 2, dash=(4, 4) if by_hand else (), tags="pk")
                    if by_hand:
                        cv.create_text(x + 3, g["top"] + 3 * g["ph"] - (22 if name == "P" else 10), anchor="w", text=f"manual {kpkid(name, p)}", fill=col,
                                       font=("TkDefaultFont", 8), tags="pk")
                    else:
                        value = f"probability {p['q']:.2f}" if method in autopick.AI else f"signal/noise {p['q']:.0f}"
                        cv.create_text(x + 4, y1 + (9 if name == "P" else 25), anchor="w", text=f"{kpkid(name, p)}   {value}", fill=col,
                                       font=("TkDefaultFont", 10, "bold"), tags="pk")

    def _draw_curves(self, y0):
        cv, g, fg = self.cv, self.geom, "#5b6075"
        left, right, y1, y2 = g["left"], g["W"] - g["right"], y0 + 8, y0 + g["ph"] - 6
        y = lambda percent: y2 - (y2 - y1) * percent / 100                                                            # noqa: E731
        cv.create_rectangle(left, y0 + 2, right, y0 + g["ph"] - 2, outline="#d8dbe8", tags="pk")
        cv.create_text(8, y(65), anchor="w", text="Prob.", fill=fg, font=("TkDefaultFont", 11, "bold"), tags="pk")
        for v in (0, 100 * autopick.AI_THRESHOLD, 100):
            cv.create_text(left - 4, y(v), anchor="e", text=f"{v / 100:g}", fill=fg, font=("TkDefaultFont", 8), tags="pk")
        cv.create_line(left, y(100 * autopick.AI_THRESHOLD), right, y(100 * autopick.AI_THRESHOLD), fill="#9ca3af", dash=(2, 4), tags="pk")
        if not self.curves:
            cv.create_text((left + right) / 2, (y1 + y2) / 2, text="No probability curves yet: click Pick automatically.", fill=fg, tags="pk")
            return
        x = right - 6
        for name, label, col in reversed(CURVES):
            if name not in self.curves:
                continue
            seg, xa, xb = self.window(self.curves[name], g["tmin"], autopick.AI_DT)
            if len(seg) > 1:
                top = envelope(seg, int(xb - xa))[1]
                cv.create_line([c for j, v in enumerate(top) for c in (xa + j * (xb - xa) / max(len(top) - 1, 1), y(int(v)))], fill=col,
                               width=1 if name == "Detection" else 2, tags="pk")
            x = cv.bbox(cv.create_text(x, y1 + 6, anchor="e", text=label, fill=col, font=("TkDefaultFont", 9, "bold"), tags="pk"))[0] - 10

    def _down(self, e):
        self._pan_start(e)

    def _dbl(self, e):
        self.pan = None
        self.show_all()

    def _right(self, e):
        pass

    def _key(self, e):
        if e.keysym in ("Left", "Right", "Up", "Down", "Prior", "Next", "Home", "r", "R"):
            super()._key(e)


# --------------------------------------------------------------------------
# main window
# --------------------------------------------------------------------------
class App(ctk.CTk):
    def __init__(self, folder=None):
        super().__init__(className="eqpick")
        ctk.set_appearance_mode("light")
        self.title("eqpick")
        self.tk.eval("package require msgcat; ::msgcat::mclocale en")     # else the file windows take the language of the computer
        self.iconphoto(True, tk.PhotoImage(file=LOGO))
        self.geometry("1440x860")
        self.minsize(1270, 700)
        self.files, self.groups, self.auto, self.sols = [], [], {}, {}
        self.outq, self.busy = queue.Queue(), False
        self.saved = ""                            # when the picks were saved last
        self.loading = False                       # True while the program itself fills the quality boxes
        self.next = dict(onset="I", pol="", w=0)   # onset, motion and weight of the next P or S pick, as in SAC
        self.auto_method, self.curves = None, {}   # the method shown on the automatic picking page; {AI method: probability curves}
        self.v_hover = tk.StringVar()              # the time at the mouse
        self.v_dir = tk.StringVar(value=folder or self._saved_dir())
        self.v_model = tk.StringVar(value="model.inp")
        self.pickstore = PickStore("")              # open_folder loads the real one
        self.mono = ("DejaVu Sans Mono", 10)
        self._topbar()
        self.tabs = ctk.CTkTabview(self, command=self._show_auto)      # the manual picks may have changed since the page was drawn
        self.tabs.pack(fill="both", expand=True, padx=12, pady=(0, 10))
        self._picking_tab(self.tabs.add("1  Picking"))
        self._auto_tab(self.tabs.add("2  Automatic picking"))
        self._location_tab(self.tabs.add("3  Location and report"))
        for key, cmd in (("<Control-s>", self.picks_save), ("<Control-S>", self.picks_copy), ("<Control-o>", self.picks_open)):
            self.bind(key, lambda e, cmd=cmd: cmd())
        self.protocol("WM_DELETE_WINDOW", self._close)
        self.after(100, self.open_folder)
        self.after(100, self._poll)

    # ---------------------------------------------------------------- folder, settings, background work
    def _topbar(self):
        r = ctk.CTkFrame(self, fg_color="transparent")
        r.pack(fill="x", padx=14, pady=(10, 4))
        ctk.CTkLabel(r, text="", image=ctk.CTkImage(Image.open(LOGO), size=(34, 34))).pack(side="left", padx=(0, 12))
        ctk.CTkLabel(r, text="Data folder").pack(side="left")
        e = ctk.CTkEntry(r, textvariable=self.v_dir, width=560)
        e.pack(side="left", padx=6)
        e.bind("<Return>", lambda ev: self.open_folder())
        self._button(r, "Browse", self._browse, 70)
        ctk.CTkLabel(r, text="   Model file").pack(side="left")
        ctk.CTkEntry(r, textvariable=self.v_model, width=100).pack(side="left", padx=6)
        for name, ok in (("HYPO71", hypo71.available()), ("SAC", sac.available())):
            ctk.CTkLabel(r, text=f"  {name} {'ready' if ok else 'not installed'}  ", corner_radius=10, text_color="white",
                         fg_color=OK if ok else "#6b7280").pack(side="right", padx=3)
        self.lbl_status = ctk.CTkLabel(self, text="", anchor="w", text_color="gray")
        self.lbl_status.pack(side="bottom", fill="x", padx=16, pady=(0, 6))

    def _button(self, parent, text, cmd, width=110, main=False, side="left"):
        kw = {} if main else dict(fg_color="transparent", border_width=1, text_color="gray15", hover_color="gray80")
        ctk.CTkButton(parent, text=text, command=cmd, width=width, height=28, **kw).pack(side=side, padx=3)

    def _check(self, parent, text, var, cmd=None, side="left"):
        ctk.CTkCheckBox(parent, text=text, variable=var, command=cmd, width=20, checkbox_width=18, checkbox_height=18
                        ).pack(side=side, padx=6)

    def _listbox(self, parent, width):
        lb = tk.Listbox(parent, width=width, font=self.mono, exportselection=False, activestyle="none", highlightthickness=0, bd=0,
                        bg="#ffffff", fg="#111827", selectbackground="#4f46e5")
        sb = tk.Scrollbar(parent, command=lb.yview)
        sb.pack(side="right", fill="y")
        lb.configure(yscrollcommand=sb.set)
        lb.pack(side="left", fill="both", expand=True)
        return lb

    @property
    def folder(self):
        return self.v_dir.get().strip()

    @property
    def model(self):
        return os.path.join(self.folder, self.v_model.get().strip() or "model.inp")

    @staticmethod
    def _saved_dir():
        try:
            with open(CONFIG) as f:
                d = json.load(f).get("dir", "")
            if os.path.isdir(d):
                return d
        except (OSError, ValueError):
            pass
        return EXAMPLE

    def _close(self):
        try:
            os.makedirs(os.path.dirname(CONFIG), exist_ok=True)
            with open(CONFIG, "w") as f:
                json.dump(dict(dir=self.folder), f)
        except OSError:
            pass
        self.destroy()

    def _browse(self):
        d = filedialog.askdirectory(initialdir=self.folder or None)
        if d:
            self.v_dir.set(d)
            self.open_folder()

    def open_folder(self):
        if not os.path.isdir(self.folder):
            messagebox.showerror("Data folder", f"Not a folder:\n{self.folder}")
            return
        try:
            store = PickStore(os.path.join(self.folder, solutions.PICKS_FILE))
        except ValueError as e:
            messagebox.showerror("Data folder", f"{solutions.PICKS_FILE} is damaged, so this folder was not opened:\n{e}")
            return
        self.pickstore, self.files, self.saved = store, sac.scan_folder(self.folder), ""
        self.auto, self.auto_method, self.curves = autopick.load_store(self.folder), None, {}
        self.groups = sorted({sac.group_key(f) for f, _, _ in self.files})
        self.view.cache.clear()
        for menu in (self.menu, self.auto_menu):
            menu.configure(values=self.groups or ["(no SAC files)"])
        self.select(self.groups[0] if self.groups else None)
        self._show_auto()
        folder = self.folder
        self.work("Magnitudes", lambda: magnitude.amplitudes(folder), lambda _: self._show_solutions())

    def status(self, text, color="gray"):
        self.lbl_status.configure(text=text, text_color=color)

    def work(self, what, func, done=None):
        """Run func in the background, then done(result) in the window.  func may put ("text", ...) in self.outq."""
        if self.busy:
            self.status("Please wait: the last task is still running.", WARN)
            return
        self.busy = True
        self.status(what + " ...", WARN)

        def go():
            try:
                self.outq.put(("done", (what, done, func())))
            except Exception as e:
                self.outq.put(("error", (what, e)))
        threading.Thread(target=go, daemon=True).start()

    def _poll(self):
        while not self.outq.empty():
            kind, val = self.outq.get()
            if kind == "text":
                self.status(val, WARN)
                continue
            self.busy = False
            if kind == "done":
                self.status(val[0] + ": done", OK)
                if val[1]:
                    val[1](val[2])
            else:
                self.status(val[0] + ": failed", BAD)
                messagebox.showerror(val[0], str(val[1]) or repr(val[1]))
        self.after(100, self._poll)

    # ---------------------------------------------------------------- 1 picking
    def _picking_tab(self, tab):
        r = ctk.CTkFrame(tab, fg_color="transparent")
        r.pack(fill="x")
        self._button(r, "◀", lambda: self.pick_nav(-1), 34)
        self.menu = ctk.CTkOptionMenu(r, values=[""], width=120, command=self.select)
        self.menu.pack(side="left", padx=3)
        self._button(r, "▶", lambda: self.pick_nav(1), 34)
        self.save_menu = tk.Menu(self, tearoff=0, font=("DejaVu Sans", 10))
        for text, key, cmd in (("Save", "Ctrl+S", self.picks_save), ("Save a copy ...", "Ctrl+Shift+S", self.picks_copy),
                               ("Open a copy ...", "Ctrl+O", self.picks_open)):
            self.save_menu.add_command(label=text, accelerator=key, command=cmd)
        self._button(r, "Save picks  ▾", lambda: self.save_menu.tk_popup(*self.winfo_pointerxy()), 104, main=True)
        self.lbl_count = ctk.CTkLabel(r, text="", text_color="gray")
        self.lbl_count.pack(side="left", padx=10)
        ctk.CTkLabel(r, textvariable=self.v_hover, font=self.mono).pack(side="left", padx=10)
        self._button(r, "Help", lambda: messagebox.showinfo("Picking", PICK_HELP), 56, side="right")
        self._view_buttons(r, lambda: self.view)
        self.v_sticky = tk.BooleanVar()
        self._check(r, "keep picking", self.v_sticky, side="right")

        r = ctk.CTkFrame(tab, fg_color="transparent")
        r.pack(fill="x", pady=6)
        self.v_ptype = tk.StringVar(value="Navigate")
        ctk.CTkSegmentedButton(r, values=["Navigate", "P", "S", "F"], variable=self.v_ptype).pack(side="left", padx=(3, 4))
        self.quality, self.q_label = {}, {}
        for ph in "PS":
            box = ctk.CTkFrame(r, corner_radius=8, border_width=1, border_color=PICK_COL[ph])
            box.pack(side="left", padx=6)
            self.q_label[ph] = ctk.CTkLabel(box, text=ph, width=62, text_color=PICK_COL[ph], font=ctk.CTkFont(size=14, weight="bold"))
            self.q_label[ph].pack(side="left", padx=(8, 2), pady=3)
            v = self.quality[ph] = dict(onset=tk.StringVar(value="I"), pol=tk.StringVar(value="none"), w=tk.StringVar(value="0"))
            for text, key, vals in (("onset", "onset", ["I", "E"]), ("motion", "pol", ["U", "D", "+", "-", "none"]), ("weight", "w", list("01234"))):
                ctk.CTkLabel(box, text=text, text_color="gray").pack(side="left", padx=(6, 2))
                ctk.CTkSegmentedButton(box, values=vals, variable=v[key], height=24).pack(side="left", padx=(0, 6), pady=3)
                v[key].trace_add("write", lambda *a, p=ph: self._quality_changed(p))

        r = ctk.CTkFrame(tab, fg_color="transparent")
        r.pack(fill="x", pady=(0, 6))
        self.v_filter, self.v_zero = tk.StringVar(value="No filter"), tk.BooleanVar()
        self.v_low, self.v_high = tk.StringVar(value="1"), tk.StringVar(value="10")
        ctk.CTkLabel(r, text="Filter").pack(side="left", padx=(4, 4))
        ctk.CTkOptionMenu(r, variable=self.v_filter, width=140, height=26, values=["No filter", *FILTERS, "Custom"],
                          command=self._filter_chosen).pack(side="left", padx=(0, 4))
        for v, text in ((self.v_low, "to"), (self.v_high, "Hz")):
            v.trace_add("write", lambda *a: self._corners_changed())
            e = ctk.CTkEntry(r, textvariable=v, width=46, height=26)
            e.pack(side="left", padx=2)
            e.bind("<Return>", lambda ev: self._redraw())
            ctk.CTkLabel(r, text=text, text_color="gray").pack(side="left", padx=2)
        self._check(r, "zero phase", self.v_zero, self._zero_changed)
        ctk.CTkLabel(r, text="      Compare with", text_color="gray").pack(side="left")
        self.v_overlay = tk.StringVar(value="no automatic picks")
        self.overlay_menu = ctk.CTkOptionMenu(r, variable=self.v_overlay, width=170, height=26, values=["no automatic picks"],
                                              command=lambda _: self.view.draw_picks())
        self.overlay_menu.pack(side="left", padx=4)
        self._button(r, "Clear station", self.pick_clear, 96, side="right")
        self._button(r, "Read picks from SAC files", self.import_originals, 170, side="right")
        self._button(r, "Pick in SAC (ppk)", self.sac_ppk, 140, side="right")

        body = ctk.CTkFrame(tab, fg_color="transparent")
        body.pack(fill="both", expand=True)
        side = ctk.CTkFrame(body, fg_color="transparent")
        side.pack(side="right", fill="y", padx=(8, 0))
        tk.Label(side, text=f"{'Station':<9}{'P':<5}{'time s':>7}  {'S':<5}{'S-P s':>6}", font=self.mono, bd=0, padx=0, anchor="w",
                 bg="#dbdbdb").pack(fill="x")
        self.table = self._listbox(side, 36)
        self.table.bind("<<ListboxSelect>>", lambda e: self._table_click())
        self.view = TraceView(self, body)
        self.view.cv.pack(side="left", fill="both", expand=True)

    def band(self):
        """(low, high, zero phase) of the display filter, or None.  low or high is None for a low-pass or high-pass."""
        try:
            low, high = (float(v.get()) if v.get().strip() else None for v in (self.v_low, self.v_high))
        except ValueError:
            return None
        ok = (low or high) and (low is None or 0 < low < float("inf")) and (high is None or (low or 0) < high < float("inf"))
        return (low, high, self.v_zero.get()) if ok and self.v_filter.get() != "No filter" else None

    def _filter_chosen(self, name):
        if name in FILTERS:
            self.v_low.set(FILTERS[name][0])
            self.v_high.set(FILTERS[name][1])
        self._redraw()
        if name == "Custom":
            self.status("Custom filter: type the low and the high corner in Hz, then Enter. One of them empty = low-pass or high-pass.")

    def _corners_changed(self):
        """The name of the filter follows the corners in the two boxes."""
        c = (self.v_low.get().strip(), self.v_high.get().strip())
        self.v_filter.set(next((n for n, x in FILTERS.items() if x == c), "Custom"))

    def _zero_changed(self):
        self._redraw()
        if self.v_zero.get():
            self.status("Zero phase can move the onset earlier: check the pick without a filter.", WARN)

    def _redraw(self):
        if self.v_filter.get() != "No filter" and self.band() is None:
            self.status("Filter: type corners in Hz, the low one below the high one.", WARN)
        self.view.draw()
        self.auto_view.draw()

    def _view_buttons(self, parent, view):
        for text, cmd, w in (("Show all", lambda: view().show_all(), 76), ("Amp +", lambda: view().amp(1.5), 58),
                             ("Amp -", lambda: view().amp(1 / 1.5), 58)):
            self._button(parent, text, cmd, w, side="right")

    def group_files(self, key):
        return {c: f for f, _, c in self.files if sac.group_key(f) == key and c in "ZNE"}

    def auto_picks_of(self, key):
        want = self.v_overlay.get()
        return [(m, r["picks"][key]["picks"]) for m, r in self.auto.items() if want in (m, "all methods") and key in r["picks"]]

    def select(self, key):
        for menu, view in ((self.menu, self.view), (self.auto_menu, self.auto_view)):
            menu.set(key or "(no SAC files)")
            view.set_group(key)
        self._load_quality()
        self.refresh_table()

    def pick_nav(self, d):
        if self.groups:
            self.select(self.groups[(self.groups.index(self.view.key) + d) % len(self.groups)])

    def _table_click(self):
        sel = self.table.curselection()
        if sel and self.groups[sel[0]] != self.view.key:
            self.select(self.groups[sel[0]])

    def refresh_table(self):
        top = self.table.yview()[0]
        self.table.delete(0, "end")
        for k in self.groups:
            p = self.pickstore.get(k)
            text = f"{k:<9}"
            if "P" in p:
                text += f"{kpkid('P', p['P']):<5}{p['P']['t']:7.2f}"
                if "S" in p:
                    text += f"  {kpkid('S', p['S']):<5}{p['S']['t'] - p['P']['t']:6.2f}"
            self.table.insert("end", text)
        if self.view.key in self.groups:
            i = self.groups.index(self.view.key)
            self.table.selection_set(i)
            self.table.yview_moveto(top)
            self.table.see(i)
        self.lbl_count.configure(text=f"{self.pickstore.count()} of {len(self.groups)} picked{self.saved}")

    def on_hover(self, t, g):
        p = self.pickstore.get(self.view.key).get("P")
        self.v_hover.set(f"{t:8.2f} s  {clock(g['ref'], t)} UTC" + (f"  P{t - p['t']:+7.2f} s" if p else ""))

    # ---- onset, first motion and weight: one box for P, one for S ----
    def _load_quality(self):
        """A box shows the quality of its pick on this station; without a pick, what the next pick will get."""
        self.loading = True
        for ph, v in self.quality.items():
            p = self.pickstore.get(self.view.key).get(ph)
            q = p or self.next
            v["onset"].set(q["onset"])
            v["pol"].set(q["pol"] or "none")
            v["w"].set(str(q["w"]))
            self.q_label[ph].configure(text=kpkid(ph, p) if p else f"no {ph}")
        self.loading = False

    def _quality_changed(self, ph):
        """A click in a box changes the pick of this station; without a pick, the next one."""
        if self.loading:
            return
        v, p = self.quality[ph], self.pickstore.get(self.view.key).get(ph)
        (self.next if p is None else p).update(onset=v["onset"].get(), pol=v["pol"].get().replace("none", ""), w=int(v["w"].get()))
        if p:
            self.pick_done()
            self.view.draw_picks()
        else:
            self._load_quality()

    def set_next(self, **quality):
        """keys I E U D + - space 0-4 over the traces"""
        self.next.update(quality)
        self._load_quality()

    # ---- changing picks ----
    def pick_set(self, ptype, t, persist=True):
        g = self.view.geom
        if not self.view.key or not g:
            return
        t = max(g["tmin"], min(g["tmax"], t))
        q = not persist and self.pickstore.get(self.view.key).get(ptype) or self.next          # a pick that is dragged keeps its own
        self.pickstore.set(self.view.key, g["sta"], g["ref"], ptype, t, *((q["onset"], q["pol"], q["w"]) if ptype != "F" else ()))
        if persist:
            self.pick_done()

    def pick_done(self):
        try:
            self.pickstore.save()
            write_hypo(self.pickstore, os.path.join(os.path.dirname(self.pickstore.path), "picks.hpf"))
            self.saved = f",  saved {dt.datetime.now():%H:%M:%S}"
        except OSError as e:
            self.saved = ",  NOT SAVED"
            messagebox.showerror("The picks could not be saved", str(e))
        self._load_quality()
        self.refresh_table()

    # ---- the menu Save picks ----
    def picks_save(self):
        if self.groups:
            self.pick_done()
            if "NOT" not in self.saved:
                self.status(f"Saved: {self.pickstore.path}, and picks.hpf for HYPO71", OK)

    def picks_copy(self):
        path = self.groups and filedialog.asksaveasfilename(
            title="Save a copy of the manual picks", initialdir=os.path.dirname(self.pickstore.path), defaultextension=".json",
            initialfile=f"picks_{dt.datetime.now():%Y%m%d_%H%M}.json", filetypes=[("Manual picks", "*.json")])
        if path:
            try:
                self.pickstore.save(path)
                self.status(f"Copy saved: {path}", OK)
            except OSError as e:
                messagebox.showerror("The copy could not be saved", str(e))

    def picks_open(self):
        path = self.groups and filedialog.askopenfilename(
            title="Open a copy of the manual picks", initialdir=os.path.dirname(self.pickstore.path),
            filetypes=[("Manual picks", "*.json"), ("Automatic backups", "*.bak")])
        if not path:
            return
        try:
            refs = {k: [read_sac(os.path.join(self.folder, f), want_data=False)[0]["ref"] for f in self.group_files(k).values()] for k in self.groups}
            data = load_copy(path, refs)
        except (OSError, ValueError) as e:
            messagebox.showerror("Open a copy", str(e))
            return
        if messagebox.askyesno("Open a copy", f"Replace the manual picks of {len(self.pickstore.data)} stations by the {len(data)} stations in\n"
                                              f"{os.path.basename(path)}?\nThe picks from before are kept in a .bak file."):
            self._backup()
            self.pickstore.data = data
            self.pick_done()
            self.select(self.view.key)
            self.status(f"Opened: {path}", OK)

    def _backup(self):
        store = self.pickstore.path
        if os.path.isfile(store):
            shutil.copy2(store, f"{store}.{dt.datetime.now():%Y%m%d-%H%M%S}.bak")

    def pick_oneshot(self):
        if not self.v_sticky.get():
            self.v_ptype.set("Navigate")

    def pick_del(self, ptype):
        self.pickstore.remove(self.view.key, ptype)
        self.pick_done()

    def pick_clear(self):
        if self.pickstore.get(self.view.key) and messagebox.askyesno("Clear station", f"Delete all picks of {self.view.key}?"):
            self.pickstore.clear(self.view.key)
            self.pick_done()
            self.view.draw_picks()

    # ---- SAC's own window ----
    def import_picks(self, folder):
        """Picks in SAC headers (A + KA = P, T0 + KT0 = S, F) -> manual picks.  -> number of stations that changed"""
        changed = 0
        blank = dict(onset="I", pol="", w=0)
        for key in self.groups:
            try:
                info, _ = read_sac(os.path.join(folder, self.group_files(key)["Z"]), want_data=False)
            except (OSError, ValueError, KeyError):
                continue
            before = json.dumps(self.pickstore.get(key))
            for ph, hdr, name in (("P", "a", "ka"), ("S", "t0", "kt0"), ("F", "f", None)):
                if hdr in info["picks"]:
                    t = info["picks"][hdr]
                    old = self.pickstore.get(key).get(ph)
                    if old and abs(old["t"] - t) < 0.002:          # headers are single precision: keep the stored time
                        t = old["t"]
                    q = parse_kpkid(info[name], blank) if name else old or blank
                    self.pickstore.set(key, info["sta"], info["ref"], ph, t, q["onset"], q["pol"], q["w"])
            changed += before != json.dumps(self.pickstore.get(key))
        return changed

    def _import_from(self, folder):
        self._backup()
        n = self.import_picks(folder)
        self.pick_done()
        self.select(self.view.key)
        self.status(f"{n} stations changed. The picks from before are kept in a .bak file.", OK)

    def import_originals(self):
        if messagebox.askyesno("Read picks from SAC files", "Replace the picks of this program by the ones in the headers of the SAC files "
                                                            "in the data folder?\nStations without header picks stay as they are."):
            self._import_from(self.folder)

    def sac_ppk(self):
        """Pick in SAC's own window, on copies that carry the current picks; afterwards the picks are read back."""
        if not sac.available():
            messagebox.showinfo("SAC", "SAC was not found. Run install.sh again.")
            return
        folder, work = self.folder, os.path.join(self.folder, SAC_DIR)
        names = [f for f, _, _ in self.files]
        macro = sac.ppk_macro(names, "sac_picks.hpf", self.band())

        def go():
            os.makedirs(work, exist_ok=True)
            for f in names:
                shutil.copy2(os.path.join(folder, f), os.path.join(work, f))
                write_header_picks(os.path.join(work, f), self.pickstore.get(sac.group_key(f)))
            r = sac.run(macro, work)
            bad = [ln.strip() for ln in r.stdout.splitlines() if "ERROR" in ln]
            if bad or r.returncode:
                raise RuntimeError("SAC reported a problem, so no picks were read.\n" + "\n".join(bad[:5] or [r.stderr[-400:]]))
        self.work("Picking in SAC (Q in its window ends it)", go, lambda _: self._import_from(work))

    # ---------------------------------------------------------------- 2 automatic picking
    def _auto_tab(self, tab):
        ctk.CTkLabel(tab, anchor="w", justify="left", text="Every method searches all stations for P and S. The picks that fit one "
                     "earthquake are kept (association) and compared with your manual picks, which are never changed. "
                     "Click a method to see its picks.").pack(fill="x", padx=4)
        r = ctk.CTkFrame(tab, fg_color="transparent")
        r.pack(fill="x", pady=8)
        self.v_method = {}
        for title, names in (("Conventional", [m for m in autopick.METHODS if m not in autopick.AI]), ("AI", autopick.AI)):
            ctk.CTkLabel(r, text=title, font=ctk.CTkFont(weight="bold")).pack(side="left", padx=(8, 2))
            for m in names:
                need = autopick.missing(m)
                self.v_method[m] = tk.BooleanVar(value=not need)
                ctk.CTkCheckBox(r, text=f"{m} (needs {', '.join(need)})" if need else m, variable=self.v_method[m], width=20,
                                checkbox_width=18, checkbox_height=18, state="disabled" if need else "normal").pack(side="left", padx=6)
        self._button(r, "Pick automatically", self.auto_run, 150, main=True, side="right")
        self.auto_head = tk.Label(tab, font=self.mono, bd=0, padx=0, anchor="w", justify="left", bg="#dbdbdb")
        self.auto_head.pack(fill="x")
        f = ctk.CTkFrame(tab, fg_color="transparent")
        f.pack(fill="x")
        self.auto_list = self._listbox(f, 120)
        self.auto_list.configure(height=len(autopick.METHODS))
        self.auto_list.bind("<<ListboxSelect>>", lambda e: self._auto_click())
        r = ctk.CTkFrame(tab, fg_color="transparent")
        r.pack(fill="x", pady=6)
        self._button(r, "◀", lambda: self.pick_nav(-1), 34)
        self.auto_menu = ctk.CTkOptionMenu(r, values=[""], width=120, command=self.select)
        self.auto_menu.pack(side="left", padx=3)
        self._button(r, "▶", lambda: self.pick_nav(1), 34)
        ctk.CTkLabel(r, text="Filter").pack(side="left", padx=(12, 4))
        ctk.CTkOptionMenu(r, variable=self.v_filter, width=140, height=26, values=["No filter", *FILTERS, "Custom"],
                          command=self._filter_chosen).pack(side="left")
        ctk.CTkLabel(r, textvariable=self.v_hover, font=self.mono).pack(side="left", padx=10)
        self._view_buttons(r, lambda: self.auto_view)
        self.auto_view = AutoView(self, tab)
        self.auto_view.cache = self.view.cache
        ctk.CTkLabel(tab, anchor="w", justify="left", text_color="gray",
                     text="Difference = automatic minus manual, at stations with both. Weight 0 / 1 / 2 / 3 comes from the AI probability "
                          "(0.8 / 0.6 / 0.45 / less) or the signal-to-noise ratio (20 / 10 / 5 / less). 0 and 1 are I, 2 and 3 are E."
                     ).pack(side="bottom", fill="x", padx=4, pady=(6, 0))
        self.auto_view.cv.pack(fill="both", expand=True)

    def auto_run(self):
        todo = [m for m, v in self.v_method.items() if v.get()]
        folder, model = self.folder, self.model

        def go():
            coords = gridloc.station_coords(model)
            tt = gridloc.TravelTime(gridloc.read_layers(model), hypo71.control_card(model)["pos"])
            groups = autopick.load_groups(folder)
            for m in todo:
                res = autopick.run(m, groups, coords, tt, lambda i, n, m=m: self.outq.put(("text", f"{m}: station {i + 1} of {n}")))
                autopick.save_result(folder, m, res)
        self.work("Automatic picking", go, lambda _: self._auto_done())

    def _auto_done(self):
        self.auto, self.curves = autopick.load_store(self.folder), {}
        self._show_auto()
        self._show_solutions()
        self.view.draw_picks()

    def _show_auto(self):
        self.overlay_menu.configure(values=["no automatic picks", *self.auto, "all methods"])
        lb = self.auto_list
        lb.delete(0, "end")
        by_hand = autopick.compare(self.pickstore.data, {})
        title = "".join(f"     {'%s: %d picked by hand' % (ph, c['n_manual']):<46}" for ph, c in by_hand.items())
        self.auto_head.configure(text=f"{'':<27}{title}\n{'Method':<15}{'found':>6}{'kept':>6}" + 2 * (
            f"     {'auto':>4}{'both':>6}{'median s':>10}{'mean s':>8}{'std s':>7}{'in 0.5 s':>11}"))
        for m, r in self.auto.items():
            row = f"{m:<15}{r['raw']:>6}{r['used']:>6}"
            for c in autopick.compare(self.pickstore.data, r["picks"]).values():
                stat = f"{c['median']:>+10.2f}{c['mean']:>+8.2f}{c['std']:>7.2f}{c['within']:>11.0%}" if c["both"] else " " * 36
                row += f"     {c['n_auto']:>4}{c['both']:>6}{stat}"
            lb.insert("end", row)
        if not self.auto:
            lb.insert("end", "No automatic picks yet.")
        if self.auto_method not in self.auto:
            self.auto_method = next(iter(self.auto), None)
        if self.auto_method:
            lb.selection_set(list(self.auto).index(self.auto_method))
        self.auto_view.draw()

    def _auto_click(self):
        sel = self.auto_list.curselection()
        if sel and self.auto:
            self.auto_method = list(self.auto)[sel[0]]
            self.auto_view.draw()

    def auto_curves(self, key):
        """{curve: percent} of the chosen AI method at this station, empty when there is none; None for a conventional method"""
        m = self.auto_method
        if m not in autopick.AI:
            return None
        if m not in self.curves:
            self.curves[m] = autopick.load_curves(self.folder, m)
        return self.curves[m].get(key, {})

    # ---------------------------------------------------------------- 3 location and report
    def _location_tab(self, tab):
        r = ctk.CTkFrame(tab, fg_color="transparent")
        r.pack(fill="x")
        self.v_set = tk.StringVar(value=solutions.MANUAL)
        ctk.CTkLabel(r, text="Picks").pack(side="left", padx=(4, 2))
        self.set_menu = ctk.CTkOptionMenu(r, variable=self.v_set, values=[solutions.MANUAL], width=150, height=28)
        self.set_menu.pack(side="left", padx=4)
        self._button(r, "Locate with HYPO71", lambda: self.locate(solutions.LOCATORS[0]), 150, main=True)
        self._button(r, "Locate with grid search", lambda: self.locate(solutions.LOCATORS[1]), 170, main=True)
        self._button(r, "Make report", self.make_report, 110, main=True, side="right")
        r = ctk.CTkFrame(tab, fg_color="transparent")
        r.pack(fill="x", pady=6)
        ctk.CTkLabel(r, text="Published solution").pack(side="left", padx=(4, 2))
        self.e_ref = ctk.CTkEntry(r, width=620, height=28, placeholder_text="Address of the earthquake page of the USGS or the CWA (Taiwan)")
        self.e_ref.pack(side="left", padx=4)
        self._button(r, "Get it", self.get_reference, 70)
        f = ctk.CTkFrame(tab, fg_color="transparent", height=300)
        f.pack(fill="x")
        f.pack_propagate(False)
        self.sol_list = self._listbox(f, 120)
        self.sol_list.bind("<<ListboxSelect>>", lambda e: self._show_residuals())
        self.lbl_mag = ctk.CTkLabel(tab, anchor="w", justify="left", text="")
        self.lbl_mag.pack(fill="x", padx=4, pady=(8, 0))
        ctk.CTkLabel(tab, anchor="w", text_color="gray", text="Residuals of the selected solution, observed minus calculated. Brackets: not "
                     "used (too far, or weight 4). Orange: over 1 s. Red: over 2 s. Double-click a station to open it.").pack(fill="x", padx=4, pady=(8, 2))
        f = ctk.CTkFrame(tab, fg_color="transparent")
        f.pack(fill="both", expand=True)
        self.res_list = self._listbox(f, 120)
        self.res_list.bind("<Double-Button-1>", lambda e: self._open_station())

    def locate(self, locator):
        name, folder, model = self.v_set.get(), self.folder, self.model
        if not os.path.isfile(model):
            messagebox.showerror("Model file", f"Not found:\n{model}")
            return
        picked = {a["sta"] for a in autopick.arrivals(solutions.pick_sets(folder).get(name, {}))}
        unknown = sorted(picked - set(gridloc.station_coords(model)))

        def done(_):
            self._show_solutions((name, locator))
            if unknown:
                self.status(f"Not in {os.path.basename(model)}, so not used: {', '.join(unknown)}", WARN)
        self.work(f"{locator}, {name}", lambda: solutions.solve(folder, model, name, locator), done)

    def get_reference(self):
        folder, url = self.folder, self.e_ref.get().strip()
        self.work("Published solution", lambda: solutions.fetch_reference(folder, url), lambda _: self._show_solutions())

    def _show_solutions(self, select=None):
        self.set_menu.configure(values=[solutions.MANUAL, *self.auto])
        self.sols = solutions.load(self.folder, self.model)
        refs = solutions.references(self.folder)
        num = lambda v, p=1: " " * 6 if v is None else f"{v:>6.{p}f}"                                   # noqa: E731
        lb = self.sol_list
        lb.delete(0, "end")
        lb.insert("end", f"{'Picks':<15}{'Locator':<20}{'Origin UTC':<14}{'Lat N':>8}{'Lon E':>9}{'Depth':>7}{'MD':>6}{'ML':>6}{'N':>4}{'Gap':>5}"
                         f"{'RMS':>6}{'ERH':>6}{'ERZ':>6}{'km off':>9}")
        for c in refs:
            lb.insert("end", f"{c['name'][:33]:<35}{c['utc'][11:22]:<14}{c['lat']:>8.3f}{c['lon']:>9.3f}{c['depth']:>7.1f}{c['magtype'] + ' ' + str(c['mag']):>12}")
        self.first_sol = lb.size()
        for (name, loc), s in self.sols.items():
            lb.insert("end", f"{name:<15}{loc:<20}{s['utc'][11:]:<14}{s['lat']:>8.3f}{s['lon']:>9.3f}{s['depth']:>7.1f}"
                             f"{num(s['magnitude']['md'], 2)}{num(s['magnitude']['ml'], 2)}{s['n']:>4}{s['gap']:>5.0f}{s['rms']:>6.2f}"
                             f"{num(s['erh'])}{num(s['erz'])}"
                             + (f"{gridloc.distance(s['lat'], s['lon'], refs[0]['lat'], refs[0]['lon']):>9.1f}" if refs else ""))
        if self.sols:
            lb.selection_set(self.first_sol + (list(self.sols).index(select) if select in self.sols else 0))
        self._show_residuals()

    def _show_residuals(self):
        sel = self.sol_list.curselection()
        lb = self.res_list
        lb.delete(0, "end")
        self.res_rows = []
        self.lbl_mag.configure(text="")
        if not sel or sel[0] < self.first_sol:
            return
        (name, _), sol = list(self.sols.items())[sel[0] - self.first_sol]
        self.res_rows, m = sol["rows"], sol["magnitude"]
        self.lbl_mag.configure(text=(
            f"MD {m['md']:.2f} ± {m['md_sd'] or 0:.2f} from F - P at {m['md_n']} stations.  Converted to ML:  "
            + ",  ".join(f"{n} {a * m['md'] + b:.2f}" for n, a, b in magnitude.md_to_ml(sol["depth"])) if m["md"] is not None else
            "MD: none, because these picks have no end of coda (F).  The automatic methods pick only P and S.")
            + (f"\nML {m['ml']:.2f} ± {m['ml_sd'] or 0:.2f} from the Wood-Anderson amplitudes of {m['ml_n']} sensors, Shin (1993).  "
               f"With Guan et al. (2020): {m['guan']:.2f}" if m["ml"] is not None else "\nML: none, no horizontal records"))
        picks = {g["sta"][:4].strip(): g["picks"] for g in solutions.pick_sets(self.folder)[name].values() if "P" in g["picks"]}
        lb.insert("end", f"{'Station':<9}{'Dist km':>8}{'Azim':>6}   {'P pick':<8}{'P res s':>9}   {'S pick':<8}{'S res s':>9}{'MD':>8}{'ML':>7}")
        for r in self.res_rows:
            text, worst = f"{r['sta']:<9}{r['dist']:>8.1f}{r['az']:>6.0f}", 0
            for ph in "PS":
                v, used = r.get(ph, (None, False))
                q = picks.get(r["sta"], {}).get(ph)
                text += f"   {kpkid(ph, q) if q else '':<8}{'' if v is None else f'{v:.2f} ' if used else f'({v:.2f})':>9}"
                worst = max(worst, abs(v) if used else 0)
            st = m["stations"].get(r["sta"], {})
            lb.insert("end", text + f"{'%.2f' % st['MD'] if 'MD' in st else '':>8}{'%.2f' % st['ML'] if 'ML' in st else '':>7}")
            if worst > 1:
                lb.itemconfig("end", fg=BAD if worst > 2 else WARN)

    def _open_station(self):
        sel = self.res_list.curselection()
        if sel and sel[0] >= 1:
            sta = self.res_rows[sel[0] - 1]["sta"]
            keys = [k for k in self.groups if k.split(".")[0][:4] == sta]
            if keys:
                self.tabs.set("1  Picking")
                self.select(next((k for k in keys if self.pickstore.get(k)), keys[0]))

    def make_report(self):
        folder, model = self.folder, self.model
        self.work("Report", lambda: report.make(folder, model), lambda r: messagebox.showinfo(
            "Report", f"Saved in {r[0]}\n\n" + (os.path.basename(r[1]) if r[1] else
                                               "No Word file: pandoc is not installed. The text is in report.md.")))

