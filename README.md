<p align="center"><img src="docs/banner.svg" width="820" alt="eqpick: pick, locate, measure and report an earthquake"></p>

<p align="center">
  <img alt="Linux and WSL2" src="https://img.shields.io/badge/Linux-x86__64%20%7C%20WSL2-0f172a?logo=linux&logoColor=white">
  <img alt="Python 3.12" src="https://img.shields.io/badge/Python-3.12-3776ab?logo=python&logoColor=white">
  <img alt="SAC 103" src="https://img.shields.io/badge/SAC-103.0-16a34a">
  <img alt="HYPO71PC" src="https://img.shields.io/badge/HYPO71PC-included-16a34a">
  <img alt="PhaseNet and EQTransformer" src="https://img.shields.io/badge/AI-PhaseNet%20%7C%20EQTransformer-7c3aed">
  <img alt="MIT license" src="https://img.shields.io/badge/license-MIT-38bdf8">
</p>

<p align="center"><b>From SAC files to a located earthquake and a Word report, in one window.</b><br>
Pick P and S by hand or automatically, locate with HYPO71, measure the magnitude, and compare everything.</p>

![Picking window](docs/picking.png)

## 🚀 Install

One command brings everything: SAC, HYPO71, the AI pickers and Python itself. No root password needed.

```bash
git clone https://github.com/r1anpratama/eqpick.git
cd eqpick
./install.sh
```

Then start it. A synthetic earthquake is already there to try:

```bash
eqpick
```

> [!NOTE]
> You need 64-bit Linux on an Intel or AMD processor, `git`, `curl`, and about 4 GB of disk space.
> Everything goes into the `eqpick` folder. Outside it, the installer only adds the `eqpick` command and a menu entry in `~/.local`. If you have no conda, it also puts one inside the folder.

<details>
<summary><b>🪟 On Windows</b></summary>

eqpick runs in Ubuntu on WSL2, and its window opens on the Windows desktop. In PowerShell:

```powershell
wsl --install -d Ubuntu
```

Restart, open **Ubuntu**, and use the three commands above. Your drive `C:` is at `/mnt/c` there.

</details>

<details>
<summary><b>🔄 Update, repair or remove</b></summary>

```bash
git pull && ./install.sh                                                   # update or repair
rm ~/.local/bin/eqpick ~/.local/share/applications/eqpick.desktop          # remove: these two, then the eqpick folder
```

</details>

## ✨ What is inside

| | |
|---|---|
| 🖱️ **Manual picking** | P, S and end of coda, with onset (I/E), first motion and weight 0–4, as in SAC |
| 💾 **Save picks** | Saved after every change. Keep copies of different versions, and open them again |
| 🎚️ **Filters** | Low-pass, band-pass and high-pass with the corners of SeisComP's picker, or your own |
| 📈 **Real SAC** | One button opens the station in SAC's own `ppk` window and reads your picks back |
| 🤖 **Six automatic pickers** | STA/LTA, STA/LTA + AIC, kurtosis, AR-AIC, **PhaseNet**, **EQTransformer**. See the picks on the waveforms, and the probability curves of the AI |
| 🔗 **Association** | Keeps only the picks that fit one earthquake |
| 📍 **Two locators** | **HYPO71PC**, and a grid search with the EDT likelihood that NonLinLoc uses |
| 📏 **Magnitudes** | MD from the coda length, ML from Wood-Anderson amplitudes |
| 🌏 **Published solutions** | Paste the address of a USGS or CWA (Taiwan) earthquake page to compare with it |
| 📄 **Report** | A one-page Word file with the station map, the record section and the result table |

```mermaid
flowchart LR
  A[SAC files] --> B[Manual picks]
  A --> C[Automatic picks] --> D[Association]
  B --> E[HYPO71]
  D --> E
  B --> F[Grid search]
  D --> F
  E --> G[Magnitudes MD, ML]
  F --> G --> H[Comparison and Word report]
```

## 👀 Quick tour

**1 · Pick.** Put the mouse on the onset and press the keys in the same order as in SAC: onset, motion and weight first, then the phase. `i` `u` `0` `p` makes the pick `IPU0`, then `e` `d` `2` `s` makes `ESD2`.

| Key | Action | Key | Action |
|---|---|---|---|
| `P` `S` `F` | pick at the mouse | `←` `→` | previous or next station |
| `I` `E` | onset: impulsive or emergent | `↑` `↓` | amplitude |
| `U` `D` `+` `-` `Space` | first motion, for P and S | wheel, `Page Up` `Page Down` | zoom |
| `0` … `4` | weight: 0 = full, 4 = not used | `R` | show all |
| `Delete` | remove the nearest pick | drag a line | move the pick |
| `Ctrl+S` | save, and show where | `Ctrl+Shift+S` `Ctrl+O` | save a copy, open a copy |

**2 · Compare with the machines.** All six methods run over all stations. Click a method to see its picks (solid lines) next to yours (dashed), and for the AI methods the probability of P, S and, with EQTransformer, the earthquake. Your manual picks are never changed.

![Automatic picking](docs/automatic.png)

**3 · Locate and report.** Every pick set, with either locator, in one table. Double-click a station with a large residual to look at it again.

![Location and report](docs/location.png)

**Make report** writes a one-page Word file: these two figures, and the result table below them:

![Figures of the report](docs/report.png)

<sub>All pictures show the synthetic example, so the true answer is known: 23.52°N 121.28°E, 14 km, ML 3.6.</sub>

## 📂 Your own data

Put the files of one earthquake into one folder and open it with **Browse**, or with `eqpick /path/to/folder`.

| File | What it must be |
|---|---|
| `NET.STA.LOC.CHAN.SAC` | One SAC file per component, for example `XX.E01.00.HHZ.SAC`. Ground velocity in **m/s** (instrument response removed) for a correct ML |
| `model.inp` | Stations, velocity model and control card, in HYPO71 format. Station names have at most 4 letters |
| `report_template.md` | Optional: your own report text, starting from [the general one](eqpick/report_template.md) |

The easiest start for `model.inp` is `example/model.inp`, which the installer creates: replace the stations and the layers, and keep the columns.

```text
  E01 2342.00N12127.00E   0  0.00 ...     station: name, latitude and longitude in degrees and minutes, height
  5.500  4.000                            layer: P velocity in km/s, depth of its top in km
```

Your work is saved in the same folder: `manual_picks.json`, `picks.hpf` (the same picks for HYPO71), `auto_picks.json`, `probability_*.npz` (the AI curves), `solutions.json` and `report/`.

## ⚠️ Good to know

- **ML and the MD-to-ML relations are for Taiwan** (Shin, 1993; Guan et al., 2020). Elsewhere, use another attenuation function in [`magnitude.py`](eqpick/magnitude.py).
- To leave a bad sensor out of ML, list it in `ml_exclude.json` in the data folder, for example `["ABC.00"]`.
- The coastline on the report map also covers Taiwan only.
- The grid search is our own code, not the NonLinLoc program.
- SAC is version 103.0 of the community edition, the successor of SAC2000.
- PhaseNet and EQTransformer use weights trained on other regions. Check their picks, as you would with any automatic picker.

## 🧪 Tests

```bash
export PATH="$PWD/env/bin:$PATH"
python -m eqpick.example      # synthetic earthquake: within 4 km, depth within 6 km, ML within 0.2
python -m eqpick.picks && python -m eqpick.gridloc && python -m eqpick.autopick && python -m eqpick.magnitude
```

## 🤝 Contributing

Problems, ideas and code are welcome. [CONTRIBUTING.md](CONTRIBUTING.md) shows how to report a problem, where things are in the code, and how to send a change.

## 📚 Credits

Please cite the methods that you use.

| Part | Source | License |
|---|---|---|
| SAC | [EarthScope SAC community edition](https://github.com/EarthScope/sac-community) · Goldstein et al. (2003) | Apache-2.0 |
| HYPO71PC | Lee & Lahr (1975), in the version of [Earthworm](http://www.earthwormcentral.org/) with changes by A. Nercessian and M. Sylvander ([source](third_party/hypo71pc)) | [MIT](third_party/hypo71pc/LICENSE) |
| PhaseNet · EQTransformer | Zhu & Beroza (2019) · Mousavi et al. (2020), through [SeisBench](https://github.com/seisbench/seisbench), Woollam et al. (2022) | GPL-3.0 (SeisBench) |
| AR-AIC and SAC file tools | [ObsPy](https://github.com/obspy/obspy), Beyreuther et al. (2010) | LGPL-3.0 |
| Association | after REAL, Zhang et al. (2019) | |
| Grid search | EDT likelihood after NonLinLoc, Lomax et al. (2000) | |
| Coastline | [Natural Earth](https://www.naturalearthdata.com) | public domain |

The code of eqpick itself has the [MIT license](LICENSE). The installer downloads the other programs from their own publishers, under their own licenses; only the HYPO71PC source is copied here.
