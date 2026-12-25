# Contributing to eqpick

eqpick is a tool that takes one earthquake from SAC files to a location, a magnitude and a Word report. It is open source, and you are welcome to help build it: report a problem, suggest an idea, improve the text, or change the code.

## 🐛 Report a problem or suggest an idea

Open an [issue](https://github.com/r1anpratama/eqpick/issues). For a problem, please write:

- what you did, what you expected, and what happened instead
- the full error message, if there is one
- your system: which Linux, or Ubuntu on WSL2
- whether it also happens with the synthetic earthquake in `example/`, which everybody has after the installation

Issues are public, so only attach data that you are allowed to share.

## 🔧 Set up

You need 64-bit Linux on an Intel or AMD processor, or Ubuntu on WSL2, as in the [README](README.md#-install). Fork the repository on GitHub, then:

```bash
git clone https://github.com/YOUR-NAME/eqpick.git
cd eqpick
./install.sh
git switch -c my-change
```

`eqpick` runs the code in this folder, so a change in a `.py` file is there the next time you start it. Run `./install.sh` again after a change in `environment.yml` or in `third_party/hypo71pc`.

If you already have eqpick in another folder, the `eqpick` command now starts the new one. Run `./install.sh` in the other folder to switch back.

## 🗺️ Where things are

| File in `eqpick/` | What it does |
|---|---|
| `app.py` | The window: picking, automatic picking, location and report |
| `picks.py` | Reads SAC files, stores the picks, writes them for SAC and HYPO71 |
| `sac.py` | SAC file names, and picking in SAC's own `ppk` window |
| `autopick.py` | The six automatic methods, and the comparison with the manual picks |
| `gridloc.py` | Association of picks, and the grid search |
| `hypo71.py` | Runs HYPO71PC and reads its results |
| `magnitude.py` | MD and ML |
| `solutions.py` | Every pick set with every locator, and the published solutions from USGS and CWA |
| `report.py` | Figures, tables and text of the report; the text comes from `report_template.md` |
| `example.py` | The synthetic earthquake, which is also the test of the installation |

The code of the window is only in `app.py`. The other modules work without it, so please keep it that way.

## 💡 Known limits

These are written in the README or in the code. They are a good place to start if you look for something to do.

| Limit now | Where |
|---|---|
| ML and the MD-to-ML relations are for Taiwan | `magnitude.py` |
| The ML of Guan et al. (2020) has no curve for earthquakes deeper than 35 km | `log_a0` in `magnitude.py` |
| The report map has a coastline for Taiwan only | `figures` in `report.py`, `taiwan_coast.json` |
| One earthquake per data folder | `associate` in `gridloc.py` |
| Station networks across the 180° meridian are not supported | `_region` in `gridloc.py` |
| PhaseNet and EQTransformer use weights trained on other regions | `AI_WEIGHTS` in `autopick.py` |

For a larger change, open an issue first, so that the idea can be discussed before you write the code.

## 🧪 Test your change

Run these in the `eqpick` folder:

```bash
export PATH="$PWD/env/bin:$PATH"
python -m eqpick.example
python -m eqpick.picks && python -m eqpick.gridloc && python -m eqpick.autopick && python -m eqpick.magnitude
```

The first one locates the synthetic earthquake and stops with an error if the result is too far from the true answer. The others are short self-checks at the end of each file. If you change a calculation, add a check there too.

The tests do not open the window. After a change in `app.py`, start `eqpick` and try it on the example.

## 📬 Send a pull request

- Keep one pull request to one change.
- Say what changes for the user, and how you tested it. A picture helps when the window or the report looks different.
- If you add or change a scientific method, give the source: authors, year and equation, as the code does now. Add it to the credits in the README if it is new.
- Do not add `env/`, `example/` or your own data. `.gitignore` already leaves out `env/`, `example/` and `data/`.

The code of eqpick has the [MIT license](LICENSE). If you add code or data from somebody else, name the source and its license in the pull request.
