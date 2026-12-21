#!/usr/bin/env bash
# Installs eqpick and everything it needs inside this folder. No root needed. Run it again to update or repair.
set -euo pipefail
cd "$(dirname "$(readlink -f "$0")")"
step() { printf '\n\033[1;36m==> %s\033[0m\n' "$*"; }

if [ "$(uname -sm)" != "Linux x86_64" ]; then
  echo "eqpick needs 64-bit Linux on an Intel or AMD processor. On Windows, run this in Ubuntu (WSL2)."; exit 1
fi

step "1/5  Looking for conda"
conda=$(command -v conda || ls miniforge/bin/conda ~/{miniforge3,miniconda3,anaconda3}/bin/conda 2>/dev/null | head -n 1 || true)
if [ -z "$conda" ]; then
  echo "None found, so Miniforge goes into the folder miniforge/"
  curl -fL -o miniforge.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
  bash miniforge.sh -b -p "$PWD/miniforge"
  rm miniforge.sh
  conda=$PWD/miniforge/bin/conda
fi
echo "$conda"

step "2/5  Python, SAC, ObsPy, PyTorch, SeisBench (about 3.5 GB on disk, some minutes)"
if [ -d env/conda-meta ]; then "$conda" env update -p ./env -f environment.yml; else "$conda" env create -y -p ./env -f environment.yml; fi

step "3/5  HYPO71PC"
export PATH="$PWD/env/bin:$PATH"
# without -std=legacy: that flag moves the hypocentre by some 0.02 km, away from the result of the original program
(cd third_party/hypo71pc && gfortran -O -w -Wl,-rpath,"$OLDPWD/env/lib" -o "$OLDPWD/env/bin/Hypo71PC" $(ls ./*.f | grep -v H_param))   # H_param.f is included by the others

step "4/5  AI models: PhaseNet and EQTransformer"
export PYTHONNOUSERSITE=1 SEISBENCH_CACHE_ROOT="$PWD/env/seisbench"
python -c "from eqpick import autopick; [autopick.ai_model(m) for m in autopick.AI]"

step "5/5  Test on a synthetic earthquake"
python -m eqpick.example

mkdir -p ~/.local/bin ~/.local/share/applications
ln -sf "$PWD/bin/eqpick" ~/.local/bin/eqpick
cat > ~/.local/share/applications/eqpick.desktop <<DESKTOP
[Desktop Entry]
Type=Application
Name=eqpick
Comment=Pick, locate and report an earthquake
Exec="$PWD/bin/eqpick"
Icon=$PWD/eqpick/logo.png
Terminal=false
Categories=Science;Education;
DESKTOP
printf '\n\033[1;32meqpick is installed.\033[0m  Start it with:  eqpick\n'
case ":$PATH:" in *":$HOME/.local/bin:"*) ;; *) echo "If that command is not found, open a new terminal, or use: $PWD/bin/eqpick";; esac
