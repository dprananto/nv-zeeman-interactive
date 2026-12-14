#!/bin/zsh
# Build "NV Zeeman Interactive.app" from src/ with PyInstaller.
# Usage:  ./build_app.sh            (creates a throwaway venv under /tmp)
# After editing the physics or GUI, copy the updated scripts into src/ and rerun.
set -e
HERE=${0:A:h}
VENV=${VENV:-/tmp/nvzeeman_build_venv}
WORK=${WORK:-/tmp/nvzeeman_build_work}

if [[ ! -x $VENV/bin/python ]]; then
  /opt/anaconda3/bin/python -m venv $VENV
  $VENV/bin/pip install -q numpy scipy matplotlib pyinstaller
fi

$VENV/bin/python -m PyInstaller \
  --noconfirm --windowed \
  --name "NV Zeeman Interactive" \
  --osx-bundle-identifier local.nvzeeman.interactive \
  --paths $HERE/src \
  --hidden-import nv_zeeman_simulation \
  --distpath $HERE/dist \
  --workpath $WORK \
  --specpath $WORK \
  $HERE/src/nv_zeeman_interactive.py

echo "Built: $HERE/dist/NV Zeeman Interactive.app"
