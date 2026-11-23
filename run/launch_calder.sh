
#!/bin/bash
# Run from anywhere:
# bash /path/to/PlasmaDissociation-python_updated/run/launch_calder.sh

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"

PYTHON="$HOME/.conda/envs/plasma/bin/python"

if [[ ! -x "$PYTHON" ]]; then
  echo "ERROR: plasma environment Python not found at $PYTHON" >&2
  exit 1
fi

if [[ "$(hostname)" != *calder* ]]; then
  echo "ERROR: launch this from Calder, not Aire." >&2
  exit 1
fi

if type module >/dev/null 2>&1; then
  module load calder/cpu
  module load miniforge3/26.1.1-3
fi

if command -v conda >/dev/null 2>&1; then
  source "$(conda info --base)/etc/profile.d/conda.sh"
  conda activate plasma
fi

# Q-Chem 6.0.2 configuration
export QC="/scratch-calder/users/$USER/software/qchem-6.0.2"
export QCHEM_HOME="$QC"
export QCAUX="$QC/qcaux"
export QCPROG="$QC/exe/qcprog.exe"

if [[ -e "$QC/exe/qcprog.exe_s" ]]; then
    export QCPROG_S="$QC/exe/qcprog.exe_s"
else
    export QCPROG_S="$QCPROG"
fi

export LM_LICENSE_FILE="27000@uol-lnx-lic01.leeds.ac.uk"
export PATH="$QC/bin:$QC/exe:$PATH"

echo "Q-Chem installation: $QC"
echo "Q-Chem executable: $(command -v qchem)"

"$PYTHON" -c 'import pyqchem; print("plasma environment: PyQChem import successful")'

echo "Using plasma environment: $PYTHON"

exec "$PYTHON" "$HERE/run_new_sr_calder.py"

