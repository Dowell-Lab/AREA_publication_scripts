#!/bin/bash
#SBATCH --job-name=make_venv_baffin
#SBATCH --mail-type=END,FAIL                            # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=allenma@colorado.edu                # Where to send mail
#SBATCH --nodes=1                                       # Numbers of nodes
#SBATCH --ntasks=1                                      # Number of CPU (tasks)
#SBATCH --time=01:00:00                                 # Time limit hrs:min:sec
#SBATCH --partition=short-cascadelake                   # Partition/queue requested on server
#SBATCH --mem=8gb                                       # Memory limit
#SBATCH --output=/scratch/beegfs/Users/allenma/e_and_o/%x_%j.out
#SBATCH --error=/scratch/beegfs/Users/allenma/e_and_o/%x_%j.err

# Build the Python venv for the leading-edge scripts on baffin. The old area_le_venv was made on fiji
# with /opt/python/3.6.3, which baffin does not have. Uses baffin's system python3; compute nodes have internet.
# Submit once:  sbatch make_venv_baffin.sbatch   (the check at the end must print "VENV OK")

venv=/Shares/down/public/INLCUDE_2024/AREA_paper_2025/area_le_venv_baffin

set -euo pipefail
[ -e "$venv" ] && { echo "$venv already exists; remove it first to rebuild"; exit 1; }
echo "system python: $(which python3) $(python3 --version)"
python3 -m venv "$venv"
set +u; source "$venv/bin/activate"; set -u
export PYTHONNOUSERSITE=1  # keep ~/.local packages out
pip install --no-cache-dir --upgrade pip
pip install --no-cache-dir numpy pandas scipy tqdm  # scipy/tqdm for summarycounts.py and probsfromdata.py
pip freeze > "$venv/requirements_frozen.txt"

# check
python3 - <<'EOF'
import sys, numpy, pandas, scipy, tqdm
print("python", sys.version.split()[0], "| numpy", numpy.__version__, "| pandas", pandas.__version__,
      "| scipy", scipy.__version__, "| tqdm", tqdm.__version__)
print("VENV OK")
EOF
