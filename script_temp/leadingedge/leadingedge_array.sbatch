#!/bin/bash
#SBATCH --job-name=LE_array
#SBATCH --mail-type=FAIL                                # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=allenma@colorado.edu                # Where to send mail
#SBATCH --nodes=1                                       # Numbers of nodes
#SBATCH --ntasks=1                                      # Number of CPU (tasks)
#SBATCH --time=06:00:00                                 # Time limit hrs:min:sec
#SBATCH --partition=short-cascadelake                   # Partition/queue requested on server
#SBATCH --mem=20gb                                      # Memory limit
#SBATCH --array=0-47%12                                 # one task per row of leadingedge_tasks.tsv
#SBATCH --output=/scratch/beegfs/Users/allenma/e_and_o/%x_%A_%a.out
#SBATCH --error=/scratch/beegfs/Users/allenma/e_and_o/%x_%A_%a.err

# Leading edge for one phenotype per array task (row SLURM_ARRAY_TASK_ID+1 of leadingedge_tasks.tsv).
# Submit with submit_leadingedge.sh, which also queues the combine/check job.

export_folder=${EXPORT_FOLDER:-/Shares/down/public/INLCUDE_2024/AREA_paper_2025/output_data/leadingedge_fixed/}
padj=0.01

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
line=$(awk -F'\t' -v r=$((SLURM_ARRAY_TASK_ID + 2)) 'NR==r' leadingedge_tasks.tsv)
[ -n "$line" ] || { echo "no task row for index $SLURM_ARRAY_TASK_ID"; exit 1; }
IFS=$'\t' read -r mode onecomorbid area_file binary_file n_genes <<< "$line"
echo "task $SLURM_ARRAY_TASK_ID: $mode $onecomorbid ($n_genes genes)"

set +u  # the venv's activate script reads unset variables
source /Shares/down/public/INLCUDE_2024/AREA_paper_2025/area_le_venv/bin/activate
set -u
which python3
python3 -c "import numpy, pandas; print('numpy', numpy.__version__, 'pandas', pandas.__version__)"

python3 leadingedge_onephenotype.py "$mode" "$onecomorbid" "$area_file" "$binary_file" "$export_folder" "$padj"
python3 check_leadingedge_onephenotype.py "$mode" "$onecomorbid" "$area_file" "$export_folder" "$padj"
