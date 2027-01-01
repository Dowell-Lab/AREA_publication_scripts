#!/bin/bash
#SBATCH --job-name=LE_combine
#SBATCH --mail-type=END,FAIL                            # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=allenma@colorado.edu                # Where to send mail
#SBATCH --nodes=1                                       # Numbers of nodes
#SBATCH --ntasks=1                                      # Number of CPU (tasks)
#SBATCH --time=01:00:00                                 # Time limit hrs:min:sec
#SBATCH --partition=short-cascadelake                   # Partition/queue requested on server
#SBATCH --mem=8gb                                       # Memory limit
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --output=/scratch/beegfs/Users/allenma/e_and_o/%x_%j.out
#SBATCH --error=/scratch/beegfs/Users/allenma/e_and_o/%x_%j.err

# Runs after every leadingedge_array.sbatch task has ended (queued by submit_leadingedge.sh):
# joins the per-phenotype summaries into summarydf.csv and checks that all 48 tasks finished.

export_folder=${EXPORT_FOLDER:-/Shares/down/public/INLCUDE_2024/AREA_paper_2025/output_data/leadingedge_fixed/}

set -uo pipefail
cd "$SLURM_SUBMIT_DIR"
set +u  # the venv's activate script reads unset variables
source /Shares/down/public/INLCUDE_2024/AREA_paper_2025/area_le_venv/bin/activate
set -u
echo "--- per-task check results:"
grep -h -E "^(OK|FAIL) " /scratch/beegfs/Users/allenma/e_and_o/LE_array_${ARRAY_JOB_ID}_*.out | sort
echo "OK tasks: $(grep -h -c -E '^OK ' /scratch/beegfs/Users/allenma/e_and_o/LE_array_${ARRAY_JOB_ID}_*.out | paste -sd+ - | bc) of 48"
echo "--- combine:"
python3 combine_leadingedge_summaries.py leadingedge_tasks.tsv "$export_folder"
