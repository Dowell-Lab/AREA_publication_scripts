#!/bin/bash
# Submit the leading-edge rerun: the 48-task array, then the combine/check job that waits for it.
# Run on the baffin login node from this folder:  bash submit_leadingedge.sh
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p /scratch/beegfs/Users/allenma/e_and_o
venv=/Shares/down/public/INLCUDE_2024/AREA_paper_2025/area_le_venv_baffin
[ -f "$venv/requirements_frozen.txt" ] || { echo "No finished venv at $venv; run 'sbatch make_venv_baffin.sbatch' first"; exit 1; }
ntasks=$(( $(wc -l < leadingedge_tasks.tsv) - 1 ))
[ "$ntasks" -eq 48 ] || { echo "leadingedge_tasks.tsv has $ntasks tasks; update --array in leadingedge_array.sbatch"; exit 1; }
array_id=$(sbatch --parsable leadingedge_array.sbatch)
# afterany: the combine/check job runs even if some tasks fail, so it can list which ones did not finish
combine_id=$(sbatch --parsable --dependency=afterany:$array_id --export=ALL,ARRAY_JOB_ID=$array_id leadingedge_combine.sbatch)
echo "array job $array_id (48 tasks), combine/check job $combine_id"
echo "logs: /scratch/beegfs/Users/allenma/e_and_o/LE_array_${array_id}_*.out and LE_combine_${combine_id}.out"
