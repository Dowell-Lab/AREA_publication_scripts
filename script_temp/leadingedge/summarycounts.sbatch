#!/bin/bash
#SBATCH --job-name=gathercounts
#SBATCH --mail-type=ALL                                 # Mail events (NONE, BEGIN, END, FAIL, ALL)
#SBATCH --mail-user=allenma@colorado.edu                        # Where to send mail
#SBATCH --nodes=1                                       # Numbers of nodes
#SBATCH --ntasks=1                                      # Number of CPU (tasks)
#SBATCH --time=23:00:00                                 # Time limit hrs:min:sec
#SBATCH --partition=short                               # Partition/queue requested on server    
#SBATCH --mem=50gb                                       # Memory limit
#SBATCH --output=/scratch/Users/allenma/e_and_o/%x_%j.out
#SBATCH --error=/scratch/Users/allenma/e_and_o/%x_%j.err


#/Shares/down/public/INLCUDE_2024/AREA_paper_2025/output_data/leadingedge/allLE/MONDO_obesity_disorder/
#/Shares/down/public/INLCUDE_2024/AREA_paper_2025/output_data/leadingedge/completeT21onlyLE_completeT21df/MONDO_celiac_disease/
#iinnerdir=allLE
innerdir=completeT21onlyLE_completeT21df
#onecomorbid=MONDO_obstructive_sleep_apnea_syndrome
#onecomorbid=MONDO_scoliosis
#onecomorbid=MONDO_obesity_disorder
#onecormobid=MONDO_skeletal_system_disorder
#onecomorbid=/MONDO_attention_deficit-hyperactivity_disorder
onecomorbid=MONDO_celiac_disease

source /Shares/down/public/INLCUDE_2024/AREA_paper_2025/area_le_venv/bin/activate

python3 summarycounts.py $innerdir $onecomorbid


