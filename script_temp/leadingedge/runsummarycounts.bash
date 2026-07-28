
# Read each line, split on comma into col1 and col2
while IFS=',' read -r col1 col2; do
    # Use the variables however you like; example:
    sbatch --export=innerdir=$col1,onecomorbid=$col2 summarycounts.sbatch 
    break
done < "$input"
