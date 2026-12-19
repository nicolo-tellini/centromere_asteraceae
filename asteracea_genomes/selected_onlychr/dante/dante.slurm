#!/bin/bash
#SBATCH --job-name=dante
#SBATCH --account=nn12026k
#SBATCH --time=02-00:00:00
#SBATCH --cpus-per-task=6
#SBATCH --mem-per-cpu=20G
#SBATCH --array=1-7
#SBATCH --output=dante/slurm-%A_%a.out
#SBATCH --error=dante/slurm-%A_%a.err

# Attiva l'ambiente conda con DANTE
source ~/.bashrc
conda activate dante

# Assembly corrispondente a questo task dell'array (riga N del file)
s=$(sed -n "${SLURM_ARRAY_TASK_ID}p" list_assemblies_shortid)
n=$(echo "$s" | cut -d"." -f1,2)

mkdir -p "dante/$n"
echo "=== $n $(date) ==="

# stdout di DANTE nel .log, stderr nel .err
dante -q "$s" \
  -o "dante/$n/$n.dante.gff3" \
  -D Viridiplantae_v4.0 \
  -dir "dante/$n" \
  -c "$SLURM_CPUS_PER_TASK" \
  > "dante/$n/$n.log" \
  2> "dante/$n/$n.err"

echo "=== done $n $(date) ==="
