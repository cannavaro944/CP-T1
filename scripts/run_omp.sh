#!/bin/bash
#SBATCH -A f202500010hpcvlabuminhoa
#SBATCH -p dev-arm
#SBATCH -t 00:05:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --job-name=run_omp
#SBATCH --output=run_omp_%j.out
#SBATCH --error=run_omp_%j.err

set -euo pipefail

echo "=== RUN_OMP SANITY CHECK (ARM A64FX, 48T) ==="
echo "Host: $(hostname)"
echo "Date: $(date -u '+%Y-%m-%d %H:%M:%S UTC')"
echo "PWD:  $(pwd)"

ml purge
ml GCC/15.2.0
g++ --version

make clean
make md_omp

export OMP_NUM_THREADS=48
export OMP_PROC_BIND=close
export OMP_PLACES=cores

rm -f cp_output.txt cp_average.txt cp_traj.xyz
/usr/bin/time -p ./md_omp < inputdata.txt

echo ""
echo "=== VALIDATION ==="
python3 scripts/check_valid.py cp_output.txt
