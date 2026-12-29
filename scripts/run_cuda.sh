#!/bin/bash
#SBATCH -A f202500010hpcvlabuminhog
#SBATCH -p dev-a100-40
#SBATCH -t 00:05:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --job-name=run_cuda
#SBATCH --output=run_cuda_%j.out
#SBATCH --error=run_cuda_%j.err

set -euo pipefail

echo "=== RUN_CUDA SANITY CHECK (A100-SXM4-40GB, N=5000) ==="
echo "Host: $(hostname)"
echo "Date: $(date -u '+%Y-%m-%d %H:%M:%S UTC')"
echo "PWD:  $(pwd)"

ml purge
ml CUDA/12.8.0
nvidia-smi --query-gpu=name,driver_version --format=csv,noheader
nvcc --version

make clean
make md_cuda

rm -f cp_output.txt cp_average.txt cp_traj.xyz
/usr/bin/time -p ./md_cuda < inputdata.txt

echo ""
echo "=== VALIDATION ==="
python3 scripts/check_valid.py cp_output.txt
