#!/bin/bash
#SBATCH -N 1
#SBATCH -C cpu
#SBATCH -A desi
#SBATCH -q regular
#SBATCH --time=12:00:00
#SBATCH --licenses=scratch
#SBATCH --no-requeue
#SBATCH -J loa-vac-input
set -euo pipefail
unset PYTHONPATH PYTHONHOME PYTHONUSERBASE LD_PRELOAD PYTHONOPTIMIZE
export PYTHONNOUSERSITE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
base="$SCRATCH/graphweb_desi/catalogs/loa_lowz_$SLURM_JOB_ID"
mkdir -p "$base/src/GraphWeb" "$base/src/Illustris"
git -C "$HOME/GraphWeb_DESI" archive "$1" workflows/p12a_vac | tar -x -C "$base/src/GraphWeb"
git -C "$HOME/TNG/Illustris" archive "$2" | tar -x -C "$base/src/Illustris"
export ILLUSTRIS_ROOT="$base/src/Illustris"
srun -n1 -c128 --threads-per-core=1 /pscratch/sd/d/dkololgi/conda/envs/cosmic_env/bin/python -u "$base/src/GraphWeb/workflows/p12a_vac/lowz_full_inputs.py" "$base/inputs"
