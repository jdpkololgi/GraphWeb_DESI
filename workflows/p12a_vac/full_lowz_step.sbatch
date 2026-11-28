#!/bin/bash
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 32
#SBATCH --licenses=scratch
#SBATCH --no-requeue
set -euo pipefail
unset PYTHONPATH PYTHONHOME PYTHONUSERBASE LD_PRELOAD PYTHONOPTIMIZE
export PYTHONNOUSERSITE=1 CUBLAS_WORKSPACE_CONFIG=:4096:8 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
root="$SCRATCH/graphweb_desi/catalogs/loa_lowz_$1"
export ILLUSTRIS_ROOT="$root/src/Illustris"
dest="$root/src/step_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID:-merge}"
mkdir "$dest"
git -C "$HOME/GraphWeb_DESI" archive "$2" workflows/p12a_vac | tar -x -C "$dest"
py=/pscratch/sd/d/dkololgi/conda/envs/cosmic_env/bin/python
if [[ $3 == worker ]]; then
  srun -N1 -n1 -c32 --gpus=1 "$py" -u "$dest/workflows/p12a_vac/lowz_full_vac.py" worker "$root" "$SLURM_ARRAY_TASK_ID"
else
  test "$3" = merge
  srun -N1 -n1 -c32 "$py" -u "$dest/workflows/p12a_vac/lowz_full_vac.py" merge "$root"
fi
