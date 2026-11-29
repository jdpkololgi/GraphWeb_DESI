#!/bin/bash
#SBATCH --licenses=scratch
#SBATCH --no-requeue
set -euo pipefail
unset PYTHONPATH PYTHONHOME PYTHONUSERBASE LD_PRELOAD PYTHONOPTIMIZE
export PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 CUBLAS_WORKSPACE_CONFIG=:4096:8
root="$SCRATCH/graphweb_desi/catalogs/loa_v2_${4:-$SLURM_JOB_ID}"
if [[ $1 == inputs ]];then
  mkdir "$root";mkdir -p "$root/src/Illustris"
  git -C "$HOME/TNG/Illustris" archive "$3" |tar -x -C "$root/src/Illustris"
fi
dest="$root/src/step_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID:-single}"
mkdir "$dest"
git -C "$HOME/GraphWeb_DESI" archive "$2" workflows/p12a_vac |tar -x -C "$dest"
export ILLUSTRIS_ROOT="$root/src/Illustris"
cd "$dest/workflows/p12a_vac"
py=/pscratch/sd/d/dkololgi/conda/envs/cosmic_env/bin/python
case "$1" in
 inputs) srun -N1 -n1 -c128 --threads-per-core=1 "$py" -u lowz_full_inputs.py "$root/inputs" --v2 --workers 120;;
 worker) srun -N1 -n1 -c32 --gpus=1 "$py" -u lowz_full_vac.py worker-v2 "$root" "$SLURM_ARRAY_TASK_ID";;
 merge) srun -N1 -n1 -c128 --threads-per-core=1 "$py" -u loa_v2_model.py "$root";;
 *) exit 2;;
esac
