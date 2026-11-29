#!/bin/bash
set -euo pipefail
: "${SLURM_JOB_ID:?interactive allocation required}"
old="$SCRATCH/graphweb_desi/catalogs/loa_v2_62234872"
root="$SCRATCH/graphweb_desi/catalogs/loa_v2_recovery_$SLURM_JOB_ID"
mkdir "$root"; mkdir "$root/src" "$root/smoke"
exec >"$root/recovery.log" 2>&1
ln -s "$old/inputs" "$root/inputs";ln -s "$old/inputs" "$root/smoke/inputs"
git -C "$HOME/GraphWeb_DESI" archive "$1" workflows/p12a_vac |tar -x -C "$root/src"
cd "$root/src/workflows/p12a_vac"
unset PYTHONPATH PYTHONHOME PYTHONUSERBASE LD_PRELOAD PYTHONOPTIMIZE
export PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 CUBLAS_WORKSPACE_CONFIG=:4096:8
export ILLUSTRIS_ROOT="$old/src/Illustris"
export PY=/pscratch/sd/d/dkololgi/conda/envs/cosmic_env/bin/python ROOT="$root"
srun -N1 -n1 -c32 --gpus=1 "$PY" -u lowz_full_vac.py smoke-v2 "$root/smoke" 0
test -s "$root/smoke/part00/TWO_CORES_PASS.json"
srun -N4 -n16 --ntasks-per-node=4 -c32 --gpus-per-task=1 --gpu-bind=single:1 --kill-on-bad-exit=1 bash -c 'exec "$PY" -u lowz_full_vac.py worker-v2 "$ROOT" "$SLURM_PROCID" >"$ROOT/worker_$SLURM_PROCID.log" 2>&1'
srun -N1 -n1 -c32 "$PY" -u loa_v2_model.py "$root"
test -s "$root/FULL_VAC_COMPLETE.json"
