# GraphWeb_DESI Runbook

This runbook lists validated workflow entrypoints and launch commands.

## Environment setup

Recommended shell setup for GraphWeb workflows:

```bash
source ~/.bashrc
conda activate cosmic_env
desienv
```

If `desimodel` import remains unavailable in your shell context, use the
canonical script paths and environment used in validation notes. The catalog
workflow also includes a hardcoded `desimodel` fallback path.

## Canonical workflows

### Catalog assembly

Canonical:

```bash
python workflows/catalog/load_catalog.py --help
```

Compatibility wrapper:

```bash
python load_catalog.py --help
```

Example run:

```bash
python workflows/catalog/load_catalog.py --out-dir .
```

### Graph inference pipeline

Canonical:

```bash
python workflows/graph_inference/graph_catalog.py --help
```

Compatibility wrapper:

```bash
python graph_catalog.py --help
```

Example no-plot cache-only probe:

```bash
python workflows/graph_inference/graph_catalog.py --cache-mode cache-only --no-summary-plot
```

If model checkpoint path differs from config default:

```bash
python workflows/graph_inference/graph_catalog.py --model-path /path/to/trained_gat_model.pth
```

### Gudhi/cuGraph/Jraph wedge inference

This path is for DESI wedge eigenvalue regression with an Abacus-trained Jraph
model. It is not a replacement command for the all-sky GAT VAC workflow above.
Run it on Perlmutter from an environment with DESI, Gudhi/cuGraph where needed,
JAX/Haiku/Jraph, and access to the Illustris training repo.

Build the bright BGS catalog if it does not already exist:

```bash
python workflows/catalog/build_bgs_maglim_catalog.py \
  --out-path /pscratch/sd/d/dkololgi/graphweb_desi/catalogs/bgs_maglim_bright_galaxy_zwarn0_dchi2ge25.fits
```

Build the full Mpc-parity graph and export graph features:

```bash
python workflows/graph_construction/build_desi_bgs_gudhi_graph.py \
  --catalog-path /pscratch/sd/d/dkololgi/graphweb_desi/catalogs/bgs_maglim_bright_galaxy_zwarn0_dchi2ge25.fits \
  --out-dir /pscratch/sd/d/dkololgi/graphweb_desi/outputs/gudhi_hemi_full_alphasq_inf_seed42_bright_mpc \
  --alpha-sq inf \
  --coord-units mpc

python workflows/graph_construction/desi_graph_features_cugraph.py \
  --metadata-path /pscratch/sd/d/dkololgi/graphweb_desi/outputs/gudhi_hemi_full_alphasq_inf_seed42_bright_mpc/desi_delaunay_metadata.json \
  --out-dir /pscratch/sd/d/dkololgi/graphweb_desi/outputs/gudhi_hemi_full_alphasq_inf_seed42_bright_mpc \
  --out-prefix desi_bgs_cugraph
```

Subset the expanded Abacus-parity DESI wedge and run inference:

```bash
source workflows/catalog/JRAPH_INPUTS_expanded_wedge.txt

python workflows/graph_construction/subset_desi_graph_wedge.py \
  --graph-metadata /pscratch/sd/d/dkololgi/graphweb_desi/outputs/gudhi_hemi_full_alphasq_inf_seed42_bright_mpc/desi_delaunay_metadata.json \
  --catalog-path /pscratch/sd/d/dkololgi/graphweb_desi/catalogs/bgs_maglim_bright_galaxy_zwarn0_dchi2ge25.fits \
  --parent-gnn-arrays /pscratch/sd/d/dkololgi/graphweb_desi/outputs/gudhi_hemi_full_alphasq_inf_seed42_bright_mpc/desi_bgs_cugraph_gnn_arrays.npz \
  --parent-gnn-metadata /pscratch/sd/d/dkololgi/graphweb_desi/outputs/gudhi_hemi_full_alphasq_inf_seed42_bright_mpc/desi_bgs_cugraph_gnn_metadata.json \
  --out-dir /pscratch/sd/d/dkololgi/graphweb_desi/outputs/desi_wedge_expanded_ra120_160_dec14p5_30p6_z0p2_0p3_bright_mpc_from_fullgraph \
  --out-prefix desi_delaunay_wedge_expanded_ra120_160_dec14p5_30p6_z0p2_0p3_bright_mpc \
  --ra-min 120 --ra-max 160 --dec-min 14.5 --dec-max 30.6 --z-min 0.2 --z-max 0.3

python workflows/jraph_inference/jraph_infer_desi_wedge_from_gnn_npz.py \
  --abacus-run-dir "${ABACUS_RUN_DIR}" \
  --calibration-cache "${CALIBRATION_CACHE}" \
  --abacus-gnn-arrays "${ABACUS_WEDGE_GNN_ARRAYS}" \
  --desi-gnn-arrays "${DESI_GNN_ARRAYS}" \
  --desi-gnn-metadata "${DESI_GNN_METADATA}" \
  --desi-global-node-ids "${DESI_GLOBAL_NODE_IDS}" \
  --desi-wedge-catalog-npz "${DESI_WEDGE_CATALOG_NPZ}" \
  --output-dir "$(dirname "${INFER_DIR}")" \
  --run-name "${INFER_RUN_NAME}"
```

`INFER_DIR` in `workflows/catalog/JRAPH_INPUTS_expanded_wedge.txt` is the full
intended run directory, so the command passes its parent as `--output-dir` and
the basename as `--run-name`. Jraph inference uses `ILLUSTRIS_ROOT` to find
`shared/graph_net_models.py`; the GAT classifier uses `ILLUSTRIS_REPO_ROOT` from
`shared/config_paths.py`.

### Utility workflows

Canonical:

```bash
python workflows/utilities/galaxy_catalog.py --help
python workflows/utilities/investigate_edges.py --help
```

Compatibility wrappers:

```bash
python galaxy_catalog.py --help
python investigate_edges.py --help
```

## Corrected Loa low-z and provisional v2

This is not a drop-in replacement for the halo48 canary or the frozen
full-survey VAC. `loa_trial.py` exits unless `--historical-replay` is set.
Column meanings, the v1/v2 split, and the failure modes are in
`docs/loa_v2_lowz_operations.md`. Short form:

- Run the input builder on a `nid` host with `SLURM_JOB_ID` set. Do not use
  `python -O`. The launchers unset `PYTHONPATH` and call the `cosmic_env`
  interpreter under `/pscratch/sd/d/dkololgi/conda/envs/cosmic_env/bin/python`.
- `build_lowz_full.sbatch` writes 3-channel v1 fields. v2 fields come from
  `loa_v2_step.sbatch inputs`, which passes `--v2`.
- v1 catalogue acceptance is `lowz_full_vac.py merge`. v2 acceptance is
  `loa_v2_model.py`. Part directories and the FITS are exclusive creates.
- `worker` and `worker-v2` are not interchangeable. A v2 input root has no
  v1 `core` key, and its memmap has seven channels. The encoder still wants
  the three channels rebuilt by `loa_v2_model.channels`.
- `loa_cigale_full.py --v2` and the two `loa_v2_*.py` presentation scripts
  require `SLURM_STEP_ID`. `--v2` checks the recovery FITS
  `loa_v2_recovery_62254230/DESI_LOA_P12A_LOWZ_V2.fits` against
  `FULL_VAC_COMPLETE.json`.

```bash
sbatch workflows/p12a_vac/build_lowz_full.sbatch "$GW_COMMIT" "$ILL_COMMIT"
sbatch --array=0-15 workflows/p12a_vac/full_lowz_step.sbatch "$INPUT_JOB" "$GW_COMMIT" worker
sbatch workflows/p12a_vac/full_lowz_step.sbatch "$INPUT_JOB" "$GW_COMMIT" merge

sbatch workflows/p12a_vac/loa_v2_step.sbatch inputs "$GW_COMMIT" "$ILL_COMMIT"
sbatch --array=0-15 workflows/p12a_vac/loa_v2_step.sbatch worker "$GW_COMMIT" "$ILL_COMMIT" "$ROOT_ID"
sbatch workflows/p12a_vac/loa_v2_step.sbatch merge "$GW_COMMIT" "$ILL_COMMIT" "$ROOT_ID"
```

`full_lowz_step.sbatch` and `loa_v2_step.sbatch` do not request an account,
QOS, walltime, or GPU in the header. The worker `srun` lines still ask for
one GPU, so the allocation has to provide it. `recover_loa_v2.sh` is the
pinned recovery of `loa_v2_62234872`, not a template for a new root.

The photometric decomposition is a separate read-only diagnostic. It refuses
any phase other than exposed `ph000` and uses c000 h=1 distances:

```bash
python workflows/p12a_vac/common_photometry_decomposition.py --out-dir "$OUT"
```

## Notes

- Active workflows and statuses: `ACTIVE_WORKFLOWS.md`
- Reorg notes: `docs/migration/WORKFLOW_REORG.md`
- Shim policy: `scripts/SHIM_DEPRECATION.md`
- Prefer canonical `workflows/...` paths in new docs and launch scripts.
