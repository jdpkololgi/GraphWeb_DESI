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

## Loa presentation diagnostics (2026-10-28)

These commands reproduce display products from frozen expanded U-Net seed-17
shared-state fields. They do not train, sample a new posterior, or replace the
P12-A VAC. In these displays class 0/1/2/3 means void/wall/filament/knot; the
VAC receipt uses sheet/knot for the same slots 1 and 3. Narrative receipts stay
in the dated notes indexed from `ACTIVE_WORKFLOWS.md`. This section is the
launch contract.

Shared constraints, read from the scripts:

- Every generator requires `SLURM_JOB_ID` and a hostname starting with `nid`.
  The cube, light-cone, tidal, and video scripts `assert` that; the structure
  audit raises `RuntimeError('Approved compute allocation required')`.
- `--out` / the positional output directory must not exist
  (`mkdir(exist_ok=False)`). Use a new directory to rerun. The video validator
  is the exception: it rewrites `VALIDATION.json` in an existing release directory.
- Fields come from
  `/pscratch/sd/d/dkololgi/graphweb_desi/outputs/loa_shared_sixfit_20261026_v1/production_v1/<CAP>_seed17/`.
  Native cell size is 6.766 Mpc/h. R7 smoothing is a property of the saved
  training target, not something these renderers add.
- CPU only. No script flag requests a GPU.

### NGC density volume tour

Renderer and validator:

```bash
python workflows/presentation/loa_density_video_20261028.py \
  --out /pscratch/sd/d/dkololgi/graphweb_desi/outputs/loa_density_video_NEW

python workflows/presentation/validate_loa_density_video_20261028.py \
  /pscratch/sd/d/dkololgi/graphweb_desi/outputs/loa_density_video_20261028_v1/release
```

The validated release is the `release/` directory named in
`docs/loa_density_video_20261028.json` (VP9 WebM, 1280×720, 24 fps, 80 s,
1920 frames). This checkout's renderer still hashes to the receipt's
`renderer_sha256` (`b360d521…d35e56a`). Source field
`NGC_seed17/unet_x_17_FIELD.h5` is hard-coded; the structure audit pins the
same file (`b5e6f717…4db30b7e`) and the same Region A centre.

What the renderer actually does:

- `--smoke` renders ten timestamps, writes PNGs plus `COMPLETE.json` with
  `smoke: true` and `video_sha256: null`, and does not start ffmpeg. The
  validator rejects a smoke receipt.
- A full run needs `ffmpeg` with `libvpx-vp9` and writes
  `loa-ngc-density-tour.webm`. Ray casting is 960×540; `annotate()` pastes
  that buffer onto a 1280×720 canvas. Probe the canvas size, not 960×540.
- Chapters, in seconds: orbit 0–18 (2×2×2 pooled overview, cell 13.532 Mpc/h),
  zoom 18–30, opacity sweep 30–44, native xy slices 44–56, draws 56–72
  (four seconds each), arithmetic mean 72–80. Draw index 4 is the mean of the
  four density crops, not a fifth sample and not an average of images.
- For `t < 30` the native zoom uses the full first draw. The detail crop is
  used only at `t >= 30`.
- The 600 Mpc/h figure is the clip box (Region A centre ± 300). The camera
  span is 900 Mpc/h in the volume chapters and 620 Mpc/h in the slice chapter.
- Region A is the cell whose 65-cell support fraction exceeds 0.98 and which
  lies nearest the coordinate-wise median of cells with `support >= 0.5` and
  `coverage > 0`. The release JSON calls that point a centroid; the code uses
  the median of cell indices, not the mean. Density is not an input.
  Trilinear sampling returns missing if any of the eight corners is missing.
  The pooled overview is stricter than that native mask: support must still
  average at least 0.5, and all eight native cells must have coverage.
- Colour saturates at ρ/ρ̄ = 0.5 and 8. Default opacity cutoff is 1.25; the
  sweep runs from 0.75 up to 3.2 and back. Strength is 0.10. The optical-depth
  divisor stays 6.766 even when the overview step is `0.35 * 13.532`. Overview
  and native views therefore do not share one extinction law rescaled by cell
  size. `COMPLETE.json` records the exact formula.
- `posterior_qualified` is written `false`. Four draws illustrate variation.

Validator pitfalls: it requires `SLURM_JOB_ID` but not an `nid` hostname. It
needs `ffprobe`, `ffmpeg`, and the Playwright runtime under
`/pscratch/sd/d/dkololgi/abacus/e2e_field_v3/loa_field_atlas_20260930_v1/`.
It checks draw changes inside the volume crop and that slice-chapter padding
left of the 600 Mpc/h box stays black.

### Cube, light-cone, and structure audit

```bash
python workflows/presentation/loa_cube_projections_20261028.py --out NEW_CUBE_DIR

python workflows/presentation/loa_lightcone_20261028.py NEW_CONE_DIR

python workflows/presentation/loa_lightcone_tidal_20261028.py NEW_TIDAL_DIR \
  --manifest NEW_CONE_DIR/manifest.json --workers 32

python workflows/presentation/loa_structure_audit_20261028.py --out NEW_AUDIT_DIR
```

- Run the tidal exporter as a script. It imports `loa_lightcone_20261028`
  from the script directory and inserts
  `/global/u2/d/dkololgi/TNG/Illustris/workflows/sbi` before loading
  `e2e_footprint_tidal_operator`. `--manifest` is the density wedge manifest.
  `--workers` defaults to 32. After writing assets it refuses a compressed
  tidal payload of 38 MiB or larger, and it does not write `manifest.json`
  if that check fails.
- The cube script loads the same operator by absolute path
  (`/global/u2/d/dkololgi/TNG/Illustris/workflows/sbi/e2e_footprint_tidal_operator.py`)
  and checks `vac_properties.npz` against `PLAN.json` (5,436,413 rows). Anchor
  selection is the seeded 4096-row search in
  `docs/loa_cube_projections_20261028.md`, not every galaxy near the median.
- The light-cone galaxy cut is `Z_not4clus` on
  `BGS_BRIGHT_full_HPmapcut.dat.fits`, half-open `[0.15, 0.55)`, plus
  `(BGS_TARGET & 2) != 0`, `ZWARN == 0`, `DELTACHI2 >= 25`, `SPECTYPE=GALAXY`.
  Parent coordinates supply the distance–redshift mapping; the script aborts
  if interpolation error reaches 0.01 Mpc/h.
- The structure audit overwrites nothing inside the video release. It writes
  `RESULTS.json`, `diagnostic.png`, and `tidal_sensitivity_layers.npz` in the
  new `--out` directory. Exterior mass is δ = 0 (mean density). Source widths
  96, 144, and 192 cells are sensitivity tests, not a convergence proof.

## Notes

- Active workflows and statuses: `ACTIVE_WORKFLOWS.md`
- Reorg notes: `docs/migration/WORKFLOW_REORG.md`
- Shim policy: `scripts/SHIM_DEPRECATION.md`
- Prefer canonical `workflows/...` paths in new docs and launch scripts.
