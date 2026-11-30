# Active Workflow Index

## Upstream retraining phase decision (2026-10-27)

Illustris has adopted a shared P12-A/CFM 20/3/2 split: train ph000–005,
ph007–011, ph014–017, ph020–024; development/calibration ph006/012/013;
final test ph018/019 after model/calibration freeze. Gaussian R7 is unchanged.
Authority: `../TNG/Illustris/configs/shared_phase_policy_20261027.json` and
`../TNG/Illustris/docs/shared_phase_policy_20261027.md`, plus its SCIENCE_LOG.
Expanded training products and runtime contracts are not yet ready. This
supersedes old exclusions for NEW fits only; preserve existing VAC/checkpoint
provenance and historical results. A replacement handoff needs new checkpoint,
transforms and phase-policy bindings, fresh calibration and golden-mock parity.
No DESI deployment, file replacement or scheduler work is authorized here.

## P12-A Loa provisional delivery (2026-09-28)

The existing full-survey halo48 VAC is technically complete and provisional.
Current work preserves its trained model, original mocks, selection and posterior
values. Mock-repair investigation is stopped by user direction.

- Release notes and limitations: `docs/p12a_provisional_release_20260928.md`.
- Read-only atlas/integrity entrypoint: `workflows/p12a_vac/visual_atlas.py`.
- Parent roadmap: `../TNG/Illustris/docs/plan_desi_p12a_vac_20260924.md`.
- Original production evidence: `docs/evidence/p12a_loa_full_20260925/`.

Real-DESI coverage is unverified. Known high-redshift population mismatch remains;
no physical-evolution claim or automatic low-redshift certification is warranted.
Historical workflow listings below do not replace the frozen P12-A VAC.

## Corrected low-z Loa and provisional v2 (2026-11-29)

Separate from the frozen halo48 VAC. Production QA of the v2 FITS passed;
the blind calibration gate did not. Do not point survey defaults at either
new catalogue. The runbook is `docs/loa_v2_lowz_operations.md`.

- Internal pilot, not a release writer: `workflows/p12a_vac/loa_lowz_pilot.py`
- Read-only pilot readout: `workflows/p12a_vac/check_lowz_pilot.py`
- Corrected v1 inputs and catalogue: `workflows/p12a_vac/lowz_full_inputs.py`,
  `lowz_full_vac.py`, `build_lowz_full.sbatch`, `full_lowz_step.sbatch`
- Provisional v2: `workflows/p12a_vac/loa_v2_step.sbatch`, `loa_v2_model.py`.
  The pinned recovery `recover_loa_v2.sh` is tied to the `loa_v2_62234872` inputs.
- v2 CIGALE join: `workflows/p12a_vac/loa_cigale_full.py --v2` under `srun`
  (`SLURM_STEP_ID`).
  Omitting `--v2` still joins the September halo48 VAC.
- Property figures, Zou catalogue fluxes only:
  `workflows/presentation/loa_v2_cigale_only.py`,
  `workflows/presentation/loa_v2_lowmass_hist.py`
- Read-only photometry diagnostic, exposed ph000 only:
  `workflows/p12a_vac/common_photometry_decomposition.py`
- `loa_trial.py` now requires `--historical-replay`.

This file is the Phase 0 quick reference for what to run in this repository now.
For scratch layout, conda envs, and Perlmutter job recipes, see `~/.claude/CLAUDE.md`;
for launch commands see `RUNBOOK.md`.

## Active

- Low-z catalog assembly for the GAT classifier:
  - Canonical: `workflows/catalog/load_catalog.py`
  - Compatibility shim: `load_catalog.py`
- Bright BGS catalog assembly for Gudhi/Jraph:
  - Canonical: `workflows/catalog/build_bgs_maglim_catalog.py`
  - Produces the magnitude-limited FITS table used by the full-graph Gudhi stack.
- GAT graph inference pipeline:
  - Canonical: `workflows/graph_inference/graph_catalog.py`
  - Compatibility shim: `graph_catalog.py`
- Gudhi/cuGraph graph construction:
  - Full graph: `workflows/graph_construction/build_desi_bgs_gudhi_graph.py`
  - Feature export: `workflows/graph_construction/desi_graph_features_cugraph.py`
  - Wedge subset: `workflows/graph_construction/subset_desi_graph_wedge.py`
  - Use Mpc coordinates (`--coord-units mpc`, default) for Abacus/Jraph parity.
- Jraph inference:
  - Active DESI wedge inference: `workflows/jraph_inference/jraph_infer_desi_wedge_from_gnn_npz.py`
  - Legacy PyG-cache wedge builder: `workflows/jraph_inference/build_desi_wedge_jraph_cache.py`
  - Feature-parity experiment: `workflows/jraph_inference/experiment_desi_feature_parity.py`
- Utility:
  - Canonical: `workflows/utilities/galaxy_catalog.py`
  - Canonical: `workflows/utilities/investigate_edges.py`
  - Compatibility shims: `galaxy_catalog.py`, `investigate_edges.py`
- Shared helpers:
  - Config paths: `shared/config_paths.py` (shim: `config_paths.py`)
  - Abacus/Jraph coordinate and edge-feature parity: `shared/abacus_gnn_parity.py`

## Visualization

- Active: `workflows/visualization/visualize_desi_wedge_cweb_3d.ipynb`
- Archived notebooks: `workflows/visualization/archive/` (LOA catalog, graph subvolume; see README)

## Experimental

- Notebook-driven variants under this repo are exploratory unless explicitly promoted.

## Legacy/To retire

- Any duplicate notebook/script flow superseded by `graph_catalog.py`.
- Older Mpc/h DESI wedge artifacts are deprecated; prefer the expanded Mpc-parity
  paths in `workflows/catalog/JRAPH_INPUTS_expanded_wedge.txt`.

## Compatibility policy

- Root-level script names are temporary wrappers to keep existing commands working.
- Prefer calling canonical workflow paths for new scripts, docs, and SLURM launchers.
- Config paths canonical module: `shared/config_paths.py` (shim: `config_paths.py`)
