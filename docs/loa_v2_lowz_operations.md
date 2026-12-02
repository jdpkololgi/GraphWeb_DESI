# Corrected Loa low-z catalogues and provisional v2

Internal DESI Loa catalogues for the corrected P12-A redshift range
`0.01 <= z < 0.55`. They do not replace survey defaults, and neither
catalogue is a passed calibration. The live gate is still the one in
`CONTEXT.md`: a new checkpoint, transforms, 20/3/2 phase-policy bindings,
sealed-phase calibration, and golden-mock parity.

Code lives in `workflows/p12a_vac/`. These modules import the Illustris
tree at `ILLUSTRIS_ROOT` (default `/global/u2/d/dkololgi/TNG/Illustris`)
as soon as they load. The Slurm launchers do not use the live working
tree: they `git archive` a GraphWeb commit of `workflows/p12a_vac` and,
for the input stage, an Illustris commit, then point `ILLUSTRIS_ROOT` at
that snapshot.

## Which product is which

| Product | Writer | What it is |
| --- | --- | --- |
| Halo48 canary | `loa_trial.py` | Historical selection. Sixteen geometry-selected cores. Receipt class order is void/sheet/filament/knot. `science_release_ready` is false. |
| Frozen full-survey VAC | `property_environment.py` `VAC` | September halo48 FITS under `p12a_loa_full_20260925_v1`. This is what `loa_cigale_full.py` joins when `--v2` is omitted. |
| Corrected low-z v1 | `lowz_full_vac.py merge` | `DESI_LOA_P12A_LOWZ_V1.fits`. One ph012 encoder and the development seed-42 FMPE. Blind phases were not opened. |
| Provisional v2 | `loa_v2_model.py` | `DESI_LOA_P12A_LOWZ_V2.fits`. Twenty fold encoders plus the cos150 FMPE. Strict SBC failed on both blind phases. |

`loa_trial.py` exits unless `--historical-replay` is passed. The error
tells you to use `loa_lowz_pilot.py` for the corrected path. The pilot is
a parity check, not a catalogue writer.

The completed v2 tree cited by `CONTEXT.md` is
`$SCRATCH/graphweb_desi/catalogs/loa_v2_recovery_62254230/`.
Its acceptance file is `FULL_VAC_COMPLETE.json` next to the FITS.
The corrected v1 writer emits the same filename in its own root, with a
different schema. Read `MODEL` in the FITS header (`P12A_LOWZ` or
`P12A_V2`) before treating two `FULL_VAC_COMPLETE.json` files as the same
catalogue.

## Posterior columns

Both full-footprint writers emit one row per observed galaxy and, for
supported rows, 256 joint eigenvalue draws. These are per-galaxy draws.
They are not the coherent cap draws used for the separate Paper 3 field
product.

A draw is kept only if its eigenvalues are finite and ordered
`lambda1 <= lambda2 <= lambda3`. The stored quantiles are the
5, 16, 50, 84, and 95 percent points of those draws. The class index on a
draw is the number of eigenvalues above 0.2, so column 0/1/2/3 of `P_WEB`
is the fraction of draws in that bin. `P_WEB` sums to 1 on supported rows
and is NaN otherwise.

The v1 and v2 receipts both record class order as
void, wall, filament, cluster. The CIGALE plotting scripts label the same
four columns Void, Wall, Filament, Knot. The halo48 canary receipt still
says void, sheet, filament, knot. Join on column index, not on the label
string.

`QUALITY` is bit-packed. Bit 32 is set on every row. A value of 32 does
not mean the row passed calibration.

| Bit | Corrected v1 | Provisional v2 |
| --- | --- | --- |
| 1 | Unsupported; posterior left null | Unsupported; no posterior |
| 2 | `z >= 0.45` | `z >= 0.45`; ph019 coherent eigenvalue offset about `-0.02` |
| 32 | Development SBC failed; blind phases unopened | Provisional; strict SBC failed on both blind phases |
| 64 | `z >= 0.35` selection-transfer caution | Same caution |

Headers also set `PROVIS=True`, `SBC_PASS=False`, `NSAMPLE=256`,
`LTHRESH=0.2`, `RSMOOTH=7`, `RUNIT=Mpc/h`. The v2 header adds
`HIZWARN` for the `z >= 0.45` offset.

Supported draws are indexed by
`part{DRAW_PART:02}/{SGC|NGC}_draws.npy[DRAW_ROW]` with shape
`(n_supported, 256, 3)`. `CAP` 0 is SGC and 1 is NGC. `DRAW_ROW` is `-1`
when the row is unsupported. FITS row order is part 0–15, and SGC then
NGC inside each part. It is not TARGETID order.

The acceptance code requires 7,813,715 rows and 7,749,237 supported rows,
matching the sorted `TARGETID`s in the pinned observed file with
`0.01 <= z < 0.55`. v2 also requires the identity columns of each row
to match the pinned v1 FITS
(`sha256` prefix `c21804c7`).

## How a v2 row is built

Input grids use 5 Mpc cells. v1 stores a 3-channel field: counts,
apodized exposure, and `log_count_ratio`. v2 stores a 7-channel field:
counts, apodized exposure, binary exposure, three basis maps, and the
radial bin. The v2 encoder does not consume those seven channels.
`loa_v2_model.channels` rebuilds a 3-channel patch from indexes 0, 1, and
a `log_count_ratio` recomputed from the stored basis. Cropping the memmap
straight into the U-Net skips that rebuild.

v1 inference uses the single ph012 terminal checkpoint and
`seed_42/fmpe_estimator.pt`. v2 loads one of twenty out-of-fold U-Patch
encoders (`base=24`, `latent_channels=32`, terminal epoch 4) and the
cos150 FMPE at
`p12a_fmpe_sweep_20261128_095646/runs/cos150_s42/raw_e150.pt`.
The fold of a core is `CORE_ID` looked up in a table drawn once from
`numpy.random.default_rng([20261129, 0x4C4F41])` (`0x4C4F41` is the ASCII
bytes of `LOA`). The draw does not depend on the posterior. v2 core
shells are `[0.01, 0.25, 0.35, 0.45, 0.55)`. The 0.15 edge used by the
pilot and by the property plots is not a core boundary.

Each core's torch seed is `42110000 + 1000000 * cap + core_index`.
Draws are recentered as `mean + tau * (draw - mean)` with the pinned
`tau` before `theta_to_eigenvalues`. TF32 is off and deterministic algorithms are on.
v2 also sets `cudnn.deterministic`.

Workers replay the internal pilot at `BASE/loa_lowz_pilot_ed373de`
(`BASE` comes from Illustris `workflows.sbi.lowz_fmpe_development`).
For v2, only context columns from redshift onward are required to match
that pilot. The eigenvalue block is allowed to change. Both writers then
require 2,210 unique replayed TARGETIDs.
`docs/evidence/p12a_lowz_pilot_62157045/` is a separate
`check_lowz_pilot.py` readout from job 62157045 (2,210 sampled rows,
2,195 supported). Workers do not open that directory.

## Launch

Run from a Perlmutter compute node. The input builder refuses a host
whose name does not start with `nid`, and it refuses a missing
`SLURM_JOB_ID`. The pilot and `lowz_full_vac.py` also refuse `python -O`
because they test `__debug__`. The launchers unset `PYTHONOPTIMIZE`,
`PYTHONPATH`, `PYTHONHOME`, `PYTHONUSERBASE`, and `LD_PRELOAD`, set
`PYTHONNOUSERSITE=1`, and call

`/pscratch/sd/d/dkololgi/conda/envs/cosmic_env/bin/python`.

GPU steps also set `CUBLAS_WORKSPACE_CONFIG=:4096:8`.

Part directories and catalogue FITS are created with exclusive writes.
A second launch onto the same root raises `FileExistsError`. Nothing in
these scripts resumes a finished part. `loa_v2_model.py` also refuses a
leftover `.partial.fits`.

### Internal pilot

`loa_lowz_pilot.py` creates its output directory and will not overwrite
it. It replays an archived ph012 field patch and the first 128 rows of
the archived seed-42 posterior (torch seed 4788), then writes twenty
observed npz files: two caps, five shells
`[0.01, 0.15, 0.25, 0.35, 0.45, 0.55)`, and an edge plus an interior
core in each shell.

```bash
python workflows/p12a_vac/loa_lowz_pilot.py "$OUT"
python workflows/p12a_vac/check_lowz_pilot.py "$OUT" "$READOUT"
```

`check_lowz_pilot.py` does not import Illustris. It rewrites
`pilot.png` and `pilot.json` in an existing readout directory. The figure
is a sampled-patch QA, not a survey map.

### Corrected v1 footprint

`build_lowz_full.sbatch` requests one CPU node, 12 hours, account `desi`,
QOS `regular`. Its arguments are the GraphWeb commit and the Illustris
commit. It does not pass `--v2`, so the fields are the 3-channel set.
The root is `$SCRATCH/graphweb_desi/catalogs/loa_lowz_$SLURM_JOB_ID`.

```bash
sbatch workflows/p12a_vac/build_lowz_full.sbatch "$GW_COMMIT" "$ILL_COMMIT"
```

`full_lowz_step.sbatch` does not request an account, a QOS, a walltime,
or a GPU in its header. The worker branch still runs `srun --gpus=1`, so
the allocation has to provide a GPU. Arguments are the input job id, the
GraphWeb commit, and `worker` or `merge`. The array task id is the part
index, 0 through 15. `merge` is the only v1 catalogue writer.

```bash
sbatch --array=0-15 workflows/p12a_vac/full_lowz_step.sbatch "$INPUT_JOB" "$GW_COMMIT" worker
sbatch workflows/p12a_vac/full_lowz_step.sbatch "$INPUT_JOB" "$GW_COMMIT" merge
```

### Provisional v2

`loa_v2_step.sbatch` only sets the Scratch license and `--no-requeue`.
Put the node count, CPUs, GPU, account, and walltime on the `sbatch`
command. The first argument is the stage. The root defaults to
`$SCRATCH/graphweb_desi/catalogs/loa_v2_$SLURM_JOB_ID`; a fourth argument
replaces that job id. `inputs` archives Illustris from the third
argument and runs `lowz_full_inputs.py --v2 --workers 120`. `worker`
runs `worker-v2` with `SLURM_ARRAY_TASK_ID` as the part. `merge` runs
`loa_v2_model.py`, which is the v2 acceptance writer. Any other stage
exits 2.

```bash
sbatch workflows/p12a_vac/loa_v2_step.sbatch inputs "$GW_COMMIT" "$ILL_COMMIT"
sbatch --array=0-15 workflows/p12a_vac/loa_v2_step.sbatch worker "$GW_COMMIT" "$ILL_COMMIT" "$ROOT_ID"
sbatch workflows/p12a_vac/loa_v2_step.sbatch merge "$GW_COMMIT" "$ILL_COMMIT" "$ROOT_ID"
```

`worker` on a `--v2` input root fails: those npz files have `core_id`,
`lo`, and `hi` instead of the v1 `core` key, and the field has seven
channels. `lowz_full_vac.py merge` writes the v1 filename and header.
Point a v2 root at `loa_v2_model.py`.

`recover_loa_v2.sh` is the pinned recovery, not a general resubmit. It
must already be inside an allocation. It symlinks inputs from
`loa_v2_62234872`, archives the GraphWeb commit given as `$1`, and uses
that old tree's Illustris snapshot. It then runs `smoke-v2` on part 0,
sixteen `worker-v2` tasks (`SLURM_PROCID`, four per node across four
nodes), and `loa_v2_model.py`. Logs go to `recovery.log` under
`loa_v2_recovery_$SLURM_JOB_ID`.

`smoke-v2` is v2-only. It stops after two supported cores in the first
cap, writes `part00/TWO_CORES_PASS.json`, and returns before
`*_rows.npy` and `COMPLETE.json`. A smoke directory cannot be merged.

Before each v2 part, `golden` replays the folds owned by that part.
The loop is `range(part, 20, 16)`, so parts 0–3 each replay two folds
and parts 4–15 each replay one. Across the sixteen parts every fold is
replayed once, on archived ph018 patches. The same call replays the
first 128 rows of `ph018_v2_{part}.npz` (torch seed `4788 + part`).
A mismatch aborts the part.

Do not import `loa_v2_model` under the name `v` inside the worker. An
earlier loop used `v` for a quantile array and rebound the module; the
next core then called the encoder on that array. The import name in
`lowz_full_vac.py` is `deployment`.

## CIGALE-only property checks

`loa_cigale_full.py` without `--v2` still joins the September halo48 VAC
from `property_environment.py`. `--v2` switches the source to
`loa_v2_recovery_62254230/DESI_LOA_P12A_LOWZ_V2.fits` and checks its
sha256 against that directory's `FULL_VAC_COMPLETE.json`. The flag also
keeps Zou `FLUX_G`, `FLUX_R`, and `EBV`. It requires `SLURM_STEP_ID`, so
run it under `srun`, not only inside a job shell that has
`SLURM_JOB_ID`. The output directory must not exist. Match cuts are
unchanged: one source row per TARGETID, separation under 1 arcsec, and
`abs(dz)/(1+z) < 0.001`. Repeated consistent source rows are left
unmatched with `CIGALE_AMBIGUOUS` set. Posterior columns are copied
through and checked.

```bash
srun python workflows/p12a_vac/loa_cigale_full.py --v2 --out "$JOIN/join"
```

`workflows/presentation/loa_v2_cigale_only.py` also requires
`SLURM_STEP_ID`. The output directory must already exist; the script
overwrites `colour_mass.png`, `matched_properties.png`, and
`properties.json`. It uses the two historical mass-complete parents
`observed_original_z015020.fits` and `observed_original_z020030.fits`,
asserts log10 stellar-mass floors 10.60 and 10.96, and reads colour
and SFR from the Zou catalogue at `CIGALE_SOURCE_ROW`. Observed
g−r is `-2.5 log10(FLUX_G/FLUX_R)`. A galaxy is counted quenched when
`SFR_CG_15 / MASS_CG_15 < 1e-11`. Modal and probability weights are
renormalized inside mass-redshift cells of 0.1 dex by 0.01 in redshift.
A cell is kept when every class has at least 20 galaxies and the Kish-style
effective count is at least 20. The archived result is
`docs/figures/loa_v2_cigale/`. In the `0.15 <= z < 0.20` window that
file records 534,070 parent rows, 533,939 used, and 532,907 in the common
cells. In `0.20 <= z < 0.30` the counts are 611,197, 611,108, and
607,522.

`workflows/presentation/loa_v2_lowmass_hist.py` takes a directory that
already contains `join/JOIN.json`. It writes `lowmass.png`,
`gat_pair.png`, `mass_slices.png`, and `plots.json` beside that `join/`
directory. It does not apply the 10.60 / 10.96 floors. The low-redshift
panels are `0.01 <= z < 0.15`, with and without
`9.5 <= log10 M < 10`. The blue fraction uses observed g−r below 0.75
on the same Zou flux ratio. The legacy comparison reads
`DESI_BGS_PRERELEASE_VAC.pkl` at the repository root and requires sha256
`220a55f95d6bd3ecfb6fdf4da6deb96974feaae94c2e7469e382f92523cb384e`.
TARGETIDs that occur more than once in that pickle are dropped
completely. The remaining rows must agree to 1 arcsec and
`abs(dz)/(1+z) < 0.001` at `z < 0.06`. Mass-slice guides, where a
row exists, are the maximum `adopted_logmass95` in
`$SCRATCH/graphweb_desi/outputs/loa_mass_complete_20261016_v1/mass_limits.csv`
for `population=all`.

## Photometric decomposition diagnostic

`common_photometry_decomposition.py` is a read-only Loa-versus-Abacus
parent diagnostic. It does not write a VAC and it does not change Loa,
CFM, or the mocks. Distances are AbacusSummit c000 flat Lambda-CDM
with an h=1 distance modulus, not Planck18.

```bash
python workflows/p12a_vac/common_photometry_decomposition.py --out-dir "$OUT"
```

| Flag | Behaviour |
| --- | --- |
| `--out-dir` | Required. Created if needed. `RESULTS.json` is refused when it already exists unless `--overwrite` is set. |
| `--stride` | Default 20. Parent rows are read with that stride, and histogram counts are multiplied by it. |
| `--phase` | Default `ph000`. Any other phase, including ph006 and the sealed phases, raises `PermissionError`. |
| `--allow-login` | Bypasses the `SLURM_JOB_ID` refusal. The full scan is a CFS read. |

The common mask is NSIDE 256 pixels that contain both the Loa and the
mock `BGS_BRIGHT_0` randoms. Domain order is SGC/N, SGC/S, NGC/N, NGC/S.
Mock PHOTSYS is N only for NGC and DEC greater than 32.375; an SGC galaxy
above that declination stays S. Targeted limits are r < 19.50 (S) and
r < 19.54 (N), plus a uniform 19.50 control. Parent rows fainter than
the target limit are kept through the delivered parent floor so each rung
can report the fraction with stored r >= 19.9 and r >= 20.1.

Part A compares the empirical FastSpecFit K-correction and colour with the
v0.1 and v1 recipes. Part B builds luminosity-function and colour censuses
for Loa and for two mock views (observer-inverted, and z=0.1-anchored).
Part C is a fixed-parent counterfactual: the stored absolute magnitude,
distance modulus, and evolution Q stay on the row, and only K and
colour change. v0.1 uses Q=0.80; v1 uses Q=0.67. Scatter added on
the explicit scatter rung uses `default_rng(20261123)`. The script writes
`common_mask_4xnpix.npy`, `LOA_EMPIRICAL_SURFACES.npz`, and `RESULTS.json`.
`RESULTS.json` records the limit in its `limits` field: one exposed ph000
parent, stride-weighted, against completeness-weighted Loa v2.1 plus
FastSpecFit v1.0. It is not an altMTL fibre assignment, and it does not
open ph018 or ph019.

`tests/test_common_photometry_decomposition.py` covers the phase gate, the
SGC high-declination PHOTSYS case, the surface and quantile-map helpers,
and a synthetic K-correction shift. The cached-FITS test skips
when the scratch rest-frame file is absent.
