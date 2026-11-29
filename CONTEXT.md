# CONTEXT.md — GraphWeb_DESI Live State Dashboard

**Last Modified:** 2026-11-29
**Rule:** Overwrite in place on `save-state` (keep ≤ 4 KB). Durable cross-repo science goes in `~/TNG/Illustris/SCIENCE_LOG.md`; Slurm/receipt telemetry goes in `~/TNG/Illustris/RUN_LOG.md`. Pre-2026-11-22 context archived in `docs/log_archive/CONTEXT_2026_pre_nov22.md`.

---

## 1. Active Deliverable & Current Status

Use whole-cap draws for filament association. Seam consistency is not calibration; see the [shared science log](../TNG/Illustris/SCIENCE_LOG.md).

- **Separate Paper 3 field product:** Loa has 32 coherent draws per cap; the viewer exposes class probabilities and individual density slices. Matched blind power and confusion matrices: `../TNG/Illustris/docs/paper3_blind_field_handoff.md`. This is not a replacement Paper 2 VAC or a DESI calibration claim.

- **Role:** Observational DESI BGS DR2 (Loa / FastSpecFit) application layer for **Paper 2** (per-galaxy probabilistic cosmic-web VAC: ordered $R_7$ tidal eigenvalues $\lambda_1 \le \lambda_2 \le \lambda_3$ and derived T-Web probabilities).
- **Current observational status:** Loa v1 complete and retained. V2 inputs complete; initial inference stopped after a Python name collision. Recovery uses version 91386bb, a two-core gate and 16 parallel shards (see RUN_LOG). Require the new FITS and FULL_VAC_COMPLETE.json before using v2. Blind SBC failed both phases; coherent high-z bias on ph019. No change to survey defaults.

---

## 2. Claim & Provenance Table (Current Observational Artifacts)

| Artifact / Product | Scope & Provenance | Split / Coverage | Status | Reference |
| :--- | :--- | :--- | :--- | :--- |
| **Frozen P12-A Loa Pipeline** | Historical $z \ge 0.15$ U-PATCH + FMPE (pre-low-z retraining; legacy `HALO_INDEX` lineage preserved explicitly) | DESI DR2 Loa BGS | Frozen baseline — do **not** label as low-z corrected | `../TNG/Illustris/docs/plan_desi_p12a_vac_20260924.md` |
| **Loa Six-Fit / Closure & Presentation Diagnostics** | Mass-redshift matched colour/quenching closure, filament geometry audits, NGC density volume tour | DESI DR2 Loa BGS + FastSpecFit | Sensitivity & presentation diagnostics (not new calibrated VAC) | Commits `0ceafe7`, `e2df159`, `2017557` |
| **Legacy GAT / Jraph Wedge** | Historical TNG-300 GAT classifier & Abacus wedge Jraph inference (~112.8k galaxies, ~99.7% FastSpecFit TARGETID match) | Historical / pre-P12-A | Legacy reference only | `ACTIVE_WORKFLOWS.md` |

---

## 3. Frozen Interface Rules & Guardrails

- **Upstream source of truth:** `~/TNG/Illustris` (`ILLUSTRIS_ROOT` / `ILLUSTRIS_REPO_ROOT`; shared `SCIENCE_LOG.md` & `RUN_LOG.md`).
- **Replacement VAC gate (required before changing DESI defaults):** New low-z ($0.01 \le z < 0.55$) checkpoint + transforms + 20/3/2 phase-policy bindings (`configs/shared_phase_policy_20261027.json`), fresh dev + sealed (`ph018/019`) calibration, and golden-mock parity.
- **Provenance & storage rules:**
  - Preserve `TARGETID` joins and exact checkpoint/target provenance on every output; never overwrite a VAC artefact in place.
  - Keep large catalogues on `$SCRATCH` (`/pscratch/sd/d/dkololgi/graphweb_desi/catalogs/`), never inside `$HOME`/Git.
  - Note: the legacy low-z FastSpecFit files cover $0.01 \le z \le 0.06$ only and do not cover the full BGS VAC range.
  - Do not stack per-galaxy FMPE/NPE posteriors as population eigenvalue PDFs without importance reweighting or hierarchical SBI.

---

## 4. Next Steps & Pending Ideas

- **Next:** Verify v2 completion marker under `$SCRATCH/graphweb_desi/catalogs/loa_v2_62234872`, per-fold blind parity, all-row FITS readback, sampled draw summaries and paired cap/shell changes. No external distribution. P12-B is independent.
- **Pending Ideas:** Once the low-z VAC is frozen, extend mass/redshift-matched environmental closure tests (quenched fraction, colour, sSFR vs continuous $\lambda_1, \lambda_2, \lambda_3$) down to low-mass galaxies at $0.01 \le z < 0.15$.
