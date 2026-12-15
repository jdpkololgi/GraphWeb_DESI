# DESI Loa BGS_BRIGHT tidal environments — provisional v2

These are model inferences, not direct measurements. The summary covers
7,813,715 Loa galaxies at 0.01 <= Z < 0.55 in both Galactic caps.
7,749,237 have joint posterior draws. The target is the dimensionless
potential Hessian (T-Web) smoothed at 7 comoving Mpc/h, evaluated at each
galaxy's real-space position in training mocks. Inputs use redshift-space
tracers. The posterior incorporates the Abacus simulation prior (single
z=0.2 snapshot); it is not a prior-free likelihood.

## LOA_TWEB.fits — TWEB binary table, one row per galaxy

| Column | Meaning and use |
|---|---|
| TARGETID | DESI integer join key; never convert to float. |
| RA, DEC | Right ascension and declination in degrees for sky location. |
| Z | Observed spectroscopic redshift, dimensionless, for radial selections. |
| CAP | 0 southern, 1 northern Galactic cap; check footprint differences. |
| SUPPORTED | True where survey geometry supports inference. Filter on this first. |
| DIST_MPC | Survey-support boundary distance in comoving Mpc for edge checks; not observer distance. |
| QUALITY | Bit mask below; retain to identify limitations. |
| LAMBDA1_P05, LAMBDA1_P16, LAMBDA1_P50, LAMBDA1_P84, LAMBDA1_P95 | Smallest eigenvalue: marginal percentiles for location and uncertainty. |
| LAMBDA2_P05, LAMBDA2_P16, LAMBDA2_P50, LAMBDA2_P84, LAMBDA2_P95 | Intermediate eigenvalue: same marginal percentiles. |
| LAMBDA3_P05, LAMBDA3_P16, LAMBDA3_P50, LAMBDA3_P84, LAMBDA3_P95 | Largest eigenvalue: same marginal percentiles. |
| P_VOID, P_WALL, P_FILAMENT, P_CLUSTER | Fractions of draws with 0, 1, 2, 3 eigenvalues strictly above 0.2 respectively. Preserve ambiguous assignments. Cluster means T-Web knot, not confirmed halo membership. |
| WEB_CLASS | Most probable class, codes 0–3 in the order above. Ties choose lowest code. −1 if unsupported. |
| WEB_CONFIDENCE | Maximum class probability; not an independent accuracy estimate. |
| POST_ROW | Zero-based HDF5 index. −1 means no posterior; never index with −1. |

For each eigenvalue P50 is the median. [P16,P84] and [P05,P95] are central
equal-tailed 68% and 90% credible intervals. These are endpoints, not error
magnitudes or joint regions. No Gaussian assumption. Unsupported rows have
NaN percentiles and probabilities.

## LOA_TWEB_POSTERIORS.h5 — supported galaxies only

TARGETID is an int64 vector. EIGENVALUE_SAMPLES is float32 with shape
(7749237, 256, 3): galaxy, draw, ascending eigenvalue. Keep each triplet
together. Matching draw numbers across galaxies are NOT spatially coherent
realisations. Do not stack posteriors as a population distribution without
accounting for the simulation prior and selection.

```python
from astropy.io import fits
import h5py
import numpy as np

with fits.open("LOA_TWEB.fits", memmap=True) as f, h5py.File("LOA_TWEB_POSTERIORS.h5") as h:
    tab = f["TWEB"].data
    row = tab[np.flatnonzero(tab["SUPPORTED"])[0]]
    i = int(row["POST_ROW"])
    assert i >= 0 and h["TARGETID"][i] == row["TARGETID"]
    draws = h["EIGENVALUE_SAMPLES"][i]
    print(np.quantile(draws, [.05, .16, .50, .84, .95], axis=0))
    print(np.bincount((draws > .2).sum(axis=1), minlength=4) / 256)
```

## Quality and limitations

Use (QUALITY & bit) != 0; bits combine. Do not require QUALITY == 0.
1: unsupported. 2: Z >= 0.45, coherent offset around −0.02 on one blind
mock; not a measured correction for Loa. 32: provisional, strict posterior
rank calibration failed on both blind mocks. 64: Z >= 0.35, selection-transfer
caution. On development mocks, tracer thinning shifted inferred tides and
reduced coverage even with corrected expected counts. Nominal intervals
do not guarantee frequentist coverage on Loa.

manifest.json records provenance, counts, calibration and flags.
Run `sha256sum -c SHA256SUMS` here to verify files. Scratch is temporary.
Access does not imply redistribution permission.
