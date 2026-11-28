"""Common Loa/Abacus photometric alignment and 3-factor fixed-parent decomposition.

Read-only diagnostic across the full CFM redshift range 0.01 <= z < 0.55 on the
exact shared random-supported NSIDE=256 cap/PHOTSYS pixels (SGC/S, NGC/S, NGC/N)
matching INPUT_CHECK.json.

Separates:
  Part A: Direct empirical Loa FastSpecFit K-correction & colour-map audit
          against v0.1 (GAMA/SDSS) and v1 (jmext_kcorr), splitting the z=0.1
          passband/zero-point offset (E(0.1)=0) from redshift slope/curvature.
  Part B: Volume-complete intrinsic luminosity function Phi(0.1M_r | z, PHOTSYS)
          and conditional rest-frame colour p(0.1(g-r) | M_r, z, PHOTSYS) under
          a common Loa FastSpecFit convention (both observer-inverted and
          z~0.1-anchored rest-frame views).
  Part C: Fixed-parent 4-rung counterfactual on exposed ph000 raw v0.1 and v1
          parents (all rows down to delivered parent limit r<20.2), testing
          which galaxies cross identical PHOTSYS flux limits (19.50 S / 19.54 N
          and uniform 19.50 control) with explicit parent-truncation audits and
          reverse-order K x colour interaction check.

Guardrails:
  - Read-only CFS inputs; never modifies Loa, CFM evaluation, or mocks.
  - Restricted strictly to exposed ph000 raw parents and ph006 random-0 mask;
    sealed phases (ph001, ph014--ph019) are rejected unconditionally.
  - Requires SLURM_JOB_ID for full CFS execution unless --allow-login is given.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

import healpy as hp
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import RegularGridInterpolator

REPO_ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
V1_SOURCE_ROOT = REPO_ROOT / "docs/evidence/p12a_canonical_v1_replay_20260928/source"
if str(V1_SOURCE_ROOT) not in sys.path:
    sys.path.insert(0, str(V1_SOURCE_ROOT))

# Canonical read-only CFS inputs (pinned to match INPUT_CHECK.json & loa_rest_colour_20261016)
LOA_FULL = Path(
    "/global/cfs/cdirs/desi/survey/catalogs/DA2/LSS/loa-v1/LSScats/v2.1/"
    "BGS_BRIGHT_full_HPmapcut.dat.fits"
)
LOA_RAN0 = Path(
    "/global/cfs/cdirs/desi/survey/catalogs/DA2/LSS/loa-v1/LSScats/v2.1/"
    "BGS_BRIGHT_0_full_HPmapcut.ran.fits"
)
MOCK_RAN0 = Path(
    "/global/cfs/cdirs/desi/survey/catalogs/DA2/mocks/SecondGenMocks/"
    "AbacusSummitBGS_v2/altmtl6/kibo-v1/mock6/LSScats/"
    "BGS_BRIGHT_0_full_HPmapcut.ran.fits"
)
FSF_DIR = Path("/global/cfs/cdirs/desi/vac/dr2/fastspecfit/loa/v1.0/catalogs")
ABACUS_RAW_BASE = Path(
    "/global/cfs/cdirs/desi/cosmosim/SecondGenMocks/AbacusSummit/CutSky/BGS"
)

ALLOWED_RAW_PHASES = ("ph000",)
FORBIDDEN_PHASES = ("ph001", "ph014", "ph015", "ph016", "ph017", "ph018", "ph019")

NSIDE = 256
SHELL_EDGES = np.array([0.01, 0.15, 0.25, 0.35, 0.45, 0.55], dtype=np.float64)
FINE_Z_EDGES = np.round(np.arange(0.01, 0.5501, 0.01), 4)
SURFACE_Z_EDGES = np.round(np.arange(0.01, 0.5501, 0.02), 4)  # 27 bins
SURFACE_C_REST_EDGES = np.round(np.arange(-0.20, 1.5001, 0.05), 4)  # 34 bins
SURFACE_C_OBS_EDGES = np.round(np.arange(-0.20, 2.5001, 0.05), 4)  # 54 bins
LF_M_EDGES = np.round(np.arange(-24.50, -16.999, 0.25), 4)  # Moore+2026 0.25-mag spacing
LF_CUM_LIMITS = np.array([-19.5, -20.5, -21.0, -21.5, -22.0, -22.5, -23.0], dtype=np.float64)
COLOR_MAP_M_EDGES = np.array([-26.0, -22.5, -22.0, -21.5, -21.0, -20.0, -14.0], dtype=np.float64)

# AbacusSummit c000 flat LCDM (h=1 distance modulus; matches realised_parent_lf & replay_v1_photometry)
C000_OMEGA_M = (0.02237 + 0.1200 + 0.00064420) / (0.6736 ** 2)
C_LIGHT_KMS = 299792.458
DOMAIN_ORDER = ("SGC/N", "SGC/S", "NGC/N", "NGC/S")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def file_stat(path: Path) -> list[int]:
    s = Path(path).stat()
    return [int(s.st_size), int(s.st_mtime_ns)]


def atomic_json(path: Path, payload: dict) -> None:
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, allow_nan=True) + "\n")
    tmp.replace(path)


def assert_allowed_phase(phase: str) -> None:
    if phase in FORBIDDEN_PHASES or phase not in ALLOWED_RAW_PHASES:
        raise PermissionError(
            f"Phase {phase!r} is not authorized; only exposed {ALLOWED_RAW_PHASES} allowed."
        )


def galactic_cap(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    """Return 1 for NGC and 0 for SGC (matches p3br_build_random_response.py)."""
    ra = np.deg2rad(np.asarray(ra_deg, dtype=np.float64))
    dec = np.deg2rad(np.asarray(dec_deg, dtype=np.float64))
    cosdec = np.cos(dec)
    gz = (
        -0.8676661490190047 * cosdec * np.cos(ra)
        - 0.1980763734312015 * cosdec * np.sin(ra)
        + 0.4559837761750669 * np.sin(dec)
    )
    return (gz > 0.0).astype(np.uint8)


def photsys_code_from_str(value: np.ndarray) -> np.ndarray:
    """Return 0 for N, 1 for S (matches p3br_build_random_response.py)."""
    arr = np.asarray(value)
    if arr.dtype.kind == "S":
        north = arr == b"N"
        south = arr == b"S"
    else:
        s = np.char.strip(arr.astype("U4"))
        north = s == "N"
        south = s == "S"
    if not np.all(north | south):
        raise ValueError("Unexpected PHOTSYS code outside {'N', 'S'}")
    return south.astype(np.uint8)


def mock_photsys_code(cap: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    """Assign DESI PHOTSYS for raw Abacus parents: N iff NGC (cap==1) & DEC>32.375, else S.

    Returns 0 for N, 1 for S (matching photsys_code_from_str and DOMAIN_ORDER).
    Avoids leaking SGC DEC>32.375 galaxies into PHOTSYS=N.
    """
    is_north = (np.asarray(cap) == 1) & (np.asarray(dec_deg, dtype=np.float64) > 32.375)
    return (~is_north).astype(np.uint8)


class FlatLCDMDistance:
    """Fast tabulated comoving distance (Mpc/h) and h=1 distance modulus."""

    def __init__(self, omega_m: float = C000_OMEGA_M, z_max: float = 1.0, n_grid: int = 100001):
        self.omega_m = float(omega_m)
        self.z_grid = np.linspace(0.0, z_max, n_grid)
        ez = np.sqrt(self.omega_m * (1.0 + self.z_grid) ** 3 + (1.0 - self.omega_m))
        self.chi_grid = cumulative_trapezoid(C_LIGHT_KMS / 100.0 / ez, self.z_grid, initial=0.0)

    def comoving_distance(self, z: np.ndarray) -> np.ndarray:
        return np.interp(np.asarray(z, dtype=np.float64), self.z_grid, self.chi_grid)

    def distance_modulus_h1(self, z: np.ndarray) -> np.ndarray:
        z_arr = np.asarray(z, dtype=np.float64)
        dl = np.maximum((1.0 + z_arr) * self.comoving_distance(z_arr), 1e-20)
        return 5.0 * np.log10(dl) + 25.0

    def shell_volumes_mpch3(self, omega_sr: float, z_edges: np.ndarray) -> np.ndarray:
        chi = self.comoving_distance(z_edges)
        return float(omega_sr) * np.diff(chi ** 3) / 3.0


def weighted_quantile(values: np.ndarray, weights: np.ndarray, quantiles: np.ndarray) -> np.ndarray:
    """Exact linear-interpolated weighted quantiles for finite nonnegative weights."""
    v = np.asarray(values, dtype=np.float64)
    w = np.asarray(weights, dtype=np.float64)
    q = np.asarray(quantiles, dtype=np.float64)
    ok = np.isfinite(v) & np.isfinite(w) & (w > 0)
    if not np.any(ok):
        return np.full(q.shape, np.nan, dtype=np.float64)
    v = v[ok]
    w = w[ok]
    order = np.argsort(v)
    v = v[order]
    w = w[order]
    cdf = np.cumsum(w) - 0.5 * w
    cdf /= np.sum(w)
    return np.interp(q, cdf, v)


def fill_2d_nearest(grid: np.ndarray) -> np.ndarray:
    """Fill NaN entries in a 2D lookup table from the nearest finite cell (Euclidean index)."""
    arr = np.asarray(grid, dtype=np.float64).copy()
    valid = np.isfinite(arr)
    if np.all(valid):
        return arr
    if not np.any(valid):
        raise ValueError("Cannot fill 2D surface with zero valid cells")
    iy, ix = np.indices(arr.shape)
    vy, vx = iy[valid], ix[valid]
    vv = arr[valid]
    my, mx = iy[~valid], ix[~valid]
    # Small grids (~27 x 54), so exact pairwise distance is instantaneous
    dy = my[:, None] - vy[None, :]
    dx = mx[:, None] - vx[None, :]
    nearest = np.argmin(dy * dy + dx * dx, axis=1)
    arr[~valid] = vv[nearest]
    return arr


class EmpiricalSurface2D:
    """2D binned empirical median + scatter surface with safe interpolation and support audit."""

    def __init__(
        self,
        z_edges: np.ndarray,
        c_edges: np.ndarray,
        median: np.ndarray,
        sigma: np.ndarray,
        counts: np.ndarray,
        min_count: int = 15,
    ):
        self.z_edges = np.asarray(z_edges, dtype=np.float64)
        self.c_edges = np.asarray(c_edges, dtype=np.float64)
        self.z_cen = 0.5 * (self.z_edges[:-1] + self.z_edges[1:])
        self.c_cen = 0.5 * (self.c_edges[:-1] + self.c_edges[1:])
        self.counts = np.asarray(counts, dtype=np.int64)
        self.valid = (self.counts >= min_count) & np.isfinite(median)
        self.raw_median = np.where(self.valid, median, np.nan)
        self.raw_sigma = np.where(self.valid & np.isfinite(sigma), sigma, np.nan)
        self.filled_median = fill_2d_nearest(self.raw_median)
        self.filled_sigma = fill_2d_nearest(
            np.where(np.isfinite(self.raw_sigma), self.raw_sigma, 0.0)
        )
        self._interp_med = RegularGridInterpolator(
            (self.z_cen, self.c_cen), self.filled_median, bounds_error=False, fill_value=None
        )
        self._interp_sig = RegularGridInterpolator(
            (self.z_cen, self.c_cen), self.filled_sigma, bounds_error=False, fill_value=None
        )

    @classmethod
    def fit(
        cls,
        z: np.ndarray,
        c: np.ndarray,
        y: np.ndarray,
        w: np.ndarray,
        z_edges: np.ndarray,
        c_edges: np.ndarray,
        min_count: int = 15,
    ) -> "EmpiricalSurface2D":
        nz, nc = len(z_edges) - 1, len(c_edges) - 1
        med = np.full((nz, nc), np.nan, dtype=np.float64)
        sig = np.full((nz, nc), np.nan, dtype=np.float64)
        cnt = np.zeros((nz, nc), dtype=np.int64)
        iz = np.digitize(z, z_edges) - 1
        ic = np.digitize(c, c_edges) - 1
        inb = (iz >= 0) & (iz < nz) & (ic >= 0) & (ic < nc) & np.isfinite(y) & np.isfinite(w) & (w > 0)
        iz = iz[inb]
        ic = ic[inb]
        yy = np.asarray(y, dtype=np.float64)[inb]
        ww = np.asarray(w, dtype=np.float64)[inb]
        flat = iz * nc + ic
        order = np.argsort(flat)
        flat = flat[order]
        yy = yy[order]
        ww = ww[order]
        uniq, starts, sizes = np.unique(flat, return_index=True, return_counts=True)
        for u, s, sz in zip(uniq, starts, sizes):
            i, j = divmod(int(u), nc)
            cnt[i, j] = int(sz)
            if sz >= min_count:
                q25, q50, q75 = weighted_quantile(yy[s : s + sz], ww[s : s + sz], np.array([0.25, 0.5, 0.75]))
                med[i, j] = q50
                sig[i, j] = max((q75 - q25) / 1.3489795, 0.0)
        return cls(z_edges, c_edges, med, sig, cnt, min_count=min_count)

    def in_support(self, z: np.ndarray, c: np.ndarray) -> np.ndarray:
        iz = np.digitize(z, self.z_edges) - 1
        ic = np.digitize(c, self.c_edges) - 1
        inb = (iz >= 0) & (iz < len(self.z_cen)) & (ic >= 0) & (ic < len(self.c_cen))
        out = np.zeros(len(z), dtype=bool)
        out[inb] = self.valid[iz[inb], ic[inb]]
        return out

    def eval(self, z: np.ndarray, c: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        zc = np.clip(np.asarray(z, dtype=np.float64), self.z_cen[0], self.z_cen[-1])
        cc = np.clip(np.asarray(c, dtype=np.float64), self.c_cen[0], self.c_cen[-1])
        pts = np.column_stack([zc, cc])
        return self._interp_med(pts), self._interp_sig(pts), self.in_support(z, c)


def quantile_map_colour(
    mock_z: np.ndarray,
    mock_m: np.ndarray,
    mock_c: np.ndarray,
    loa_z: np.ndarray,
    loa_m: np.ndarray,
    loa_c: np.ndarray,
    loa_w: np.ndarray,
    z_edges: np.ndarray,
    m_edges: np.ndarray,
    *,
    loa_z_window: tuple[float, float] | None = None,
    min_cell: int = 30,
) -> tuple[np.ndarray, dict]:
    """Map mock rest-frame colour to Loa's conditional distribution p_Loa(c | z, M).

    If loa_z_window is provided (e.g., (0.15, 0.35)), draws Loa reference colours
    from that volume-complete redshift window binned only by M, avoiding high-z
    flux-selection colour bias as an explicit non-circular control.
    """
    mapped = np.asarray(mock_c, dtype=np.float64).copy()
    q_grid = np.linspace(0.005, 0.995, 199)
    n_mapped = 0
    n_fallback = 0
    nz = len(z_edges) - 1
    nm = len(m_edges) - 1

    # Precompute M-only Loa quantiles (for fallback or fixed-window control)
    loa_m_only_q: dict[int, np.ndarray] = {}
    if loa_z_window is not None:
        win = (loa_z >= loa_z_window[0]) & (loa_z < loa_z_window[1])
    else:
        win = np.ones(len(loa_z), dtype=bool)
    for jm in range(nm):
        sel_l = win & (loa_m >= m_edges[jm]) & (loa_m < m_edges[jm + 1])
        if np.count_nonzero(sel_l) >= min_cell:
            loa_m_only_q[jm] = weighted_quantile(loa_c[sel_l], loa_w[sel_l], q_grid)

    for jz in range(nz):
        for jm in range(nm):
            sel_m = (
                (mock_z >= z_edges[jz])
                & (mock_z < z_edges[jz + 1])
                & (mock_m >= m_edges[jm])
                & (mock_m < m_edges[jm + 1])
                & np.isfinite(mock_c)
            )
            nm_cell = int(np.count_nonzero(sel_m))
            if nm_cell == 0:
                continue
            target_q = None
            if loa_z_window is None:
                sel_l = (
                    (loa_z >= z_edges[jz])
                    & (loa_z < z_edges[jz + 1])
                    & (loa_m >= m_edges[jm])
                    & (loa_m < m_edges[jm + 1])
                )
                if np.count_nonzero(sel_l) >= min_cell:
                    target_q = weighted_quantile(loa_c[sel_l], loa_w[sel_l], q_grid)
            if target_q is None and jm in loa_m_only_q:
                target_q = loa_m_only_q[jm]
                n_fallback += nm_cell
            if target_q is None:
                n_fallback += nm_cell
                continue
            # Empirical rank transform within the mock (z, M) cell -> Loa quantile
            vals = mock_c[sel_m]
            order = np.argsort(vals)
            ranks = np.empty(nm_cell, dtype=np.float64)
            ranks[order] = (np.arange(nm_cell, dtype=np.float64) + 0.5) / nm_cell
            mapped[sel_m] = np.interp(ranks, q_grid, target_q)
            n_mapped += nm_cell

    return mapped, {
        "total_rows": int(len(mock_c)),
        "mapped_rows": int(n_mapped),
        "fallback_or_unmapped_rows": int(n_fallback),
        "loa_z_window": list(loa_z_window) if loa_z_window is not None else None,
    }


def evaluate_mock_k_and_c(
    version: str, z: np.ndarray, c_rest: np.ndarray, photsys_str: str
) -> tuple[np.ndarray, np.ndarray, float]:
    """Return (K_r, C_obs, Q_mock) for the fingerprinted v0.1 or v1 recipe."""
    z_arr = np.asarray(z, dtype=np.float64)
    c_arr = np.asarray(c_rest, dtype=np.float64)
    if version == "v0.1":
        from photometry_recipe_fingerprint import k as k_gama

        kr = k_gama(z_arr, c_arr, "r", cubic=True, extend=True)
        kg = k_gama(z_arr, c_arr, "g", cubic=True, extend=True)
        return kr, c_arr + kg - kr, 0.80
    if version == "v1":
        from hodpy.k_correction import DESI_KCorrection, DESI_KCorrection_color

        k_obj = DESI_KCorrection("r", photsys_str)
        kc_obj = DESI_KCorrection_color(photsys_str)
        kr = k_obj.k(z_arr, c_arr)
        c_obs = kc_obj.observer_frame_colour(z_arr, np.clip(c_arr, -3.9, 3.9))
        return kr, c_obs, 0.67
    raise ValueError(f"Unknown Abacus parent version {version!r}")


def run_fixed_parent_counterfactual(
    version: str,
    photsys_str: str,
    z: np.ndarray,
    r_app: np.ndarray,
    m_abs: np.ndarray,
    c_rest: np.ndarray,
    c_obs: np.ndarray,
    k_loa_surf: EmpiricalSurface2D,
    c_loa_surf: EmpiricalSurface2D,
    loa_z: np.ndarray,
    loa_m: np.ndarray,
    loa_c: np.ndarray,
    loa_w: np.ndarray,
    r_limit: float,
    stride_weight: float = 1.0,
    seed: int = 20261123,
) -> dict:
    """Execute the 4-rung + reverse-order fixed-parent counterfactual on one (version, PHOTSYS).

    All delivered parent rows (including r_app >= 19.5 up to the ~20.2 floor) are eligible,
    and near-floor truncation (r_app >= 19.9 and >= 20.1) is audited on every rung.
    """
    z = np.asarray(z, dtype=np.float64)
    r_app = np.asarray(r_app, dtype=np.float64)
    m_abs = np.asarray(m_abs, dtype=np.float64)
    c_rest = np.asarray(c_rest, dtype=np.float64)
    c_obs = np.asarray(c_obs, dtype=np.float64)

    k_mock, _, q_mock = evaluate_mock_k_and_c(version, z, c_rest, photsys_str)
    k_mock_z01, _, _ = evaluate_mock_k_and_c(version, np.full_like(z, 0.1), c_rest, photsys_str)

    k_loa, sig_k, in_sup_k = k_loa_surf.eval(z, c_rest)
    k_loa_z01, _, _ = k_loa_surf.eval(np.full_like(z, 0.1), c_rest)
    c_obs_loa_from_mock_c, _, _ = c_loa_surf.eval(z, c_rest)

    # Non-E-corrected mock absolute magnitude at redshift z (matches FastSpecFit ABSMAG01_SDSS_R)
    m_evolved = m_abs - q_mock * (z - 0.1)

    # Quantile-map rest colour to Loa (full z-dependent & non-circular 0.15-0.35 control)
    c_mapped, map_meta = quantile_map_colour(
        z, m_evolved, c_rest, loa_z, loa_m, loa_c, loa_w, SHELL_EDGES, COLOR_MAP_M_EDGES
    )
    c_mapped_fixedz, map_fixedz_meta = quantile_map_colour(
        z,
        m_evolved,
        c_rest,
        loa_z,
        loa_m,
        loa_c,
        loa_w,
        SHELL_EDGES,
        COLOR_MAP_M_EDGES,
        loa_z_window=(0.15, 0.35),
    )

    k_loa_c_mapped, sig_k_mapped, in_sup_mapped = k_loa_surf.eval(z, c_mapped)
    k_loa_c_mapped_z01, _, _ = k_loa_surf.eval(np.full_like(z, 0.1), c_mapped)
    k_loa_c_fixedz, _, _ = k_loa_surf.eval(z, c_mapped_fixedz)
    k_mock_c_mapped, c_obs_mock_c_mapped, _ = evaluate_mock_k_and_c(version, z, c_mapped, photsys_str)
    c_obs_loa_mapped, _, _ = c_loa_surf.eval(z, c_mapped)

    rng = np.random.default_rng(seed)
    k_scatter = rng.normal(0.0, np.clip(sig_k, 0.0, 0.25))

    # Delta_r applied to stored R_MAG_APP holds (M_abs, DM, Q) strictly fixed on each row.
    # Rung 1c cancels any constant z=0.1 zero-point convention difference between stored M and ABSMAG01.
    delta_k_z01 = k_loa_z01 - k_mock_z01
    delta_k_shape = (k_loa - k_loa_z01) - (k_mock - k_mock_z01)
    rungs = {
        "rung0_native": (r_app, c_obs, np.ones(len(z), dtype=bool)),
        "rung1a_zeropoint_z01": (r_app + delta_k_z01, c_obs, in_sup_k),
        "rung1c_K_shape_z01_anchored": (r_app + delta_k_shape, c_obs_loa_from_mock_c, in_sup_k),
        "rung1b_full_K_loa": (r_app + (k_loa - k_mock), c_obs_loa_from_mock_c, in_sup_k),
        "rung1b_full_K_loa_with_scatter": (
            r_app + (k_loa + k_scatter - k_mock),
            c_obs_loa_from_mock_c,
            in_sup_k,
        ),
        "rung2_K_and_colour_loa": (
            r_app + (k_loa_c_mapped - k_mock),
            c_obs_loa_mapped,
            in_sup_mapped,
        ),
        "rung2_shape_and_colour_z01_anchored": (
            r_app + ((k_loa_c_mapped - k_loa_c_mapped_z01) - (k_mock - k_mock_z01)),
            c_obs_loa_mapped,
            in_sup_mapped,
        ),
        "rung2_control_fixedz015_035_colour": (
            r_app + (k_loa_c_fixedz - k_mock),
            c_loa_surf.eval(z, c_mapped_fixedz)[0],
            in_sup_mapped,
        ),
        "reverse1_colour_only_native_K": (
            r_app + (k_mock_c_mapped - k_mock),
            c_obs_mock_c_mapped,
            in_sup_mapped,
        ),
    }

    summary = {}
    for name, (r_pred, c_pred, sup_mask) in rungs.items():
        keep = (r_pred >= 12.0) & (r_pred < r_limit) & np.isfinite(r_pred) & np.isfinite(c_pred)
        shell_counts = np.histogram(z[keep], SHELL_EDGES)[0].astype(np.float64) * stride_weight
        fine_counts = np.histogram(z[keep], FINE_Z_EDGES)[0].astype(np.float64) * stride_weight
        shell_stats = []
        for j in range(len(SHELL_EDGES) - 1):
            s = keep & (z >= SHELL_EDGES[j]) & (z < SHELL_EDGES[j + 1])
            n_sel = int(np.count_nonzero(s))
            if n_sel == 0:
                shell_stats.append(
                    {
                        "z": [float(SHELL_EDGES[j]), float(SHELL_EDGES[j + 1])],
                        "sample_n": 0,
                        "est_count": 0.0,
                        "r_mean": None,
                        "gr_obs_median": None,
                        "frac_stored_r_ge_19p9": None,
                        "frac_stored_r_ge_20p1": None,
                        "max_stored_r": None,
                        "frac_in_k_support": None,
                    }
                )
            else:
                shell_stats.append(
                    {
                        "z": [float(SHELL_EDGES[j]), float(SHELL_EDGES[j + 1])],
                        "sample_n": n_sel,
                        "est_count": float(n_sel * stride_weight),
                        "r_mean": float(np.mean(r_pred[s])),
                        "gr_obs_median": float(np.median(c_pred[s])),
                        "frac_stored_r_ge_19p9": float(np.mean(r_app[s] >= 19.9)),
                        "frac_stored_r_ge_20p1": float(np.mean(r_app[s] >= 20.1)),
                        "max_stored_r": float(np.max(r_app[s])),
                        "frac_in_k_support": float(np.mean(sup_mask[s])),
                    }
                )
        summary[name] = {
            "shell_counts": shell_counts.tolist(),
            "fine_counts": fine_counts.tolist(),
            "shells": shell_stats,
        }

    return {
        "version": version,
        "photsys": photsys_str,
        "r_limit": float(r_limit),
        "colour_map_meta": map_meta,
        "colour_map_fixedz_meta": map_fixedz_meta,
        "rungs": summary,
    }


def compute_lf_and_colour_census(
    z: np.ndarray,
    m_val: np.ndarray,
    c_rest: np.ndarray,
    w: np.ndarray,
    r_app: np.ndarray,
    shell_volumes: np.ndarray,
    r_limit: float,
    k_loa_surf: EmpiricalSurface2D,
    dist: FlatLCDMDistance,
    c95_by_shell: np.ndarray,
) -> dict:
    """Compute comoving LF (differential 0.25-mag & cumulative) and rest colour per shell."""
    shells = []
    for j in range(len(SHELL_EDGES) - 1):
        zlo, zhi = float(SHELL_EDGES[j]), float(SHELL_EDGES[j + 1])
        vol = float(shell_volumes[j])
        sel = (z >= zlo) & (z < zhi) & np.isfinite(m_val) & np.isfinite(w) & (w > 0)
        # Conservative volume-complete boundary at zhi for 95th-percentile red colour
        k_red, _, _ = k_loa_surf.eval(np.array([zhi]), np.array([float(c95_by_shell[j])]))
        m_comp = float(r_limit - dist.distance_modulus_h1(np.array([zhi]))[0] - k_red[0] - 0.10)

        diff_counts = np.histogram(m_val[sel], LF_M_EDGES, weights=w[sel])[0]
        diff_phi = diff_counts / (vol * np.diff(LF_M_EDGES))
        cum_phi = []
        cum_n = []
        cum_max_r = []
        cum_red_frac = []
        cum_gr_q = []
        for mcut in LF_CUM_LIMITS:
            take = sel & (m_val < mcut)
            wtot = float(np.sum(w[take]))
            cum_n.append(wtot)
            cum_phi.append(wtot / vol)
            if np.any(take):
                cum_max_r.append(float(np.max(r_app[take])))
                red = take & np.isfinite(c_rest) & (c_rest >= 0.75)
                valid_c = take & np.isfinite(c_rest)
                w_vc = float(np.sum(w[valid_c]))
                cum_red_frac.append(float(np.sum(w[red]) / w_vc) if w_vc > 0 else None)
                q = weighted_quantile(c_rest[valid_c], w[valid_c], np.array([0.16, 0.50, 0.84]))
                cum_gr_q.append([float(x) if np.isfinite(x) else None for x in q])
            else:
                cum_max_r.append(None)
                cum_red_frac.append(None)
                cum_gr_q.append([None, None, None])

        shells.append(
            {
                "z": [zlo, zhi],
                "volume_mpch3": vol,
                "m_complete_red95": m_comp,
                "diff_phi_h3_mpc3_mag": diff_phi.tolist(),
                "cum_limits": LF_CUM_LIMITS.tolist(),
                "cum_weighted_counts": cum_n,
                "cum_phi_h3_mpc3": cum_phi,
                "cum_max_r_app": cum_max_r,
                "cum_red_frac_ge075": cum_red_frac,
                "cum_gr_rest_q16_50_84": cum_gr_q,
            }
        )
    return {"m_edges": LF_M_EDGES.tolist(), "shells": shells}


def build_common_random_mask(loa_ran: Path, mock_ran: Path, chunk_rows: int = 2_000_000) -> tuple[np.ndarray, dict]:
    """Reproduce INPUT_CHECK.json shared NSIDE=256 cap/PHOTSYS random-supported mask."""
    import fitsio

    npix = hp.nside2npix(NSIDE)
    maps = {}
    audits = {}
    for name, path in (("loa", loa_ran), ("mock", mock_ran)):
        arr = np.zeros((4, npix), dtype=np.int64)
        before = file_stat(path)
        with fitsio.FITS(str(path)) as f:
            hdu = f[1]
            nrows = int(hdu.get_nrows())
            for start in range(0, nrows, chunk_rows):
                stop = min(start + chunk_rows, nrows)
                b = hdu.read_slice(start, stop)
                good = np.asarray(b["GOODHARDLOC"], dtype=bool)
                if not good.any():
                    continue
                ra = np.asarray(b["RA"][good], dtype=np.float64)
                dec = np.asarray(b["DEC"][good], dtype=np.float64)
                pix = hp.ang2pix(NSIDE, ra, dec, lonlat=True, nest=False)
                cap = galactic_cap(ra, dec).astype(np.int64)
                phot = photsys_code_from_str(b["PHOTSYS"][good]).astype(np.int64)
                dom = cap * 2 + phot
                arr += np.bincount(dom * npix + pix, minlength=4 * npix).reshape(4, npix)
        assert before == file_stat(path), f"Source mutated during read: {path}"
        maps[name] = arr
        audits[name] = {"path": str(path), "stat": before, "pixels_occupied": (arr > 0).sum(1).tolist()}
    common = (maps["loa"] > 0) & (maps["mock"] > 0)
    audits["common_pixels"] = common.sum(1).tolist()
    audits["domain_order"] = list(DOMAIN_ORDER)
    return common, audits


def load_loa_with_fastspecfit(
    loa_path: Path,
    fsf_dir: Path,
    common_mask: np.ndarray,
    dist: FlatLCDMDistance,
    chunk_rows: int = 250_000,
) -> tuple[dict[str, np.ndarray], dict]:
    """Read Loa v2.1 full BGS_BRIGHT (0.01<=z<0.55) on common sky and join FastSpecFit v1.0."""
    import fitsio

    before_loa = file_stat(loa_path)
    cols = [
        "TARGETID",
        "RA",
        "DEC",
        "Z_not4clus",
        "ZWARN",
        "DELTACHI2",
        "SPECTYPE",
        "BGS_TARGET",
        "PHOTSYS",
        "FLUX_G",
        "FLUX_R",
        "MW_TRANSMISSION_G",
        "MW_TRANSMISSION_R",
        "FRACZ_TILELOCID",
        "FRAC_TLOBS_TILES",
        "WEIGHT_ZFAIL",
    ]
    parts = {k: [] for k in ("tid", "ra", "dec", "z", "r", "gr_obs", "cap", "phot", "dom", "w_assign", "w_zfail", "dchi2")}
    total_loa_selected = 0
    invalid_phot = 0
    with fitsio.FITS(str(loa_path)) as f:
        hdu = f[1]
        nrows = int(hdu.get_nrows())
        for start in range(0, nrows, chunk_rows):
            stop = min(start + chunk_rows, nrows)
            b = hdu.read(rows=np.arange(start, stop), columns=cols)
            z = np.asarray(b["Z_not4clus"], dtype=np.float64)
            ok = (
                np.isfinite(z)
                & (z >= SHELL_EDGES[0])
                & (z < SHELL_EDGES[-1])
                & (b["ZWARN"] == 0)
                & ((b["BGS_TARGET"] & 2) != 0)
                & (b["DELTACHI2"] >= 25.0)
                & (np.char.strip(b["SPECTYPE"].astype("U")) == "GALAXY")
            )
            if not np.any(ok):
                continue
            b = b[ok]
            z = z[ok]
            ra = np.asarray(b["RA"], dtype=np.float64)
            dec = np.asarray(b["DEC"], dtype=np.float64)
            cap = galactic_cap(ra, dec)
            phot = photsys_code_from_str(b["PHOTSYS"])
            dom = cap.astype(np.int64) * 2 + phot.astype(np.int64)
            pix = hp.ang2pix(NSIDE, ra, dec, lonlat=True, nest=False)
            in_mask = common_mask[dom, pix]
            if not np.any(in_mask):
                continue
            b = b[in_mask]
            z = z[in_mask]
            ra = ra[in_mask]
            dec = dec[in_mask]
            cap = cap[in_mask]
            phot = phot[in_mask]
            dom = dom[in_mask]
            total_loa_selected += len(z)

            # Original Loa LSS FLUX is NOT MW-corrected (FASTSPECFIT_FLUX_CONVENTION.json)
            fg = np.asarray(b["FLUX_G"], dtype=np.float64) / np.asarray(b["MW_TRANSMISSION_G"], dtype=np.float64)
            fr = np.asarray(b["FLUX_R"], dtype=np.float64) / np.asarray(b["MW_TRANSMISSION_R"], dtype=np.float64)
            a_comp = np.asarray(b["FRACZ_TILELOCID"], dtype=np.float64)
            b_comp = np.asarray(b["FRAC_TLOBS_TILES"], dtype=np.float64)
            wz = np.asarray(b["WEIGHT_ZFAIL"], dtype=np.float64)
            valid = (
                np.isfinite(fg) & (fg > 0)
                & np.isfinite(fr) & (fr > 0)
                & np.isfinite(a_comp) & (a_comp > 0) & (a_comp <= 1.0)
                & np.isfinite(b_comp) & (b_comp > 0) & (b_comp <= 1.0)
                & np.isfinite(wz) & (wz > 0)
            )
            invalid_phot += int(np.count_nonzero(~valid))
            if not np.any(valid):
                continue
            r_mag = 22.5 - 2.5 * np.log10(fr[valid])
            gr_mag = -2.5 * np.log10(fg[valid] / fr[valid])
            parts["tid"].append(np.asarray(b["TARGETID"][valid], dtype=np.int64))
            parts["ra"].append(ra[valid])
            parts["dec"].append(dec[valid])
            parts["z"].append(z[valid])
            parts["r"].append(r_mag)
            parts["gr_obs"].append(gr_mag)
            parts["cap"].append(cap[valid].astype(np.uint8))
            parts["phot"].append(phot[valid].astype(np.uint8))
            parts["dom"].append(dom[valid].astype(np.uint8))
            parts["w_assign"].append(1.0 / (a_comp[valid] * b_comp[valid]))
            parts["w_zfail"].append(wz[valid] / (a_comp[valid] * b_comp[valid]))
            parts["dchi2"].append(np.asarray(b["DELTACHI2"][valid], dtype=np.float64))
    assert before_loa == file_stat(loa_path), "Loa catalogue stat changed during read"

    loa = {k: np.concatenate(v) for k, v in parts.items()}
    order = np.argsort(loa["tid"])
    loa = {k: v[order] for k, v in loa.items()}
    ids = loa["tid"]
    assert np.all(np.diff(ids) > 0), "Duplicate TARGETID in Loa selection"
    n = len(ids)

    # Join FastSpecFit v1.0 main-bright (12 nside=1 shards)
    fsf_files = sorted(fsf_dir.glob("fastspec-loa-main-bright-nside1-hp*.fits"))
    if len(fsf_files) != 12:
        raise FileNotFoundError(f"Expected 12 FastSpecFit shards in {fsf_dir}, found {len(fsf_files)}")

    nmatch = np.zeros(n, dtype=np.int16)
    absmag_g = np.full(n, np.nan, dtype=np.float64)
    absmag_r = np.full(n, np.nan, dtype=np.float64)
    kcorr_r_fsf = np.full(n, np.nan, dtype=np.float64)
    fsf_valid = np.zeros(n, dtype=bool)
    fsf_audit = []
    specphot_cols_seen = None

    for path in fsf_files:
        before_f = file_stat(path)
        matched_here = 0
        with fitsio.FITS(str(path)) as f:
            meta_hdu = f["METADATA"]
            spec_hdu = f["SPECPHOT"]
            assert meta_hdu.get_nrows() == spec_hdu.get_nrows()
            if specphot_cols_seen is None:
                specphot_cols_seen = list(spec_hdu.get_colnames())
            has_kcorr01 = "KCORR01_SDSS_R" in specphot_cols_seen
            scols = [
                "TARGETID",
                "ABSMAG01_SDSS_G",
                "ABSMAG01_SDSS_R",
                "ABSMAG01_IVAR_SDSS_G",
                "ABSMAG01_IVAR_SDSS_R",
                "RCHI2_CONT",
            ] + (["KCORR01_SDSS_R"] if has_kcorr01 else [])
            mcols = ["TARGETID", "RA", "DEC", "Z", "Z_RR", "ZWARN_RR"]
            nrows_f = int(meta_hdu.get_nrows())
            for start in range(0, nrows_f, 300_000):
                stop = min(start + 300_000, nrows_f)
                m = meta_hdu.read(rows=np.arange(start, stop), columns=mcols)
                at = np.searchsorted(ids, m["TARGETID"])
                safe = np.minimum(at, n - 1)
                ok = (at < n) & (ids[safe] == m["TARGETID"])
                rows_hit = start + np.flatnonzero(ok)
                if len(rows_hit) == 0:
                    continue
                s = spec_hdu.read(rows=rows_hit, columns=scols)
                m = m[ok]
                at = safe[ok]
                assert np.array_equal(m["TARGETID"], s["TARGETID"])
                np.add.at(nmatch, at, 1)
                ag = np.asarray(s["ABSMAG01_SDSS_G"], dtype=np.float64)
                ar = np.asarray(s["ABSMAG01_SDSS_R"], dtype=np.float64)
                ig = np.asarray(s["ABSMAG01_IVAR_SDSS_G"], dtype=np.float64)
                ir = np.asarray(s["ABSMAG01_IVAR_SDSS_R"], dtype=np.float64)
                rc = np.asarray(s["RCHI2_CONT"], dtype=np.float64)
                dr = (loa["ra"][at] - m["RA"] + 180.0) % 360.0 - 180.0
                sep = 3600.0 * np.hypot(dr * np.cos(np.deg2rad(0.5 * (loa["dec"][at] + m["DEC"]))), loa["dec"][at] - m["DEC"])
                dz = np.abs(m["Z"] - loa["z"][at]) / (1.0 + loa["z"][at])
                dz_rr = np.abs(m["Z_RR"] - loa["z"][at]) / (1.0 + loa["z"][at])
                good_f = (
                    np.isfinite(ag) & np.isfinite(ar) & (ag != 0.0) & (ar != 0.0)
                    & np.isfinite(ig) & (ig > 0.0) & np.isfinite(ir) & (ir > 0.0)
                    & np.isfinite(rc) & (rc > 0.0)
                    & (m["ZWARN_RR"] == 0)
                    & (sep <= 1.0)
                    & (dz <= 0.001)
                    & (dz_rr <= 0.001)
                )
                absmag_g[at] = ag
                absmag_r[at] = ar
                if has_kcorr01:
                    kcorr_r_fsf[at] = np.asarray(s["KCORR01_SDSS_R"], dtype=np.float64)
                fsf_valid[at] = good_f
                matched_here += len(at)
        assert before_f == file_stat(path), f"FastSpecFit stat changed: {path}"
        fsf_audit.append({"path": str(path), "stat": before_f, "matched_rows": int(matched_here)})
        print(f"FSF {path.name}: matched={matched_here}", flush=True)

    fsf_valid &= nmatch == 1
    dm = dist.distance_modulus_h1(loa["z"])
    loa["absmag01_g"] = absmag_g
    loa["absmag01_r"] = absmag_r
    loa["gr_rest01"] = absmag_g - absmag_r
    loa["kcorr01_r_fsf"] = kcorr_r_fsf
    loa["k_emp"] = loa["r"] - dm - absmag_r
    loa["fsf_valid"] = fsf_valid

    # Deterministic 10-row trace spanning all 5 shells and both PHOTSYS
    trace = []
    for j in range(len(SHELL_EDGES) - 1):
        for pcode in (1, 0):  # S, N
            cand = np.flatnonzero(
                fsf_valid
                & (loa["phot"] == pcode)
                & (loa["z"] >= SHELL_EDGES[j])
                & (loa["z"] < SHELL_EDGES[j + 1])
            )
            if len(cand) == 0:
                continue
            ix = int(cand[len(cand) // 2])
            pstr = "N" if pcode == 0 else "S"
            kv1, _, _ = evaluate_mock_k_and_c("v1", np.array([loa["z"][ix]]), np.array([loa["gr_rest01"][ix]]), pstr)
            kold, _, _ = evaluate_mock_k_and_c("v0.1", np.array([loa["z"][ix]]), np.array([loa["gr_rest01"][ix]]), pstr)
            trace.append(
                {
                    "TARGETID": int(loa["tid"][ix]),
                    "PHOTSYS": pstr,
                    "CAP": int(loa["cap"][ix]),
                    "Z": float(loa["z"][ix]),
                    "R_DERED": float(loa["r"][ix]),
                    "GR_OBS": float(loa["gr_obs"][ix]),
                    "ABSMAG01_SDSS_R": float(loa["absmag01_r"][ix]),
                    "GR_REST01": float(loa["gr_rest01"][ix]),
                    "KCORR01_SDSS_R": float(loa["kcorr01_r_fsf"][ix]) if np.isfinite(loa["kcorr01_r_fsf"][ix]) else None,
                    "k_emp": float(loa["k_emp"][ix]),
                    "K_v1": float(kv1[0]),
                    "K_old": float(kold[0]),
                    "emp_minus_v1": float(loa["k_emp"][ix] - kv1[0]),
                    "emp_minus_old": float(loa["k_emp"][ix] - kold[0]),
                }
            )

    meta = {
        "loa_source": {"path": str(loa_path), "stat": before_loa},
        "total_loa_selected_common": int(total_loa_selected),
        "invalid_phot_or_comp": int(invalid_phot),
        "valid_loa_rows": int(n),
        "fsf_unique_matched": int(np.count_nonzero(nmatch == 1)),
        "fsf_unmatched": int(np.count_nonzero(nmatch == 0)),
        "fsf_duplicate": int(np.count_nonzero(nmatch > 1)),
        "fsf_valid_rows": int(np.count_nonzero(fsf_valid)),
        "fsf_specphot_kcorr_cols": [c for c in (specphot_cols_seen or []) if "KCORR" in c or "ABSMAG01" in c],
        "fsf_shards": fsf_audit,
        "ten_row_trace": trace,
    }
    return loa, meta


def load_abacus_parent_strided(
    version: str,
    phase: str,
    common_mask: np.ndarray,
    stride: int = 20,
    chunk_rows: int = 2_000_000,
) -> tuple[dict[str, np.ndarray], dict]:
    """Read exposed ph000 raw Abacus CutSky parent (all delivered rows, 0.01<=z<0.55) on common sky."""
    import fitsio

    assert_allowed_phase(phase)
    path = ABACUS_RAW_BASE / version / f"z0.200/cutsky_BGS_z0.200_AbacusSummit_base_c000_{phase}.fits"
    before = file_stat(path)
    cols = ["RA", "DEC", "Z", "R_MAG_APP", "R_MAG_ABS", "G_R_REST", "G_R_OBS", "CEN"]
    parts = {k: [] for k in ("z", "r_app", "m_abs", "c_rest", "c_obs", "cap", "phot", "dom", "cen")}
    with fitsio.FITS(str(path)) as f:
        hdu = f[1]
        nrows = int(hdu.get_nrows())
        for start in range(0, nrows, chunk_rows):
            stop = min(start + chunk_rows, nrows)
            rows = np.arange(start, stop, stride)
            b = hdu.read(rows=rows, columns=cols)
            z = np.asarray(b["Z"], dtype=np.float64)
            ok = np.isfinite(z) & (z >= SHELL_EDGES[0]) & (z < SHELL_EDGES[-1]) & np.isfinite(b["R_MAG_APP"])
            if not np.any(ok):
                continue
            b = b[ok]
            z = z[ok]
            ra = np.asarray(b["RA"], dtype=np.float64)
            dec = np.asarray(b["DEC"], dtype=np.float64)
            cap = galactic_cap(ra, dec)
            phot = mock_photsys_code(cap, dec)
            dom = cap.astype(np.int64) * 2 + phot.astype(np.int64)
            pix = hp.ang2pix(NSIDE, ra, dec, lonlat=True, nest=False)
            in_mask = common_mask[dom, pix]
            if not np.any(in_mask):
                continue
            parts["z"].append(z[in_mask])
            parts["r_app"].append(np.asarray(b["R_MAG_APP"][in_mask], dtype=np.float64))
            parts["m_abs"].append(np.asarray(b["R_MAG_ABS"][in_mask], dtype=np.float64))
            parts["c_rest"].append(np.asarray(b["G_R_REST"][in_mask], dtype=np.float64))
            parts["c_obs"].append(np.asarray(b["G_R_OBS"][in_mask], dtype=np.float64))
            parts["cap"].append(cap[in_mask].astype(np.uint8))
            parts["phot"].append(phot[in_mask].astype(np.uint8))
            parts["dom"].append(dom[in_mask].astype(np.uint8))
            parts["cen"].append(np.asarray(b["CEN"][in_mask], dtype=np.int8))
    assert before == file_stat(path), f"Abacus raw stat changed during read: {path}"
    data = {k: np.concatenate(v) for k, v in parts.items()}
    return data, {"path": str(path), "stat": before, "stride": int(stride), "sample_rows": int(len(data["z"]))}


def part_a_mapping_audit(loa: dict[str, np.ndarray]) -> dict:
    """Measure direct Loa FastSpecFit K and colour residuals vs v0.1 and v1 across 0.01--0.55."""
    out = {}
    for pcode, pstr in ((1, "S"), (0, "N")):
        base = loa["fsf_valid"] & (loa["phot"] == pcode)
        shells = []
        # Include z=0.08--0.12 pivot window explicitly where E(0.1)=0
        windows = [(0.08, 0.12, "pivot_z01")] + [
            (float(SHELL_EDGES[j]), float(SHELL_EDGES[j + 1]), f"shell_{j}")
            for j in range(len(SHELL_EDGES) - 1)
        ]
        for zlo, zhi, label in windows:
            sel = base & (loa["z"] >= zlo) & (loa["z"] < zhi)
            if not np.any(sel):
                continue
            zz = loa["z"][sel]
            cc = loa["gr_rest01"][sel]
            ke = loa["k_emp"][sel]
            co = loa["gr_obs"][sel]
            ww = loa["w_assign"][sel]
            k_old, c_old, _ = evaluate_mock_k_and_c("v0.1", zz, cc, pstr)
            k_v1, c_v1, _ = evaluate_mock_k_and_c("v1", zz, cc, pstr)

            colour_bins = {}
            for cname, clo, chi in (("all", -1.0, 3.0), ("blue_lt075", -1.0, 0.75), ("red_ge075", 0.75, 3.0)):
                m = (cc >= clo) & (cc < chi)
                if np.count_nonzero(m) < 20:
                    colour_bins[cname] = {"n": int(np.count_nonzero(m))}
                    continue
                q_old = weighted_quantile(ke[m] - k_old[m], ww[m], np.array([0.16, 0.50, 0.84]))
                q_v1 = weighted_quantile(ke[m] - k_v1[m], ww[m], np.array([0.16, 0.50, 0.84]))
                qc_old = weighted_quantile(co[m] - c_old[m], ww[m], np.array([0.16, 0.50, 0.84]))
                qc_v1 = weighted_quantile(co[m] - c_v1[m], ww[m], np.array([0.16, 0.50, 0.84]))
                colour_bins[cname] = {
                    "n": int(np.count_nonzero(m)),
                    "k_emp_minus_k_old_q16_50_84": [float(x) for x in q_old],
                    "k_emp_minus_k_v1_q16_50_84": [float(x) for x in q_v1],
                    "gr_obs_minus_old_q16_50_84": [float(x) for x in qc_old],
                    "gr_obs_minus_v1_q16_50_84": [float(x) for x in qc_v1],
                }
            shells.append({"label": label, "z": [zlo, zhi], "by_colour": colour_bins})
        out[pstr] = shells
    return out


def compute_z01_anchor_shift(
    loa_z: np.ndarray,
    loa_m: np.ndarray,
    loa_w: np.ndarray,
    mock_z: np.ndarray,
    mock_m: np.ndarray,
    m_complete_cut: float = -19.5,
) -> dict:
    """Measure median/abundance-matched shift between mock stored R_MAG_ABS and Loa ABSMAG01 at z in [0.08, 0.12)."""
    ls = (loa_z >= 0.08) & (loa_z < 0.12) & (loa_m < m_complete_cut) & np.isfinite(loa_w) & (loa_w > 0)
    ms = (mock_z >= 0.08) & (mock_z < 0.12) & (mock_m < m_complete_cut) & np.isfinite(mock_m)
    if np.count_nonzero(ls) < 50 or np.count_nonzero(ms) < 50:
        return {"delta_m_loa_minus_mock": 0.0, "loa_n": int(np.count_nonzero(ls)), "mock_n": int(np.count_nonzero(ms))}
    q_l = float(weighted_quantile(loa_m[ls], loa_w[ls], np.array([0.50]))[0])
    q_m = float(np.median(mock_m[ms]))
    return {
        "anchor_z": [0.08, 0.12],
        "m_complete_cut": float(m_complete_cut),
        "loa_median_m": q_l,
        "mock_median_m": q_m,
        "delta_m_loa_minus_mock": float(q_l - q_m),
        "loa_n": int(np.count_nonzero(ls)),
        "mock_n": int(np.count_nonzero(ms)),
    }


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--stride", type=int, default=20)
    p.add_argument("--phase", type=str, default="ph000")
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--allow-login", action="store_true")
    args = p.parse_args()

    assert_allowed_phase(args.phase)
    if not args.allow_login and not os.environ.get("SLURM_JOB_ID"):
        raise RuntimeError("Refusing heavy CFS scan without SLURM_JOB_ID (pass --allow-login only for bounded tests).")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    out_json = args.out_dir / "RESULTS.json"
    if out_json.exists() and not args.overwrite:
        raise FileExistsError(f"{out_json} already exists; use a fresh --out-dir or --overwrite.")

    dist = FlatLCDMDistance(C000_OMEGA_M)
    common_mask, mask_audit = build_common_random_mask(LOA_RAN0, MOCK_RAN0)
    np.save(args.out_dir / "common_mask_4xnpix.npy", common_mask)
    print("Common mask pixels:", mask_audit["common_pixels"], flush=True)

    loa, loa_meta = load_loa_with_fastspecfit(LOA_FULL, FSF_DIR, common_mask, dist)
    print(
        f"Loa valid={loa_meta['valid_loa_rows']}, FSF valid={loa_meta['fsf_valid_rows']}",
        flush=True,
    )

    # Fit empirical Loa surfaces per PHOTSYS (S and N)
    surfaces = {}
    c95_by_ps = {}
    for pcode, pstr in ((1, "S"), (0, "N")):
        sel = loa["fsf_valid"] & (loa["phot"] == pcode)
        k_surf = EmpiricalSurface2D.fit(
            loa["z"][sel], loa["gr_rest01"][sel], loa["k_emp"][sel], loa["w_assign"][sel],
            SURFACE_Z_EDGES, SURFACE_C_REST_EDGES, min_count=15,
        )
        c_surf = EmpiricalSurface2D.fit(
            loa["z"][sel], loa["gr_rest01"][sel], loa["gr_obs"][sel], loa["w_assign"][sel],
            SURFACE_Z_EDGES, SURFACE_C_REST_EDGES, min_count=15,
        )
        cinv_surf = EmpiricalSurface2D.fit(
            loa["z"][sel], loa["gr_obs"][sel], loa["gr_rest01"][sel], loa["w_assign"][sel],
            SURFACE_Z_EDGES, SURFACE_C_OBS_EDGES, min_count=15,
        )
        surfaces[pstr] = {"k": k_surf, "c_obs": c_surf, "c_inv": cinv_surf}
        c95 = []
        for j in range(len(SHELL_EDGES) - 1):
            sj = sel & (loa["z"] >= SHELL_EDGES[j]) & (loa["z"] < SHELL_EDGES[j + 1])
            c95.append(float(weighted_quantile(loa["gr_rest01"][sj], loa["w_assign"][sj], np.array([0.95]))[0]))
        c95_by_ps[pstr] = np.array(c95, dtype=np.float64)

    # Part A: direct empirical mapping audit
    part_a = part_a_mapping_audit(loa)

    # Compute exact pixel-count geometric shell volumes per PHOTSYS
    pix_area_sr = hp.nside2pixarea(NSIDE)
    omega_sr_by_ps = {
        "S": float((common_mask[1].sum() + common_mask[3].sum()) * pix_area_sr),  # SGC/S + NGC/S
        "N": float((common_mask[0].sum() + common_mask[2].sum()) * pix_area_sr),  # SGC/N + NGC/N
    }
    vol_by_ps = {pstr: dist.shell_volumes_mpch3(om, SHELL_EDGES) for pstr, om in omega_sr_by_ps.items()}

    # Loa baseline counts & Part B Loa LF census (bracketing assignment vs assignment*zfail and dchi2>40)
    loa_counts = {}
    part_b_loa = {}
    for pcode, pstr in ((1, "S"), (0, "N")):
        r_targ = 19.50 if pstr == "S" else 19.54
        sel_p = loa["fsf_valid"] & (loa["phot"] == pcode)
        loa_counts[pstr] = {}
        for cut_name, r_lim in (("targeted_rlim", r_targ), ("uniform_r19p5", 19.50)):
            ck = sel_p & (loa["r"] >= 12.0) & (loa["r"] < r_lim)
            loa_counts[pstr][cut_name] = {
                "observed_q25": np.histogram(loa["z"][ck], SHELL_EDGES)[0].tolist(),
                "assign_q25": np.histogram(loa["z"][ck], SHELL_EDGES, weights=loa["w_assign"][ck])[0].tolist(),
                "assign_zfail_q25": np.histogram(loa["z"][ck], SHELL_EDGES, weights=loa["w_zfail"][ck])[0].tolist(),
                "assign_q40": np.histogram(
                    loa["z"][ck & (loa["dchi2"] > 40.0)],
                    SHELL_EDGES,
                    weights=loa["w_assign"][ck & (loa["dchi2"] > 40.0)],
                )[0].tolist(),
            }
        part_b_loa[pstr] = {
            "assign_q25": compute_lf_and_colour_census(
                loa["z"][sel_p], loa["absmag01_r"][sel_p], loa["gr_rest01"][sel_p], loa["w_assign"][sel_p],
                loa["r"][sel_p], vol_by_ps[pstr], r_targ, surfaces[pstr]["k"], dist, c95_by_ps[pstr],
            ),
            "assign_zfail_q25": compute_lf_and_colour_census(
                loa["z"][sel_p], loa["absmag01_r"][sel_p], loa["gr_rest01"][sel_p], loa["w_zfail"][sel_p],
                loa["r"][sel_p], vol_by_ps[pstr], r_targ, surfaces[pstr]["k"], dist, c95_by_ps[pstr],
            ),
        }

    # Load exposed ph000 Abacus v0.1 and v1 parents, run Part B (Views B1 & B2) and Part C
    mock_meta = {}
    part_b_mock = {}
    part_c = {}
    for version in ("v0.1", "v1"):
        mdata, mmeta = load_abacus_parent_strided(version, args.phase, common_mask, stride=args.stride)
        mock_meta[version] = mmeta
        part_b_mock[version] = {}
        part_c[version] = {}
        print(f"Loaded Abacus {version} {args.phase} stride={args.stride}: {mmeta['sample_rows']} rows", flush=True)
        for pcode, pstr in ((1, "S"), (0, "N")):
            sel_m = mdata["phot"] == pcode
            sel_l = loa["fsf_valid"] & (loa["phot"] == pcode)
            r_targ = 19.50 if pstr == "S" else 19.54
            w_m = np.full(int(np.count_nonzero(sel_m)), float(args.stride), dtype=np.float64)

            # View B1: Observer-inverted via Loa empirical (C_inv_loa, K_loa)
            c_rest_inv, _, _ = surfaces[pstr]["c_inv"].eval(mdata["z"][sel_m], mdata["c_obs"][sel_m])
            k_inv, _, _ = surfaces[pstr]["k"].eval(mdata["z"][sel_m], c_rest_inv)
            m_obs_inv = mdata["r_app"][sel_m] - dist.distance_modulus_h1(mdata["z"][sel_m]) - k_inv

            # View B2: z~0.1-anchored evolved (non-E-corrected) mock rest-frame absolute magnitude
            q_mock = 0.80 if version == "v0.1" else 0.67
            m_mock_evolved = mdata["m_abs"][sel_m] - q_mock * (mdata["z"][sel_m] - 0.1)
            anchor = compute_z01_anchor_shift(
                loa["z"][sel_l], loa["absmag01_r"][sel_l], loa["w_assign"][sel_l],
                mdata["z"][sel_m], m_mock_evolved,
            )
            m_anchored = m_mock_evolved + anchor["delta_m_loa_minus_mock"]

            part_b_mock[version][pstr] = {
                "view_b1_observer_inverted": compute_lf_and_colour_census(
                    mdata["z"][sel_m], m_obs_inv, c_rest_inv, w_m, mdata["r_app"][sel_m],
                    vol_by_ps[pstr], r_targ, surfaces[pstr]["k"], dist, c95_by_ps[pstr],
                ),
                "view_b2_z01_anchored_stored": compute_lf_and_colour_census(
                    mdata["z"][sel_m], m_anchored, mdata["c_rest"][sel_m], w_m, mdata["r_app"][sel_m],
                    vol_by_ps[pstr], r_targ, surfaces[pstr]["k"], dist, c95_by_ps[pstr],
                ),
                "z01_anchor": anchor,
            }

            part_c[version][pstr] = {}
            for cut_name, r_lim in (("targeted_rlim", r_targ), ("uniform_r19p5", 19.50)):
                part_c[version][pstr][cut_name] = run_fixed_parent_counterfactual(
                    version=version,
                    photsys_str=pstr,
                    z=mdata["z"][sel_m],
                    r_app=mdata["r_app"][sel_m],
                    m_abs=mdata["m_abs"][sel_m],
                    c_rest=mdata["c_rest"][sel_m],
                    c_obs=mdata["c_obs"][sel_m],
                    k_loa_surf=surfaces[pstr]["k"],
                    c_loa_surf=surfaces[pstr]["c_obs"],
                    loa_z=loa["z"][sel_l],
                    loa_m=loa["absmag01_r"][sel_l],
                    loa_c=loa["gr_rest01"][sel_l],
                    loa_w=loa["w_assign"][sel_l],
                    r_limit=r_lim,
                    stride_weight=float(args.stride),
                )

    # Save compact surface arrays for downstream plotting/inspection
    surf_arrays = {
        "surface_z_edges": SURFACE_Z_EDGES,
        "surface_c_rest_edges": SURFACE_C_REST_EDGES,
        "surface_c_obs_edges": SURFACE_C_OBS_EDGES,
    }
    for pstr in ("S", "N"):
        for key in ("k", "c_obs", "c_inv"):
            surf_arrays[f"{pstr}_{key}_median"] = surfaces[pstr][key].raw_median
            surf_arrays[f"{pstr}_{key}_sigma"] = surfaces[pstr][key].raw_sigma
            surf_arrays[f"{pstr}_{key}_counts"] = surfaces[pstr][key].counts
    np.savez_compressed(args.out_dir / "LOA_EMPIRICAL_SURFACES.npz", **surf_arrays)

    result = {
        "job": os.environ.get("SLURM_JOB_ID"),
        "script_sha256": sha256_file(Path(__file__)),
        "phase": args.phase,
        "stride": int(args.stride),
        "science_z_edges": SHELL_EDGES.tolist(),
        "cosmology": {"omega_m_c000": C000_OMEGA_M, "h": 1.0},
        "mask_audit": mask_audit,
        "loa_meta": loa_meta,
        "mock_meta": mock_meta,
        "loa_counts": loa_counts,
        "c95_by_photsys_shell": {k: v.tolist() for k, v in c95_by_ps.items()},
        "part_a_mapping_audit": part_a,
        "part_b_lf_and_colour": {"loa": part_b_loa, "mock": part_b_mock},
        "part_c_fixed_parent_counterfactual": part_c,
        "limits": (
            "Single exposed ph000 raw parents (deterministic stride) vs completeness-weighted "
            "Loa v2.1 + FastSpecFit v1.0 on shared NSIDE=256 random-0 pixels. Does not replace "
            "full altMTL fibre assignment, synthetic DELTACHI2/SPECTYPE success, small-scale "
            "clustering, or galaxy-matter equivalence. Sealed ph018/019 unopened; Loa unthinned."
        ),
    }
    atomic_json(out_json, result)
    print(f"Wrote {out_json}", flush=True)


if __name__ == "__main__":
    main()
