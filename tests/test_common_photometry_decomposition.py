"""Unit tests for common Loa/Abacus photometric alignment and 3-factor decomposition."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflows/p12a_vac"))
import common_photometry_decomposition as cpd


class CommonPhotometryDecompositionTests(unittest.TestCase):
    def test_sealed_phases_rejected(self):
        cpd.assert_allowed_phase("ph000")
        for forbidden in ("ph001", "ph014", "ph015", "ph016", "ph017", "ph018", "ph019", "ph006"):
            with self.assertRaises(PermissionError):
                cpd.assert_allowed_phase(forbidden)

    def test_mock_photsys_blocks_sgc_high_dec_leak(self):
        # Row 10 of cached rest_primary_z020030.fits: SGC (cap=0) at DEC=+33.159 must stay S (code=1)
        cap = np.array([0, 0, 1, 1], dtype=np.uint8)
        dec = np.array([-19.0, 33.159, 20.0, 42.875], dtype=np.float64)
        phot = cpd.mock_photsys_code(cap, dec)
        np.testing.assert_array_equal(phot, [1, 1, 1, 0])  # S, S, S, N

    def test_empirical_surface_recovers_exact_linear_k_and_scatter(self):
        rng = np.random.default_rng(42)
        n = 40000
        z = rng.uniform(0.01, 0.55, n)
        c = rng.uniform(0.2, 1.2, n)
        true_k = -0.18 + 1.2 * (z - 0.1) + 0.35 * (c - 0.7) * (z - 0.1)
        noise = rng.normal(0.0, 0.02, n)
        w = np.ones(n)
        surf = cpd.EmpiricalSurface2D.fit(
            z, c, true_k + noise, w, cpd.SURFACE_Z_EDGES, cpd.SURFACE_C_REST_EDGES, min_count=15
        )
        zt = np.array([0.10, 0.25, 0.40, 0.50])
        ct = np.array([0.50, 0.75, 0.90, 0.90])
        pred, sig, sup = surf.eval(zt, ct)
        expected = -0.18 + 1.2 * (zt - 0.1) + 0.35 * (ct - 0.7) * (zt - 0.1)
        self.assertTrue(np.all(sup))
        self.assertLess(np.max(np.abs(pred - expected)), 0.012)
        self.assertTrue(np.all((sig > 0.012) & (sig < 0.035)))

    def test_quantile_colour_map_recovers_loa_colour_distribution(self):
        rng = np.random.default_rng(123)
        n = 6000
        z = rng.uniform(0.45, 0.55, n)
        m = rng.uniform(-22.4, -22.05, n)
        mock_c = rng.normal(0.65, 0.10, n)
        loa_c = rng.normal(0.88, 0.08, n)
        loa_w = np.ones(n)
        mapped, meta = cpd.quantile_map_colour(
            z, m, mock_c, z, m, loa_c, loa_w, cpd.SHELL_EDGES, cpd.COLOR_MAP_M_EDGES
        )
        self.assertEqual(meta["mapped_rows"], n)
        self.assertAlmostEqual(float(np.median(mapped)), float(np.median(loa_c)), delta=0.01)
        self.assertAlmostEqual(float(np.std(mapped)), float(np.std(loa_c)), delta=0.015)

    def test_fixed_parent_counterfactual_recovers_exact_synthetic_k_shift(self):
        """If mock differs from Loa ONLY by a known K shift, Rung 1b recovers Loa counts exactly."""
        rng = np.random.default_rng(7)
        dist = cpd.FlatLCDMDistance()
        n = 25000
        z = rng.uniform(0.01, 0.55, n)
        c_rest = rng.normal(0.85, 0.10, n).clip(0.3, 1.2)
        m_abs = rng.normal(-21.2, 0.7, n)
        dm = dist.distance_modulus_h1(z)

        # True Loa K differs from v0.1 K_old by a known -0.10 - 0.35*(z - 0.1) brightening
        k_old, c_old, q_old = cpd.evaluate_mock_k_and_c("v0.1", z, c_rest, "S")
        k_true_loa = k_old - 0.10 - 0.35 * (z - 0.1)
        c_obs_true_loa = c_old + 0.05 * (z - 0.1)

        r_mock_app = m_abs + dm + k_old - q_old * (z - 0.1)
        r_true_loa = m_abs + dm + k_true_loa - q_old * (z - 0.1)

        # Build empirical Loa surfaces from the true Loa relation
        k_surf = cpd.EmpiricalSurface2D.fit(
            z, c_rest, k_true_loa, np.ones(n), cpd.SURFACE_Z_EDGES, cpd.SURFACE_C_REST_EDGES, min_count=5
        )
        c_surf = cpd.EmpiricalSurface2D.fit(
            z, c_rest, c_obs_true_loa, np.ones(n), cpd.SURFACE_Z_EDGES, cpd.SURFACE_C_REST_EDGES, min_count=5
        )
        loa_m_evolved = m_abs - q_old * (z - 0.1)

        res = cpd.run_fixed_parent_counterfactual(
            version="v0.1",
            photsys_str="S",
            z=z,
            r_app=r_mock_app,
            m_abs=m_abs,
            c_rest=c_rest,
            c_obs=c_old,
            k_loa_surf=k_surf,
            c_loa_surf=c_surf,
            loa_z=z,
            loa_m=loa_m_evolved,
            loa_c=c_rest,
            loa_w=np.ones(n),
            r_limit=19.50,
            stride_weight=1.0,
        )
        true_counts = np.histogram(z[(r_true_loa >= 12.0) & (r_true_loa < 19.50)], cpd.SHELL_EDGES)[0]
        rung0 = np.array(res["rungs"]["rung0_native"]["shell_counts"])
        rung1a = np.array(res["rungs"]["rung1a_zeropoint_z01"]["shell_counts"])
        rung1c = np.array(res["rungs"]["rung1c_K_shape_z01_anchored"]["shell_counts"])
        rung1b = np.array(res["rungs"]["rung1b_full_K_loa"]["shell_counts"])

        # Native high-z shell is strongly deficient (~0.57); 1a and 1c each move partway; 1b recovers truth!
        self.assertLess(rung0[-1] / true_counts[-1], 0.65)
        self.assertGreater(rung1a[-1], rung0[-1])
        self.assertGreater(rung1c[-1], rung0[-1])
        self.assertLess(rung1a[-1], rung1b[-1])
        self.assertLess(rung1c[-1], rung1b[-1])
        self.assertAlmostEqual(rung1b[-1] / true_counts[-1], 1.0, delta=0.03)
        # Fine counts must sum exactly to shell counts
        for rname, rdata in res["rungs"].items():
            self.assertAlmostEqual(
                sum(rdata["fine_counts"]), sum(rdata["shell_counts"]), places=6, msg=rname
            )

    def test_cached_loa_rest_primary_smoke_part_a(self):
        """Bounded read-only smoke on 2000 strided rows of cached Loa+FastSpecFit rest_primary."""
        cached = Path(
            "/pscratch/sd/d/dkololgi/graphweb_desi/outputs/loa_rest_colour_20261016_v1/rest_primary_z015020.fits"
        )
        if not cached.exists():
            self.skipTest("Cached rest_primary_z015020.fits not present")
        from astropy.io import fits

        dist = cpd.FlatLCDMDistance()
        with fits.open(cached, memmap=True) as f:
            d = f[1].data[::250]
            z = np.array(d["Z"], dtype=np.float64)
            r = np.array(d["R_DERED"], dtype=np.float64)
            gr_o = np.array(d["GR_OBS"], dtype=np.float64)
            gr_r = np.array(d["GR_REST01"], dtype=np.float64)
            mr = np.array(d["ABSMAG01_SDSS_R"], dtype=np.float64)
            cap = np.array(d["CAP"], dtype=np.uint8)
            dec = np.array(d["DEC"], dtype=np.float64)
        phot = cpd.mock_photsys_code(cap, dec)
        ok = np.isfinite(z) & np.isfinite(r) & np.isfinite(gr_o) & np.isfinite(gr_r) & np.isfinite(mr)
        loa = {
            "z": z[ok],
            "gr_rest01": gr_r[ok],
            "gr_obs": gr_o[ok],
            "k_emp": r[ok] - dist.distance_modulus_h1(z[ok]) - mr[ok],
            "w_assign": np.ones(int(np.count_nonzero(ok))),
            "phot": phot[ok],
            "fsf_valid": np.ones(int(np.count_nonzero(ok)), dtype=bool),
        }
        part_a = cpd.part_a_mapping_audit(loa)
        s_red = [s for s in part_a["S"] if s["label"] == "shell_1"][0]["by_colour"]["red_ge075"]
        n_red = [s for s in part_a["N"] if s["label"] == "shell_1"][0]["by_colour"]["red_ge075"]
        # Verify opposing sign offsets against empirical Loa FastSpecFit on cached 0.15-0.20 red galaxies
        self.assertGreater(s_red["k_emp_minus_k_v1_q16_50_84"][1], 0.08)
        self.assertLess(s_red["k_emp_minus_k_old_q16_50_84"][1], -0.08)
        self.assertGreater(n_red["k_emp_minus_k_v1_q16_50_84"][1], 0.04)
        self.assertLess(n_red["k_emp_minus_k_old_q16_50_84"][1], -0.06)


if __name__ == "__main__":
    unittest.main()
