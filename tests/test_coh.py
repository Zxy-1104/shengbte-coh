#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Regression tests for coh.py / batch_coh.py (standard library unittest)."""
from __future__ import annotations

import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import coh  # noqa: E402
import batch_coh  # noqa: E402

DATA = Path(__file__).resolve().parent / "data"


def read_v2_coh(path: Path) -> np.ndarray:
    """Read BTE.KappaTensorVsT_COH (one line: T + 9 components, Fortran order)."""
    a = np.atleast_2d(np.loadtxt(path, ndmin=1))
    row = a[np.argmin(np.abs(a[:, 0] - 300.0))]
    assert row.size == 10, row.shape
    return row[1:10].reshape((3, 3), order="F")


class TestCoherence(unittest.TestCase):
    """Compare against ShengBTE v2.0.0 reference outputs (for exact formulas)."""

    CASES = [
        # dir, n_ops, nac, expected_trace3
        ("si8", 48, False, 0.03992803),
        ("gan16", 12, True, 0.04057442),
    ]

    def test_cases_match_v2_tensor(self):
        for name, n_ops, nac_on, trace3_ref in self.CASES:
            with self.subTest(case=name):
                r = coh.compute(DATA / name, verbose=False)
                self.assertEqual(r["sym_ops"], n_ops)
                self.assertEqual(bool(r["nac"]), nac_on)
                self.assertAlmostEqual(r["trace3"], trace3_ref, places=7)
                # Tensor is symmetric and invariant under the point group.
                self.assertTrue(np.allclose(r["kappa"], r["kappa"].T, atol=1e-12))
                # v2 file stores 5 decimal digits in scientific notation.
                ref = read_v2_coh(DATA / name / "BTE.KappaTensorVsT_COH")
                np.testing.assert_allclose(r["kappa"], ref, atol=2.0e-6, rtol=0.0)
                # Self-check against BTE.omega (present in all fixtures).
                self.assertIsNotNone(r["omega_maxdiff"])
                self.assertLess(r["omega_maxdiff"], 0.01)

    def test_symmetrize_is_idempotent_and_preserves_trace(self):
        ctrl = coh.read_control(DATA / "si8" / "CONTROL")
        rots = coh.point_group_rotations(ctrl["lattice"], ctrl["positions"],
                                         ctrl["types"])
        raw = np.array([[0.04001566, -0.01061872, 0.00212939],
                        [-0.01061872, 0.05164909, -0.00213667],
                        [0.00212939, -0.00213667, 0.02811936]])
        sym = coh.symmetrize_tensor(raw, rots)
        sym2 = coh.symmetrize_tensor(sym, rots)
        self.assertAlmostEqual(float(np.trace(sym)), float(np.trace(raw)), places=12)
        np.testing.assert_allclose(sym, sym2, atol=1e-15)
        np.testing.assert_allclose(sym, np.eye(3) * (np.trace(raw) / 3.0),
                                   atol=1e-10)

    def test_cli_writes_two_output_files_silently(self):
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            for f in (DATA / "si8").iterdir():
                if f.is_file():
                    shutil.copy2(f, tmp / f.name)
            proc = subprocess.run(
                [sys.executable, str(ROOT / "coh.py"), str(tmp)],
                capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(proc.stdout, "")

            coh_file = tmp / "BTE.KappaTensorVsT_COH_Process"
            rec_file = tmp / "Record.txt"
            self.assertTrue(coh_file.is_file())
            self.assertTrue(rec_file.is_file())
            line = coh_file.read_text(encoding="utf-8").rstrip("\n")
            self.assertEqual(len(line), 133)  # F7.1 + 9 * E14.5
            vals = np.array(line.split(), dtype=float)
            self.assertEqual(vals.size, 10)
            self.assertAlmostEqual(vals[0], 300.0)
            self.assertAlmostEqual(vals[1], 0.03992803, places=7)  # xx
            self.assertAlmostEqual(vals[5], 0.03992803, places=7)  # yy
            self.assertAlmostEqual(vals[9], 0.03992803, places=7)  # zz
            rec = rec_file.read_text(encoding="utf-8")
            self.assertIn("[sym] point-group rotations: 48", rec)
            self.assertIn("COH xx = 0.0399280", rec)
            self.assertIn("COH yy = 0.0399280", rec)
            self.assertIn("COH zz = 0.0399280", rec)
            self.assertNotIn("trace/3", rec)
            self.assertNotIn("isotropic", rec)

    def test_batch_one_case(self):
        rec = batch_coh.run_one(str(DATA / "si8"))
        self.assertEqual(rec["ok"], 1, rec.get("error"))
        self.assertAlmostEqual(float(rec["coh_trace3"]), 0.03992803, places=7)
        self.assertEqual(float(rec["coh_xx"]), float(rec["coh_yy"]))
        self.assertEqual(float(rec["coh_xx"]), float(rec["coh_zz"]))
        self.assertLess(abs(float(rec["coh_xy"])), 1e-12)


if __name__ == "__main__":
    unittest.main()
