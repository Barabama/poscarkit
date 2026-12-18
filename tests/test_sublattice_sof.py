"""Focused tests for FCC 1a/3c origin handling in the SOF demo."""

import tempfile
import unittest
import warnings
import hashlib
import subprocess
import sys
from pathlib import Path

import numpy as np

from src.modeling.sof_basis import BASIS_FCC, assign_sublattice, infer_basis_report, read_poscar


LEGACY_SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "sublattice_sof.py"


class TestSublatticeSOF(unittest.TestCase):
    """Use a small synthetic 3x3x3 FCC supercell instead of repository samples."""

    shape = 3
    lattice = np.diag([3.6 * shape] * 3)

    @classmethod
    def setUpClass(cls):
        cell_indices = np.array(
            np.meshgrid(
                np.arange(cls.shape),
                np.arange(cls.shape),
                np.arange(cls.shape),
                indexing="ij",
            )
        ).reshape(3, -1).T
        cls.frac = (
            cell_indices[:, None, :] + BASIS_FCC[None, :, :]
        ).reshape(-1, 3) / cls.shape
        cls.expected = np.tile(np.arange(len(BASIS_FCC)), cls.shape ** 3)

    @staticmethod
    def _write_poscar(path, frac, lattice, declared_count=None):
        with open(path, "w", encoding="utf-8") as handle:
            handle.write("synthetic FCC\n1.0\n")
            for row in lattice:
                handle.write("  " + "  ".join(f"{value:.16f}" for value in row) + "\n")
            count = len(frac) if declared_count is None else declared_count
            handle.write(f"X\n{count}\nDirect\n")
            for row in frac:
                handle.write("  " + "  ".join(f"{value:.16f}" for value in row) + "\n")

    def test_canonical_origin_with_explicit_origin(self):
        subl, mind = assign_sublattice(
            self.frac,
            self.lattice,
            self.shape,
            origin=np.zeros(3),
        )

        np.testing.assert_array_equal(subl, self.expected)
        np.testing.assert_allclose(mind, 0.0, atol=1e-12)

    def test_periodic_site_occupancy_and_antisite_fractions(self):
        cells = np.indices((2, 2, 2)).reshape(3, -1).T
        frac = ((cells[:, None] + BASIS_FCC) / 2).reshape(-1, 3)
        lattice = np.eye(3) * 8
        labels = np.tile(["Au", "Cu", "Cu", "Cu"], 8)
        for position, reason in ((frac[4] + 1, "duplicate"), (frac[1], "duplicate"),
                                 ([0.06, 0, 0], "exceeds"), (frac[1] / 2, "ambiguous")):
            broken = frac.copy()
            broken[0] = position
            with self.subTest(reason=reason), self.assertRaisesRegex(ValueError, reason):
                infer_basis_report(labels, lattice, broken, 2, origin=[0, 0, 0])
        labels[[0, 1]] = labels[[1, 0]]
        shift = np.array([0.98, 0.6, 0.2])
        frac[0, 0] += 0.02
        report = infer_basis_report(labels[::-1], lattice, (frac[::-1] + shift / 2) % 1, 2, origin=shift)
        self.assertEqual(report["origin"], shift.tolist())
        self.assertEqual(report["groups"]["1a"]["fractions"]["Au"], 7 / 8)
        self.assertEqual(report["groups"]["3c"]["fractions"]["Au"], 1 / 24)
        self.assertEqual(len({row["site_id"] for row in report["atom_mapping"]}), 32)

    def test_shared_coordinate_block(self):
        from src.modeling.sof_infer import read_poscar_struct

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "POSCAR"
            for scale, mode, coord in (("2", "C", "1"), ("-64", "Direct", ".5"),
                                       ("2 2 2", "K", "1")):
                text = f"\n{scale}\n2 0 0\n0 2 0\n0 0 2\nNi\n1\nSelective Dynamics\n{mode}\n{coord} 0 0 F T F\n"
                path.write_text(text, encoding="utf-8")
                _, lattice, cart, frac = read_poscar(path)
                struct = read_poscar_struct(path)
                np.testing.assert_allclose(lattice, np.eye(3) * 4)
                np.testing.assert_allclose(cart, [[2, 0, 0]])
                np.testing.assert_allclose(frac, [[0.5, 0, 0]])
                np.testing.assert_allclose(struct[0].coord @ struct.cell, cart[0])
                self.assertEqual(struct[0].constr, ["F", "T", "F"])
            for invalid in (text + "0 0 0 T T T\n", text.replace("Ni\n1", "Ni\n2"),
                            text.replace("Ni", "Ni Cu"), text.replace("F T F", "F T")):
                path.write_text(invalid, encoding="utf-8")
                with self.assertRaises(ValueError):
                    read_poscar_struct(path)

    def test_shifted_structure_requires_origin_in_strict_mode(self):
        shift = np.array([0.125, 0.25, 0.375])
        shifted = (self.frac + shift / self.shape) % 1.0

        with self.assertRaisesRegex(ValueError, "require_origin"):
            assign_sublattice(
                shifted,
                self.lattice,
                self.shape,
                require_origin=True,
            )

    def test_shifted_structure_with_explicit_origin(self):
        shift = np.array([0.125, 0.25, 0.375])
        shifted = (self.frac + shift / self.shape) % 1.0

        subl, mind = assign_sublattice(
            shifted,
            self.lattice,
            self.shape,
            origin=shift,
        )

        np.testing.assert_array_equal(subl, self.expected)
        np.testing.assert_allclose(mind, 0.0, atol=1e-12)

    def test_shifted_structure_with_reference_poscar(self):
        shift = np.array([0.125, 0.25, 0.375])
        shifted = (self.frac + shift / self.shape) % 1.0

        with tempfile.TemporaryDirectory() as directory:
            reference = Path(directory) / "reference.vasp"
            self._write_poscar(reference, self.frac, self.lattice)

            subl, mind = assign_sublattice(
                shifted,
                self.lattice,
                self.shape,
                reference_poscar=reference,
            )

        np.testing.assert_array_equal(subl, self.expected)
        np.testing.assert_allclose(mind, 0.0, atol=1e-12)

    def test_reference_poscar_atom_count_mismatch_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            reference = Path(directory) / "short-reference.vasp"
            self._write_poscar(reference, self.frac[:-4], self.lattice)

            with self.assertRaisesRegex(ValueError, "same number of atoms"):
                assign_sublattice(
                    self.frac,
                    self.lattice,
                    self.shape,
                    reference_poscar=reference,
                )

    def test_default_without_reference_emits_warning(self):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            subl, _mind = assign_sublattice(
                self.frac,
                self.lattice,
                self.shape,
            )

        np.testing.assert_array_equal(subl, self.expected)
        self.assertTrue(
            any("absolute FCC 1a/3c labels" in str(item.message) for item in caught)
        )

    def test_malformed_poscar_reports_actionable_error(self):
        with tempfile.TemporaryDirectory() as directory:
            broken = Path(directory) / "broken.vasp"
            broken.write_text("synthetic FCC\n1.0\n0 0 0\n", encoding="utf-8")

            with self.assertRaisesRegex(ValueError, "malformed POSCAR"):
                read_poscar(broken)

            if not LEGACY_SCRIPT.exists():
                self.skipTest("development-only scripts/ directory is not present")
            result = subprocess.run(
                [sys.executable, str(LEGACY_SCRIPT), str(broken)],
                cwd=LEGACY_SCRIPT.parents[1],
                capture_output=True,
                text=True,
                timeout=60,
            )

        self.assertEqual(result.returncode, 2)
        self.assertIn("malformed POSCAR", result.stderr)
        self.assertNotIn("Traceback", result.stderr)

    def test_input_poscar_is_not_modified(self):
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "input.vasp"
            self._write_poscar(source, self.frac, self.lattice)
            before = hashlib.sha256(source.read_bytes()).hexdigest()

            assign_sublattice(
                self.frac,
                self.lattice,
                self.shape,
                origin=np.zeros(3),
            )

            after = hashlib.sha256(source.read_bytes()).hexdigest()

        self.assertEqual(before, after)


if __name__ == "__main__":
    unittest.main()
