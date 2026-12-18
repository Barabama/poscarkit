import tempfile
import unittest
import hashlib
import os
from pathlib import Path
from unittest.mock import patch

import numpy as np

from src.modeling.base import Struct, Atom, SimplePoscar


poscar1 = """SYSTEM=Structure1
 1.0000000000000000
    3.7740000000000000    0.0000000000000000    0.0000000000000000
    0.0000000000000000    3.7740000000000000    0.0000000000000000
    0.0000000000000000    0.0000000000000000    3.7740000000000000
  Au  Cu
   1   3
Selective dynamics
Direct
 0.0000000000000000 0.0000000000000000 0.0000000000000000 T T T # 1a-Au-#1
 0.0000000000000000 0.5000000000000000 0.5000000000000000 T T T # 3c-Cu-#1
 0.5000000000000000 0.0000000000000000 0.5000000000000000 T T T # 3c-Cu-#2
 0.5000000000000000 0.5000000000000000 0.0000000000000000 T T T # 3c-Cu-#3
"""

poscar2 = """SYSTEM=Structure2
 1.0000000000000000
    3.7740000000000000    0.0000000000000000    0.0000000000000000
    0.0000000000000000    3.7740000000000000    0.0000000000000000
    0.0000000000000000    0.0000000000000000    3.7740000000000000
  Au  Cu
   1   3
Selective dynamics
Direct
 0.0000000000000000 0.0000000000000000 0.0000000000000000 T T T # 1a-Au-#1
 0.0000000000000000 0.5000000000000000 0.5000000000000000 T T T # 3c-Cu-#1
 0.5000000000000000 0.0000000000000000 0.5000000000000000 T T T # 3c-Cu-#2
 0.5000000000000000 0.5000000000000000 0.0000000000000000 T T T # 3c-Cu-#3
"""

poscar3 = """SYSTEM=Structure3
 1.0000000000000000
    3.7740000000000000    0.0000000000000000    0.0000000000000000
    0.0000000000000000    3.7740000000000000    0.0000000000000000
    0.0000000000000000    0.0000000000000000    3.7740000000000000
  Au  Cu
   1   3
Selective dynamics
Direct
 0.0000000000000000 0.0000000000000000 0.0000000000000000 T T T # 1a-Au-#1
 0.0000000000000000 0.5000000000000000 0.5000000000000000 T T T # 3c-Cu-#1
 0.5000000000000000 0.0000000000000000 0.5000000000000000 T T T # 3c-Cu-#2
 0.5000000000000000 0.5000000000000000 0.2500000000000000 T T T # 3c-Cu-#3
"""

poscar4 = """SYSTEM=Structure4
 1.0000000000000000
    3.7740000000000000    0.0000000000000000    0.0000000000000000
    0.0000000000000000    3.7740000000000000    0.0000000000000000
    0.0000000000000000    0.0000000000000000    3.7740000000000000
  Au  Cu
   2   2
Selective dynamics
Direct
 0.0000000000000000 0.0000000000000000 0.0000000000000000 T T T # 1a-Au-#1
 0.0000000000000000 0.5000000000000000 0.5000000000000000 T T T # 3c-Cu-#1
 0.5000000000000000 0.0000000000000000 0.5000000000000000 T T T # 3c-Cu-#2
 0.5000000000000000 0.5000000000000000 0.0000000000000000 T T T # 1a-Au-#2
"""

poscar5 = """SYSTEM=Structure5
 1.0000000000000000
    3.7740000000000000    0.0000000000000000    0.0000000000000000
    0.0000000000000000    3.7740000000000000    0.0000000000000000
    0.0000000000000000    0.0000000000000000    3.7740000000000000
  Au  Cu
   2   2
Selective dynamics
Direct
 0.0000000000000000 0.0000000000000000 0.0000000000000000 T T T # 1a-Au-#1
 0.0000000000000000 0.5000000000000000 0.5000000000000000 T T T # 3c-Cu-#1
 0.5000000000000000 0.0000000000000000 0.5000000000000000 T T T # 3c-Cu-#2
 0.5000000000000000 0.5000000000000000 0.0000000000000000 T T T # 3c-Cu-#2
"""


class TestSimplePoscar(unittest.TestCase):
    def test_scaled_cartesian_to_direct_preserves_each_atom(self):
        source = "fixture\n2\n1 0 0\n0 1 0\n0 0 1\nAl Ni\n1 1\nCartesian\n0 0 0\n.25 .5 .75\n"
        with tempfile.TemporaryDirectory() as folder:
            for direct in (True, False):
                output = Path(folder) / f"POSCAR-{direct}"
                SimplePoscar.write_poscar(output, SimplePoscar.read_poscar(source), is_direct=direct)
                structure = SimplePoscar.read_poscar(output)
                self.assertEqual(structure.symbols, ["Al", "Ni"])
                np.testing.assert_allclose(structure.get_coords(False), [[0, 0, 0], [.5, 1, 1.5]])
            with self.assertRaisesRegex(ValueError, "non-finite"):
                SimplePoscar.read_poscar(source.replace(".25", "nan"))

    def test_write_refuses_existing_file_and_dangling_symlink(self):
        struct = SimplePoscar.read_poscar(poscar1)
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            existing = root / "existing.vasp"
            sentinel = b"caller-owned POSCAR\n"
            existing.write_bytes(sentinel)
            digest = hashlib.sha256(existing.read_bytes()).hexdigest()
            with self.assertRaisesRegex(FileExistsError, "Refusing to overwrite"):
                SimplePoscar.write_poscar(existing, struct)
            self.assertEqual(hashlib.sha256(existing.read_bytes()).hexdigest(), digest)

            dangling = root / "dangling.vasp"
            missing_target = root / "missing-target.vasp"
            try:
                dangling.symlink_to(missing_target)
            except OSError as exc:
                self.skipTest(f"Cannot create symlink on this platform: {exc}")
            link_text = dangling.readlink()
            with self.assertRaisesRegex(FileExistsError, "Refusing to overwrite"):
                SimplePoscar.write_poscar(dangling, struct)
            self.assertTrue(dangling.is_symlink())
            self.assertEqual(dangling.readlink(), link_text)
            self.assertFalse(missing_target.exists())

    def test_write_failure_after_staging_preserves_racing_sentinel(self):
        struct = SimplePoscar.read_poscar(poscar1)
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            output = root / "racing.vasp"
            sentinel = b"created after staging\n"
            real_link = os.link

            def create_sentinel_then_link(source, destination):
                Path(destination).write_bytes(sentinel)
                real_link(source, destination)

            with patch("src.modeling.base.os.link", side_effect=create_sentinel_then_link):
                with self.assertRaises(FileExistsError):
                    SimplePoscar.write_poscar(output, struct)
            self.assertEqual(output.read_bytes(), sentinel)
            self.assertEqual(list(root.glob(".*.tmp")), [])

    def test_read_write_preserves_coincident_atoms_and_rejects_truncation(self):
        coincident = poscar1.replace(
            "0.5000000000000000 0.5000000000000000 0.0000000000000000",
            "0.0000000000000000 0.0000000000000000 0.0000000000000000",
        )
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / "input.vasp"
            path.write_text(coincident, encoding="utf-8")
            structure = SimplePoscar.read_poscar(path)
            self.assertEqual(len(structure), 4)
            output = Path(temp_dir) / "roundtrip.vasp"
            SimplePoscar.write_poscar(output, structure)
            self.assertEqual(len(SimplePoscar.read_poscar(output)), 4)
            path.write_text("\n".join(coincident.splitlines()[:-1]), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Truncated POSCAR"):
                SimplePoscar.read_poscar(path)

    def test_merge_rejects_different_cells(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            first, second = root / "one.vasp", root / "two.vasp"
            first.write_text(poscar1, encoding="utf-8")
            second.write_text(poscar1.replace("3.7740000000000000", "4.0000000000000000"), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "different cells"):
                SimplePoscar.merge_poscar([first, second], root)

    def test_compare_poscar_identical(self):
        """Test comparing two identical POSCAR files."""
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)

            poscar1_file = temp_path / "POSCAR1.vasp"
            poscar2_file = temp_path / "POSCAR2.vasp"

            poscar1_file.write_text(poscar1)
            poscar2_file.write_text(poscar2)

            struct1 = SimplePoscar.read_poscar(poscar1_file)
            struct2 = SimplePoscar.read_poscar(poscar2_file)

            flag, msg = struct1.compare(struct2)
            self.assertTrue(flag, "Identical structures should be equal")

    def test_compare_poscar_different_coords(self):
        """Test comparing two POSCAR files with different coordinates."""
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)

            poscar1_file = temp_path / "POSCAR1.vasp"
            poscar3_file = temp_path / "POSCAR3.vasp"

            poscar1_file.write_text(poscar1)
            poscar3_file.write_text(poscar3)

            struct1 = SimplePoscar.read_poscar(poscar1_file)
            struct3 = SimplePoscar.read_poscar(poscar3_file)

            flag, msg = struct1.compare(struct3)
            self.assertFalse(flag, "Structures with different coordinates should not be equal")

    def test_compare_poscar_different_symbols(self):
        """Test comparing two POSCAR files with different symbol counts."""
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)

            poscar1_file = temp_path / "POSCAR1.vasp"
            poscar4_file = temp_path / "POSCAR4.vasp"

            poscar1_file.write_text(poscar1)
            poscar4_file.write_text(poscar4)

            struct1 = SimplePoscar.read_poscar(poscar1_file)
            struct4 = SimplePoscar.read_poscar(poscar4_file)

            flag, msg = struct1.compare(struct4)
            self.assertFalse(
                flag, "Structures with different symbol counts should not be equal"
            )

    def test_merge_poscar(self):
        """Test merging multiple POSCAR files."""
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)

            # 创建两个具有不同坐标的 POSCAR 文件
            # POSCAR 1: 原始结构
            poscar1_content = """SYSTEM=Structure1
 1.0000000000000000
    3.7740000000000000    0.0000000000000000    0.0000000000000000
    0.0000000000000000    3.7740000000000000    0.0000000000000000
    0.0000000000000000    0.0000000000000000    3.7740000000000000
  Au  Cu
   1   3
Selective dynamics
Direct
 0.0000000000000000 0.0000000000000000 0.0000000000000000 T T T # 1a-Au-#1
 0.0000000000000000 0.5000000000000000 0.5000000000000000 T T T # 3c-Cu-#1
 0.5000000000000000 0.0000000000000000 0.5000000000000000 T T T # 3c-Cu-#2
 0.5000000000000000 0.5000000000000000 0.0000000000000000 T T T # 3c-Cu-#3
"""

            # POSCAR 2: 具有完全不同坐标的结构
            poscar2_content = """SYSTEM=Structure2
 1.0000000000000000
    3.7740000000000000    0.0000000000000000    0.0000000000000000
    0.0000000000000000    3.7740000000000000    0.0000000000000000
    0.0000000000000000    0.0000000000000000    3.7740000000000000
  Ag  Ni
   2   2
Selective dynamics
Direct
 0.2500000000000000 0.2500000000000000 0.2500000000000000 T T T # 1a-Ag-#1
 0.2500000000000000 0.7500000000000000 0.7500000000000000 T T T # 3c-Ni-#1
 0.7500000000000000 0.2500000000000000 0.7500000000000000 T T T # 3c-Ni-#2
 0.7500000000000000 0.7500000000000000 0.2500000000000000 T T T # 1a-Ag-#2
"""

            poscar1_file = temp_path / "POSCAR1.vasp"
            poscar2_file = temp_path / "POSCAR2.vasp"

            poscar1_file.write_text(poscar1_content)
            poscar2_file.write_text(poscar2_content)

            struct1 = SimplePoscar.read_poscar(poscar1_file)
            struct2 = SimplePoscar.read_poscar(poscar2_file)

            initial_atoms = len(struct1) + len(struct2)

            merged_file = SimplePoscar.merge_poscar([poscar1_file, poscar2_file], temp_path)

            expected_merged_file = temp_path / "POSCAR-merged-POSCAR1-POSCAR2.vasp"
            self.assertEqual(
                merged_file,
                expected_merged_file,
                "Returned file path should match expected path",
            )
            self.assertTrue(merged_file.exists(), "Merged file should be created")

            merged_struct = SimplePoscar.read_poscar(merged_file)
            self.assertEqual(
                len(merged_struct),
                initial_atoms,
                f"Merged structure should have {initial_atoms} atoms",
            )

    def test_merge_multiple_poscars(self):
        """Test merging more than two POSCAR files."""
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)

            poscar1_content = """SYSTEM=Structure1
 1.0000000000000000
    3.7740000000000000    0.0000000000000000    0.0000000000000000
    0.0000000000000000    3.7740000000000000    0.0000000000000000
    0.0000000000000000    0.0000000000000000    3.7740000000000000
  Au
   1
Selective dynamics
Direct
 0.0000000000000000 0.0000000000000000 0.0000000000000000 T T T # 1a-Au-#1
"""

            poscar2_content = """SYSTEM=Structure2
 1.0000000000000000
    3.7740000000000000    0.0000000000000000    0.0000000000000000
    0.0000000000000000    3.7740000000000000    0.0000000000000000
    0.0000000000000000    0.0000000000000000    3.7740000000000000
  Ag
   1
Selective dynamics
Direct
 0.5000000000000000 0.5000000000000000 0.5000000000000000 T T T # 1a-Ag-#1
"""

            poscar3_content = """SYSTEM=Structure3
 1.0000000000000000
    3.7740000000000000    0.0000000000000000    0.0000000000000000
    0.0000000000000000    3.7740000000000000    0.0000000000000000
    0.0000000000000000    0.0000000000000000    3.7740000000000000
  Cu
   1
Selective dynamics
Direct
 0.2500000000000000 0.2500000000000000 0.2500000000000000 T T T # 1a-Cu-#1
"""

            poscar1_file = temp_path / "POSCAR1.vasp"
            poscar2_file = temp_path / "POSCAR2.vasp"
            poscar3_file = temp_path / "POSCAR3.vasp"

            poscar1_file.write_text(poscar1_content)
            poscar2_file.write_text(poscar2_content)
            poscar3_file.write_text(poscar3_content)

            merged_file = SimplePoscar.merge_poscar(
                [poscar1_file, poscar2_file, poscar3_file], temp_path
            )

            expected_merged_file = temp_path / "POSCAR-merged-POSCAR1-POSCAR2-POSCAR3.vasp"
            self.assertEqual(merged_file, expected_merged_file)
            self.assertTrue(merged_file.exists())

            merged_struct = SimplePoscar.read_poscar(merged_file)
            self.assertEqual(len(merged_struct), 3, "Merged structure should have 3 atoms")

    def test_separate_poscar_by_note(self):
        """Test separating a POSCAR file by note."""
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)

            poscar1_file = temp_path / "POSCAR1.vasp"
            poscar1_file.write_text(poscar1)

            struct = SimplePoscar.read_poscar(poscar1_file)
            initial_atoms = len(struct)

            separated_files = SimplePoscar.separate_poscar(poscar1_file, temp_path, key="note")

            group1_file = temp_path / "POSCAR-group-1a-Au.vasp"
            group2_file = temp_path / "POSCAR-group-3c-Cu.vasp"

            self.assertEqual(len(separated_files), 2, "Should return exactly 2 separated files")
            self.assertIn(
                group1_file, separated_files, "Group 1a-Au file should be in returned list"
            )
            self.assertIn(
                group2_file, separated_files, "Group 3c-Cu file should be in returned list"
            )
            for file in separated_files:
                self.assertTrue(file.exists(), f"Returned file {file} should exist")

            self.assertTrue(group1_file.exists(), "Group 1a-Au file should be created")
            self.assertTrue(group2_file.exists(), "Group 3c-Cu file should be created")

            group1_struct = SimplePoscar.read_poscar(group1_file)
            group2_struct = SimplePoscar.read_poscar(group2_file)

            total_separated = len(group1_struct) + len(group2_struct)
            self.assertEqual(
                total_separated,
                initial_atoms,
                f"Total separated atoms should be {initial_atoms}",
            )

    def test_separate_poscar_by_symbol(self):
        """Test separating a POSCAR file by symbol."""
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_path = Path(temp_dir)

            poscar1_file = temp_path / "POSCAR1.vasp"
            poscar1_file.write_text(poscar1)

            struct = SimplePoscar.read_poscar(poscar1_file)
            initial_atoms = len(struct)

            separated_files = SimplePoscar.separate_poscar(
                poscar1_file, temp_path, key="symbol"
            )

            au_file = temp_path / "POSCAR-group-Au.vasp"
            cu_file = temp_path / "POSCAR-group-Cu.vasp"

            self.assertEqual(len(separated_files), 2, "Should return exactly 2 separated files")
            self.assertIn(au_file, separated_files, "Au group file should be in returned list")
            self.assertIn(cu_file, separated_files, "Cu group file should be in returned list")
            for file in separated_files:
                self.assertTrue(file.exists(), f"Returned file {file} should exist")

            self.assertTrue(au_file.exists(), "Au group file should be created")
            self.assertTrue(cu_file.exists(), "Cu group file should be created")

            au_struct = SimplePoscar.read_poscar(au_file)
            cu_struct = SimplePoscar.read_poscar(cu_file)

            self.assertEqual(len(au_struct), 1, "Au group should have 1 atom")
            self.assertEqual(len(cu_struct), 3, "Cu group should have 3 atoms")

            total_separated = len(au_struct) + len(cu_struct)
            self.assertEqual(
                total_separated,
                initial_atoms,
                f"Total separated atoms should be {initial_atoms}",
            )


class TestBridgeRoundtrip(unittest.TestCase):
    """Test Struct <-> Atoms conversion preserves custom fields."""

    def test_struct_atoms_roundtrip(self):
        """Struct -> Atoms -> Struct preserves note, constr, meta."""
        cell = np.array([[4.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.0, 0.0, 4.0]])

        atoms = [
            Atom(0, "Au", np.array([0.0, 0.0, 0.0]),
                 constr=["T", "T", "T"], note="1a-Au", meta="s01"),
            Atom(1, "Cu", np.array([0.5, 0.5, 0.5]),
                 constr=["T", "T", "T"], note="3c-Cu", meta="s02"),
            Atom(2, "Cu", np.array([0.0, 0.5, 0.5]),
                 constr=["F", "F", "F"], note="3c-Cu", meta="s03"),
        ]
        original = Struct(cell=cell, is_direct=True, atom_list=atoms)

        ase_atoms = SimplePoscar.struct2atoms(original)
        restored = SimplePoscar.atoms2struct(ase_atoms)

        self.assertEqual(len(restored), len(original))

        for i, (orig, rest) in enumerate(zip(original, restored)):
            self.assertEqual(rest.symbol, orig.symbol,
                             f"Atom {i}: symbol mismatch")
            np.testing.assert_array_almost_equal(
                rest.coord, orig.coord,
                err_msg=f"Atom {i}: coord mismatch")
            self.assertEqual(rest.note, orig.note,
                             f"Atom {i}: note mismatch {rest.note} != {orig.note}")
            self.assertEqual(rest.meta, orig.meta,
                             f"Atom {i}: meta mismatch")
            self.assertEqual(rest.constr, orig.constr,
                             f"Atom {i}: constr mismatch {rest.constr} != {orig.constr}")

    def test_struct_atoms_roundtrip_no_constraints(self):
        """Round-trip works when atoms have no constraints set."""
        cell = np.array([[3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 3.0]])
        atoms = [
            Atom(0, "Fe", np.array([0.0, 0.0, 0.0]),
                 constr=[], note="1a-Fe", meta=None),
        ]
        original = Struct(cell=cell, is_direct=True, atom_list=atoms)
        ase_atoms = SimplePoscar.struct2atoms(original)
        restored = SimplePoscar.atoms2struct(ase_atoms)

        self.assertEqual(restored[0].note, "1a-Fe")
        self.assertEqual(restored[0].meta, None)
        self.assertEqual(restored[0].constr, ["T", "T", "T"])

    def test_struct2atoms_canonicalizes_uppercase_symbols(self):
        """struct2atoms title-cases all-caps symbols so ASE accepts them.

        Regression: POSCARs generated from Thermo-Calc / Pandat exports
        carry symbols like 'CO', 'CU', 'NI', which ASE rejects with a
        KeyError.  struct2atoms must canonicalize them to 'Co', 'Cu', 'Ni'.
        """
        cell = np.array([[4.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.0, 0.0, 4.0]])
        atoms = [
            Atom(0, "CO", np.array([0.0, 0.0, 0.0]), note="1a-CO", meta="s01"),
            Atom(1, "CU", np.array([0.5, 0.5, 0.5]), note="3c-CU", meta="s02"),
            Atom(2, "NI", np.array([0.0, 0.5, 0.5]), note="3c-NI", meta="s03"),
        ]
        struct = Struct(cell=cell, is_direct=True, atom_list=atoms)

        ase_atoms = SimplePoscar.struct2atoms(struct)
        self.assertEqual(ase_atoms.get_chemical_symbols(), ["Co", "Cu", "Ni"])

        # Round-trip back through atoms2struct also yields canonical symbols.
        restored = SimplePoscar.atoms2struct(ase_atoms)
        self.assertEqual(
            sorted(a.symbol for a in restored), ["Co", "Cu", "Ni"]
        )

    def test_atoms2struct_no_custom_arrays(self):
        """atoms2struct works on bare ASE Atoms with no custom arrays."""
        from ase import Atoms
        atoms = Atoms("Cu", positions=[[0, 0, 0]], cell=[3.6, 3.6, 3.6], pbc=True)
        struct = SimplePoscar.atoms2struct(atoms)

        self.assertEqual(len(struct), 1)
        self.assertEqual(struct[0].symbol, "Cu")
        self.assertEqual(struct[0].note, "")
        self.assertEqual(struct[0].constr, ["T", "T", "T"])
