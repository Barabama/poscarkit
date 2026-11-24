import sys
import io
import unittest
import tempfile
import shutil
from pathlib import Path
from unittest.mock import patch

from src.cli.poscarkit import (
    main,
    cmd_help,
    cmd_supercell,
    cmd_modeling,
    cmd_compare,
    cmd_merge,
    cmd_separate,
    cmd_countcn,
    cmd_slice,
    cmd_slice_to_countcn,
    cmd_surface,
)
import argparse

poscar_content = """SYSTEM=Au1Cu3-FCC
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

poscar_content2 = """SYSTEM=Au1Cu3-FCC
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

poscar_content3 = """SYSTEM=Au1Cu3-FCC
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


class TestCLI(unittest.TestCase):
    """Test CLI commands."""

    def setUp(self):
        """Set up test fixtures."""
        self.test_dir = Path(tempfile.mkdtemp())
        self.poscar_file = self.test_dir / "POSCAR.vasp"
        with open(self.poscar_file, "w") as f:
            f.write(poscar_content)
        self.poscar_file2 = self.test_dir / "POSCAR2.vasp"
        with open(self.poscar_file2, "w") as f:
            f.write(poscar_content2)
        self.poscar_file3 = self.test_dir / "POSCAR3.vasp"
        with open(self.poscar_file3, "w") as f:
            f.write(poscar_content3)

    def tearDown(self):
        """Clean up test fixtures."""
        shutil.rmtree(self.test_dir, ignore_errors=True)

    def test_cmd_help(self):
        """Test help command."""
        with patch("sys.stdout", new=io.StringIO()) as fake_out:
            cmd_help(argparse.Namespace())
            output = fake_out.getvalue()
            self.assertIn("POSCARKIT", output)
            self.assertIn("help", output)
            self.assertIn("modeling", output)
            self.assertIn("supercell", output)
            self.assertIn("EXAMPLES", output)

    def test_cmd_supercell(self):
        """Test supercell command."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            poscar=str(self.poscar_file), outdir=str(outdir), factors=[2, 2, 2], by_ase=False
        )

        cmd_supercell(args)

        expected_file = outdir / "Au1Cu3-supercell-2x2x2.vasp"
        self.assertTrue(
            expected_file.exists(), f"Supercell file {expected_file} should be created"
        )

    def test_cmd_supercell_with_ase(self):
        """Test supercell command with ASE."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            poscar=str(self.poscar_file), outdir=str(outdir), factors=[2, 2, 2], by_ase=True
        )

        cmd_supercell(args)

        expected_file = outdir / "Au1Cu3-supercell-2x2x2.vasp"
        self.assertTrue(
            expected_file.exists(), f"Supercell file {expected_file} should be created with ASE"
        )

    def test_cmd_supercell_invalid_poscar(self):
        """Test supercell command with invalid POSCAR file."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            poscar=str(self.test_dir / "nonexistent.vasp"),
            outdir=str(outdir),
            factors=[2, 2, 2],
            by_ase=False,
        )

        exit_code = cmd_supercell(args)
        self.assertEqual(exit_code, 1)

    def test_cmd_modeling(self):
        """Test modeling command."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            name="test_modeling",
            poscar=str(self.poscar_file),
            outdir=str(outdir),
            factors=[2, 2, 2],
            phase=None,
            config=None,
            seeds=[42],
            batch_size=1,
            enable_sqs=False,
            iterations=10000000,
        )

        cmd_modeling(args)

        expected_dir = outdir / "test_modeling"
        self.assertTrue(
            expected_dir.exists(), f"Modeling directory {expected_dir} should be created"
        )

        vasp_files = list(expected_dir.glob("*.vasp"))
        self.assertGreater(len(vasp_files), 0, "At least one VASP file should be generated")

    def test_cmd_modeling_with_seeds(self):
        """Test modeling command with multiple seeds."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            name="test_modeling_seeds",
            poscar=str(self.poscar_file),
            outdir=str(outdir),
            factors=[2, 2, 2],
            phase=None,
            config=None,
            seeds=[1, 2, 3],
            batch_size=1,
            enable_sqs=False,
            iterations=10000000,
        )

        cmd_modeling(args)

        expected_dir = outdir / "test_modeling_seeds"
        self.assertTrue(
            expected_dir.exists(), f"Modeling directory {expected_dir} should be created"
        )

        vasp_files = list(expected_dir.glob("*.vasp"))
        self.assertGreater(len(vasp_files), 0, "At least one VASP file should be generated")

    def test_cmd_modeling_missing_poscar_and_config(self):
        """Test modeling command with missing POSCAR and config."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            name="test_modeling",
            poscar=None,
            outdir=str(outdir),
            factors=[2, 2, 2],
            phase=None,
            config=None,
            seeds=[42],
            batch_size=1,
            enable_sqs=False,
            iterations=10000000,
        )

        exit_code = cmd_modeling(args)
        self.assertEqual(exit_code, 1)

    def test_cmd_modeling_invalid_poscar(self):
        """Test modeling command with invalid POSCAR file."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            name="test_modeling",
            poscar=str(self.test_dir / "nonexistent.vasp"),
            outdir=str(outdir),
            factors=[2, 2, 2],
            phase=None,
            config=None,
            seeds=[42],
            batch_size=1,
            enable_sqs=False,
            iterations=10000000,
        )

        exit_code = cmd_modeling(args)
        self.assertEqual(exit_code, 1)

    @patch("sys.argv", ["poscarkit", "help"])
    def test_main_help_command(self):
        """Test main function with help command."""
        with patch("sys.stdout", new=io.StringIO()) as fake_out:
            main()
            output = fake_out.getvalue()
            self.assertIn("POSCARKIT", output)

    @patch("sys.argv", ["poscarkit"])
    def test_main_no_command(self):
        """Test main function with no command."""
        with patch("sys.stdout", new=io.StringIO()) as fake_out:
            exit_code = main()
            self.assertEqual(exit_code, 0)
            output = fake_out.getvalue()
            self.assertIn("usage:", output)

    def test_cmd_compare_identical(self):
        """Test compare command with identical structures."""
        args = argparse.Namespace(poscar1=str(self.poscar_file), poscar2=str(self.poscar_file))

        cmd_compare(args)

    def test_cmd_compare_different(self):
        """Test compare command with different structures."""
        args = argparse.Namespace(poscar1=str(self.poscar_file), poscar2=str(self.poscar_file2))

        cmd_compare(args)

    def test_cmd_compare_invalid_poscar1(self):
        """Test compare command with invalid first POSCAR file."""
        args = argparse.Namespace(
            poscar1=str(self.test_dir / "nonexistent1.vasp"), poscar2=str(self.poscar_file)
        )

        exit_code = cmd_compare(args)
        self.assertEqual(exit_code, 1)

    def test_cmd_compare_invalid_poscar2(self):
        """Test compare command with invalid second POSCAR file."""
        args = argparse.Namespace(
            poscar1=str(self.poscar_file), poscar2=str(self.test_dir / "nonexistent2.vasp")
        )

        exit_code = cmd_compare(args)
        self.assertEqual(exit_code, 1)

    def test_cmd_merge(self):
        """Test merge command."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            poscars=[str(self.poscar_file), str(self.poscar_file3)], outdir=str(outdir)
        )

        cmd_merge(args)

        expected_file = outdir / "POSCAR-merged-POSCAR-POSCAR3.vasp"
        self.assertTrue(
            expected_file.exists(), f"Merged file {expected_file} should be created"
        )

    def test_cmd_merge_invalid_poscar1(self):
        """Test merge command with invalid first POSCAR file."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            poscars=[str(self.test_dir / "nonexistent1.vasp"), str(self.poscar_file)],
            outdir=str(outdir),
        )

        exit_code = cmd_merge(args)
        self.assertEqual(exit_code, 1)

    def test_cmd_merge_invalid_poscar2(self):
        """Test merge command with invalid second POSCAR file."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            poscars=[str(self.poscar_file), str(self.test_dir / "nonexistent2.vasp")],
            outdir=str(outdir),
        )

        exit_code = cmd_merge(args)
        self.assertEqual(exit_code, 1)

    def test_cmd_separate_by_note(self):
        """Test separate command by note."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(poscar=str(self.poscar_file), key="note", outdir=str(outdir))

        cmd_separate(args)

        group1_file = outdir / "POSCAR-group-1a-Au.vasp"
        group2_file = outdir / "POSCAR-group-3c-Cu.vasp"
        self.assertTrue(group1_file.exists(), f"Group file {group1_file} should be created")
        self.assertTrue(group2_file.exists(), f"Group file {group2_file} should be created")

    def test_cmd_separate_by_symbol(self):
        """Test separate command by symbol."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            poscar=str(self.poscar_file), key="symbol", outdir=str(outdir)
        )

        cmd_separate(args)

        au_file = outdir / "POSCAR-group-Au.vasp"
        cu_file = outdir / "POSCAR-group-Cu.vasp"
        self.assertTrue(au_file.exists(), f"Group file {au_file} should be created")
        self.assertTrue(cu_file.exists(), f"Group file {cu_file} should be created")

    def test_cmd_separate_invalid_poscar(self):
        """Test separate command with invalid POSCAR file."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            poscar=str(self.test_dir / "nonexistent.vasp"), key="note", outdir=str(outdir)
        )

        exit_code = cmd_separate(args)
        self.assertEqual(exit_code, 1)

    # ------------------------------------------------------------------ #
    #  Count CN                                                          #
    # ------------------------------------------------------------------ #

    def test_cmd_countcn(self):
        """Test countcn command with KDTree backend."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            name="test_countcn",
            poscar=str(self.poscar_file),
            outdir=str(outdir),
            cutoff_mult=1.1,
            parallel=2,
            by_ase=False,
            pbc=False,
        )
        cmd_countcn(args)
        self.assertTrue(outdir.exists())
        self.assertGreater(len(list(outdir.rglob("*.csv"))), 0)

    def test_cmd_countcn_ase(self):
        """Test countcn command with ASE backend."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            name="test_countcn_ase",
            poscar=str(self.poscar_file),
            outdir=str(outdir),
            cutoff_mult=1.1,
            parallel=2,
            by_ase=True,
            pbc=False,
        )
        cmd_countcn(args)
        self.assertTrue(outdir.exists())

    def test_cmd_countcn_pbc(self):
        """Test countcn command with PBC enabled."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            name="test_countcn_pbc",
            poscar=str(self.poscar_file),
            outdir=str(outdir),
            cutoff_mult=1.1,
            parallel=2,
            by_ase=False,
            pbc=True,
        )
        cmd_countcn(args)
        self.assertTrue(outdir.exists())

    def test_cmd_countcn_invalid_poscar(self):
        """Test countcn command with invalid POSCAR file."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            name="test_countcn",
            poscar=str(self.test_dir / "nonexistent.vasp"),
            outdir=str(outdir),
            cutoff_mult=1.1,
            parallel=2,
            by_ase=False,
            pbc=False,
        )
        exit_code = cmd_countcn(args)
        self.assertEqual(exit_code, 1)

    # ------------------------------------------------------------------ #
    #  Slice                                                             #
    # ------------------------------------------------------------------ #

    def test_cmd_slice(self):
        """Test slice command."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            name="test_slice",
            poscar=str(self.poscar_file),
            outdir=str(outdir),
            miller_index=[1, 1, 1],
        )
        cmd_slice(args)
        self.assertTrue(outdir.exists())
        self.assertGreater(len(list(outdir.rglob("*.vasp"))), 0)

    def test_cmd_slice_invalid_poscar(self):
        """Test slice command with invalid POSCAR file."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            name="test_slice",
            poscar=str(self.test_dir / "nonexistent.vasp"),
            outdir=str(outdir),
            miller_index=[1, 1, 1],
        )
        exit_code = cmd_slice(args)
        self.assertEqual(exit_code, 1)

    # ------------------------------------------------------------------ #
    #  Slice to CountCN                                                  #
    # ------------------------------------------------------------------ #

    def test_cmd_slice_to_countcn(self):
        """Test slice-to-countcn command."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            name="test_slice_to_countcn",
            poscar=str(self.poscar_file),
            outdir=str(outdir),
            miller_index=[0, 0, 1],
            pbc=False,
            by_ase=False,
        )
        cmd_slice_to_countcn(args)
        self.assertTrue(outdir.exists())

    def test_cmd_slice_to_countcn_invalid_poscar(self):
        """Test slice-to-countcn command with invalid POSCAR file."""
        outdir = self.test_dir / "output"
        args = argparse.Namespace(
            name="test_slice_to_countcn",
            poscar=str(self.test_dir / "nonexistent.vasp"),
            outdir=str(outdir),
            miller_index=[0, 0, 1],
            pbc=False,
            by_ase=False,
        )
        exit_code = cmd_slice_to_countcn(args)
        self.assertEqual(exit_code, 1)

    # ------------------------------------------------------------------ #
    #  Surface                                                           #
    # ------------------------------------------------------------------ #

    def _make_large_fcc_fixture(self, path):
        """Build a 3x3x3 FCC bulk supercell for surface slab testing."""
        from ase.build import bulk
        import numpy as np
        from src.modeling.base import SimplePoscar, Struct, Atom

        atoms = bulk("Au", "fcc", a=4.08, cubic=True)
        atoms = atoms * (3, 3, 3)
        cell = np.array(atoms.get_cell())
        pos = atoms.get_positions()
        syms = atoms.get_chemical_symbols()
        atom_list = [
            Atom(i, sym, np.array(coord), note=f"site-{sym}",
                 constr=["T", "T", "T"])
            for i, (sym, coord) in enumerate(zip(syms, pos))
        ]
        struct = Struct(cell=cell, is_direct=False, atom_list=atom_list)
        SimplePoscar.write_poscar(path, struct, "FCC bulk 3x3x3")
        return path

    def test_cmd_surface(self):
        """Test surface command with 3x3x3 FCC bulk."""
        outdir = self.test_dir / "output"
        large_poscar = self.test_dir / "bulk_fcc_333.vasp"
        if not large_poscar.exists():
            self._make_large_fcc_fixture(large_poscar)
        args = argparse.Namespace(
            poscar=str(large_poscar),
            miller=[1, 0, 0],
            layers=3,
            vacuum=15.0,
            fix_layers=None,
            fix_z_only=False,
            outdir=str(outdir),
            name="test_surface",
            precision=2,
        )
        cmd_surface(args)
        self.assertTrue(outdir.exists())
        self.assertGreater(len(list(outdir.rglob("*.vasp"))), 0)

    # ------------------------------------------------------------------ #
    #  Import to Model                                                   #
    # ------------------------------------------------------------------ #

    def _run_public_cli(self, *args):
        import os
        import subprocess

        repo_root = Path(__file__).resolve().parents[2]
        env = os.environ.copy()
        env["PYTHONPATH"] = os.pathsep.join(
            part for part in (str(repo_root), env.get("PYTHONPATH", "")) if part
        )
        return subprocess.run(
            [sys.executable, str(repo_root / "main.py"), *map(str, args)],
            cwd=self.test_dir,
            env=env,
            text=True,
            capture_output=True,
            timeout=120,
        )

    def _write_import_fixture(self):
        config_path = self.test_dir / "import-config.toml"
        config_path.write_text(
            """\
[FCC]
cell = [3.774, 3.774, 3.774]
1a.atoms = ["Al", [[0, 0, 0]]]
3c.atoms = ["Ti", [[0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]]]

[FCC.1a.sofs]
Al = 1.0

[FCC.3c.sofs]
Ti = 1.0
""",
            encoding="utf-8",
        )
        data_path = self.test_dir / "import-data.csv"
        data_path.write_text(
            "T,AL,TI,AL#2,TI#2\n"
            "1000,1.0,0.0,0.1666666667,0.8333333333\n",
            encoding="utf-8",
        )
        return data_path, config_path

    def test_cmd_import_to_model_print(self):
        """The public command emits clean, parseable JSON."""
        import json

        data_path, config_path = self._write_import_fixture()
        result = self._run_public_cli(
            "import-to-model",
            "--csv",
            data_path,
            "--config",
            config_path,
            "--phase",
            "fcc",
            "--temperatures",
            "1000",
            "--output",
            "print",
        )

        self.assertEqual(result.returncode, 0, result.stderr)
        payload = json.loads(result.stdout)
        self.assertIsInstance(payload, dict)
        self.assertEqual(payload["T"], 1000.0)
        self.assertEqual(payload["sofs"]["1a"], {"Al": 1.0})
        self.assertAlmostEqual(payload["sofs"]["3c"]["Al"], 1 / 6)

    def test_cmd_import_to_model_invalid_csv(self):
        """Test import-to-model with missing CSV file."""
        _, config_path = self._write_import_fixture()
        missing_csv = self.test_dir / "nonexistent.csv"
        result = self._run_public_cli(
            "import-to-model",
            "--csv",
            missing_csv,
            "--config",
            config_path,
            "--phase",
            "fcc",
            "--temperatures",
            "1000",
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("CSV/XLSX file not found", result.stderr)
        self.assertIn(missing_csv.name, result.stderr)

    # ------------------------------------------------------------------ #
    #  Thermo                                                            #
    # ------------------------------------------------------------------ #

    def _write_thermo_fixture(self):
        data_path = self.test_dir / "thermo-data.csv"
        data_path.write_text(
            "T,AL,TI,AL#2,TI#2\n"
            "1000,1.0,0.0,0.0,1.0\n"
            "2000,0.25,0.75,0.25,0.75\n",
            encoding="utf-8",
        )
        tdb_path = self.test_dir / "thermo-data.tdb"
        tdb_path.write_text(
            """\
PARAMETER G(FCC,AL:AL;0) 1.00 1000+2*T; 6000 N REF0 !
PARAMETER G(FCC,AL:TI;0) 1.00 2000+2*T; 6000 N REF0 !
PARAMETER G(FCC,TI:AL;0) 1.00 3000+2*T; 6000 N REF0 !
PARAMETER G(FCC,TI:TI;0) 1.00 6000+2*T; 6000 N REF0 !
PHASE FCC % 2 0.25 0.75 !
""",
            encoding="utf-8",
        )
        return data_path, tdb_path

    def test_cmd_thermo_invalid_data(self):
        """Test thermo command with missing data file."""
        _, tdb_path = self._write_thermo_fixture()
        missing_data = self.test_dir / "nonexistent.xlsx"
        result = self._run_public_cli(
            "thermo",
            "--data",
            missing_data,
            "--tdb",
            tdb_path,
            "--outdir",
            self.test_dir / "output",
            "--name",
            "test_thermo",
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Data file not found", result.stderr)
        self.assertIn(missing_data.name, result.stderr)

    def test_cmd_thermo_invalid_tdb(self):
        """Test thermo command with missing TDB file."""
        data_path, _ = self._write_thermo_fixture()
        missing_tdb = self.test_dir / "nonexistent.tdb"
        result = self._run_public_cli(
            "thermo",
            "--data",
            data_path,
            "--tdb",
            missing_tdb,
            "--outdir",
            self.test_dir / "output",
            "--name",
            "test_thermo",
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("TDB file not found", result.stderr)
        self.assertIn(missing_tdb.name, result.stderr)


if __name__ == "__main__":
    unittest.main()
