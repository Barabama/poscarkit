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

    def test_help_survives_legacy_console_encoding(self):
        """A GBK console cannot encode '©'; help must still exit 0."""
        buffer = io.BytesIO()
        legacy = io.TextIOWrapper(buffer, encoding="gbk", errors="strict")
        try:
            with patch("sys.stdout", legacy):
                self.assertEqual(cmd_help(argparse.Namespace()), 0)
        finally:
            legacy.detach()
        self.assertIn(b"POSCARKIT", buffer.getvalue())

    def test_main_does_not_fail_on_unencodable_streams(self):
        """main() downgrades strict console encodings before printing help."""
        buffer = io.BytesIO()
        legacy = io.TextIOWrapper(buffer, encoding="gbk", errors="strict")
        try:
            with patch("sys.stdout", legacy):
                with patch("sys.argv", ["poscarkit", "help"]):
                    self.assertEqual(main(), 0)
        finally:
            legacy.detach()
        self.assertIn(b"POSCARKIT", buffer.getvalue())

    def test_cmd_supercell_both_backends(self):
        """Both the native and ASE backends write the same named supercell."""
        for by_ase in (False, True):
            with self.subTest(by_ase=by_ase):
                outdir = self.test_dir / f"output-supercell-{by_ase}"
                args = argparse.Namespace(
                    poscar=str(self.poscar_file), outdir=str(outdir),
                    factors=[2, 2, 2], by_ase=by_ase,
                )
                cmd_supercell(args)
                self.assertTrue((outdir / "Au1Cu3-supercell-2x2x2.vasp").exists())

    def test_cmd_modeling_writes_supercell_and_one_file_per_seed(self):
        """Each requested seed adds one shuffled POSCAR next to the supercell."""
        outdir = self.test_dir / "output"
        for seeds in ([42], [1, 2, 3]):
            with self.subTest(seeds=seeds):
                name = f"test_modeling_{len(seeds)}"
                args = argparse.Namespace(
                    name=name,
                    poscar=str(self.poscar_file),
                    outdir=str(outdir),
                    factors=[2, 2, 2],
                    phase=None,
                    config=None,
                    seeds=seeds,
                    batch_size=1,
                    enable_sqs=False,
                    iterations=10000000,
                )
                cmd_modeling(args)
                files = {path.name for path in (outdir / name).glob("*.vasp")}
                self.assertIn("Au1Cu3-supercell-2x2x2.vasp", files)
                for index in range(1, len(seeds) + 1):
                    self.assertIn(f"{name}-shuffle{index}.vasp", files)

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

    def test_main_dispatch(self):
        """`poscarkit help` prints help and a bare `poscarkit` prints usage."""
        with patch("sys.argv", ["poscarkit", "help"]):
            with patch("sys.stdout", new=io.StringIO()) as fake_out:
                self.assertEqual(main(), 0)
                self.assertIn("POSCARKIT", fake_out.getvalue())
        with patch("sys.argv", ["poscarkit"]):
            with patch("sys.stdout", new=io.StringIO()) as fake_out:
                self.assertEqual(main(), 0)
                self.assertIn("usage:", fake_out.getvalue())

    def test_cli_countcn_dangling_output_link_fails_without_traceback(self):
        outdir = self.test_dir / "output"
        outdir.mkdir()
        target = outdir / "cli-countcn-cn-count"
        missing_target = self.test_dir / "missing-output-target"
        try:
            target.symlink_to(missing_target)
        except OSError as exc:
            self.skipTest(f"Cannot create symlink on this platform: {exc}")
        link_text = target.readlink()

        result = self._run_public_cli(
            "countcn", "--name", "cli-countcn", "--poscar", self.poscar_file,
            "--outdir", outdir,
        )

        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        self.assertIn("Refusing to overwrite existing countcn output", result.stderr)
        self.assertTrue(target.is_symlink())
        self.assertEqual(target.readlink(), link_text)
        self.assertFalse(missing_target.exists())

    def test_cmd_compare_identical(self):
        """Test compare command with identical structures."""
        args = argparse.Namespace(poscar1=str(self.poscar_file), poscar2=str(self.poscar_file))

        cmd_compare(args)

    def test_cmd_compare_different(self):
        """Test compare command with different structures."""
        args = argparse.Namespace(poscar1=str(self.poscar_file), poscar2=str(self.poscar_file2))

        cmd_compare(args)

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

    def test_missing_poscar_reports_failure_without_traceback(self):
        """Every file-based command returns 1 with a readable error on a bad path."""
        outdir = self.test_dir / "output"
        missing = str(self.test_dir / "nonexistent.vasp")
        cases = {
            "supercell": (cmd_supercell, argparse.Namespace(
                poscar=missing, outdir=str(outdir), factors=[2, 2, 2], by_ase=False)),
            "compare-first": (cmd_compare, argparse.Namespace(
                poscar1=missing, poscar2=str(self.poscar_file))),
            "compare-second": (cmd_compare, argparse.Namespace(
                poscar1=str(self.poscar_file), poscar2=missing)),
            "merge-first": (cmd_merge, argparse.Namespace(
                poscars=[missing, str(self.poscar_file)], outdir=str(outdir))),
            "merge-second": (cmd_merge, argparse.Namespace(
                poscars=[str(self.poscar_file), missing], outdir=str(outdir))),
            "separate": (cmd_separate, argparse.Namespace(
                poscar=missing, key="note", outdir=str(outdir))),
            "countcn": (cmd_countcn, argparse.Namespace(
                name="bad", poscar=missing, outdir=str(outdir),
                cutoff_mult=1.1, parallel=2, by_ase=False, pbc=False)),
            "slice": (cmd_slice, argparse.Namespace(
                name="bad", poscar=missing, outdir=str(outdir),
                miller_index=[1, 1, 1])),
            "slice-to-countcn": (cmd_slice_to_countcn, argparse.Namespace(
                name="bad", poscar=missing, outdir=str(outdir),
                miller_index=[0, 0, 1], pbc=False, by_ase=False)),
        }
        for label, (command, args) in cases.items():
            with self.subTest(command=label):
                with self.assertLogs(level="ERROR") as logs:
                    self.assertEqual(command(args), 1)
                self.assertIn("POSCAR file not found", "\n".join(logs.output))

    # ------------------------------------------------------------------ #
    #  Count CN                                                          #
    # ------------------------------------------------------------------ #

    def test_cmd_countcn_backends_write_tables(self):
        """KDTree/ASE and PBC on/off all write CSV tables."""
        for by_ase, pbc in ((False, False), (True, False), (False, True)):
            with self.subTest(by_ase=by_ase, pbc=pbc):
                outdir = self.test_dir / f"output-countcn-{by_ase}-{pbc}"
                args = argparse.Namespace(
                    name="test_countcn",
                    poscar=str(self.poscar_file),
                    outdir=str(outdir),
                    cutoff_mult=1.1,
                    parallel=2,
                    by_ase=by_ase,
                    pbc=pbc,
                )
                cmd_countcn(args)
                self.assertGreater(len(list(outdir.rglob("*.csv"))), 0)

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
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        return subprocess.run(
            [sys.executable, "-B", str(repo_root / "main.py"), *map(str, args)],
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
