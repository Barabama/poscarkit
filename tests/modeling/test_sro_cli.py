import csv
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from pymatgen.core import Lattice, Structure
from pymatgen.io.vasp import Poscar


REPO = Path(__file__).resolve().parents[2]


def run_cli(*args):
    return subprocess.run(
        [sys.executable, str(REPO / "main.py"), *map(str, args)],
        cwd=REPO,
        capture_output=True,
        text=True,
        timeout=90,
    )


def write_b2(path, *, supercell=(2, 2, 2), reorder=False, periodic_shift=False, small_relax=False):
    lattice = np.eye(3) * 4.0
    factors = np.asarray(supercell)
    expanded = np.diag(factors) @ lattice
    species = []
    coords = []
    # Two-site B2 primitive cell: the sublattice labels are A (Al) and B (Ti).
    for basis, symbol in ((np.zeros(3), "Al"), (np.full(3, 0.5), "Ti")):
        for i in range(supercell[0]):
            for j in range(supercell[1]):
                for k in range(supercell[2]):
                    species.append(symbol)
                    coords.append((basis + [i, j, k]) / factors)
    coords = np.asarray(coords, dtype=float)
    if periodic_shift:
        coords[0, 0] -= 1.0
    if small_relax:
        coords[3] += [0.003, 0.002, -0.002]
    order = np.arange(len(species))
    if reorder:
        order = order[::-1]
    structure = Structure(
        Lattice(expanded), [species[i] for i in order], coords[order],
        to_unit_cell=False, validate_proximity=False,
    )
    Poscar(structure).write_file(path)
    return lattice.tolist(), list(supercell)


def write_template(path, lattice, factors):
    path.write_text(json.dumps({
        "schema": "poscarkit.site-template/v1",
        "lattice": lattice,
        "sites": [
            {"site_id": "A", "fractional": [0, 0, 0], "group": "A"},
            {"site_id": "B", "fractional": [0.5, 0.5, 0.5], "group": "B"},
        ],
        "factors": factors,
        "origin": [0, 0, 0],
        "origin_convention": "B2 origin on the A corner site",
    }), encoding="utf-8")


def alpha(report, shell, center, neighbor):
    return report["shells"][shell - 1]["alpha"][center][neighbor]


def test_public_sro_cli_matches_hand_counted_b2_and_uses_ideal_template_shells(tmp_path):
    input_path = tmp_path / "B2-POSCAR"
    primitive, factors = write_b2(input_path, reorder=True, periodic_shift=True, small_relax=True)
    template = tmp_path / "b2-template.json"
    write_template(template, primitive, factors)
    output_dir = tmp_path / "sro"

    result = run_cli(
        "sro", "--input", input_path, "--outdir", output_dir,
        "--nneigh", "0", "8", "14", "--template", template,
    )

    assert result.returncode == 0, result.stderr + result.stdout
    json_path = output_dir / "B2-POSCAR.sro.json"
    csv_path = output_dir / "B2-POSCAR.sro.csv"
    report = json.loads(json_path.read_text(encoding="utf-8"))
    assert report["status"] == "ok"
    assert report["shell_geometry_source"] == "template_ideal_expanded_lattice_and_sites"
    assert report["cumulative_neighbor_boundaries"] == [0, 8, 14]
    assert report["reference"].startswith("whole-cell elemental concentration")
    assert alpha(report, 1, "Al", "Ti") == pytest.approx(-1.0)
    assert alpha(report, 2, "Al", "Ti") == pytest.approx(1.0)
    assert alpha(report, 2, "Al", "Al") == pytest.approx(-1.0)
    assert alpha(report, 1, "Ti", "Al") == pytest.approx(-1.0)
    assert alpha(report, 2, "Ti", "Al") == pytest.approx(1.0)
    assert alpha(report, 2, "Ti", "Ti") == pytest.approx(-1.0)
    group_pairs = report["group_pair_counts"]
    assert next(row["pair_count"] for row in group_pairs
                if row["shell"] == 1 and row["center_group"] == "A" and row["neighbor_group"] == "B") == 64
    assert next(row["pair_count"] for row in group_pairs
                if row["shell"] == 2 and row["center_group"] == "A" and row["neighbor_group"] == "A") == 48
    assert len(report["directed_edges"]) == 16 * 14
    rows = list(csv.DictReader(csv_path.open(encoding="utf-8")))
    assert any(row["record_type"] == "directed_edge" and row["image_translation"] for row in rows)

    baseline_input = tmp_path / "B2-reference"
    write_b2(baseline_input)
    baseline_dir = tmp_path / "baseline"
    baseline = run_cli("sro", "--input", baseline_input, "--outdir", baseline_dir,
                       "--nneigh", "0", "8", "14", "--template", template)
    assert baseline.returncode == 0, baseline.stderr + baseline.stdout
    baseline_report = json.loads((baseline_dir / "B2-reference.sro.json").read_text(encoding="utf-8"))
    assert report["shells"] == baseline_report["shells"]


def test_public_sro_cli_without_template_is_invariant_to_atom_order_and_periodic_wrapping(tmp_path):
    baseline_input = tmp_path / "B2-base"
    write_b2(baseline_input)
    changed_input = tmp_path / "B2-reordered"
    write_b2(changed_input, reorder=True, periodic_shift=True)

    baseline_dir = tmp_path / "base"
    changed_dir = tmp_path / "changed"
    args = ("--nneigh", "0", "8", "14")
    baseline = run_cli("sro", "--input", baseline_input, "--outdir", baseline_dir, *args)
    changed = run_cli("sro", "--input", changed_input, "--outdir", changed_dir, *args)

    assert baseline.returncode == changed.returncode == 0
    base_report = json.loads((baseline_dir / "B2-base.sro.json").read_text(encoding="utf-8"))
    changed_report = json.loads((changed_dir / "B2-reordered.sro.json").read_text(encoding="utf-8"))
    assert base_report["shells"] == changed_report["shells"]
    assert base_report["pair_counts"] == changed_report["pair_counts"]


def test_public_sro_cli_rejects_shell_boundary_that_splits_equal_distance_neighbors(tmp_path):
    input_path = tmp_path / "B2"
    write_b2(input_path)
    output_dir = tmp_path / "split-shell"

    result = run_cli("sro", "--input", input_path, "--outdir", output_dir, "--nneigh", "0", "7")

    assert result.returncode == 2
    report = json.loads((output_dir / "B2.sro.json").read_text(encoding="utf-8"))
    assert report["status"] == "ambiguous_shell_boundary"
    assert "complete distance shell" in report["warnings"][0]
    assert report.get("shells") is None
    csv_rows = list(csv.DictReader((output_dir / "B2.sro.csv").open(encoding="utf-8")))
    assert csv_rows[0]["record_type"] == "diagnostic"
    assert csv_rows[0]["status"] == "ambiguous_shell_boundary"


def test_public_sro_cli_rejects_same_atom_periodic_image_in_requested_shell(tmp_path):
    input_path = tmp_path / "small-B2"
    write_b2(input_path, supercell=(1, 1, 1))
    output_dir = tmp_path / "self-image"

    result = run_cli("sro", "--input", input_path, "--outdir", output_dir, "--nneigh", "0", "9")

    assert result.returncode == 2
    report = json.loads((output_dir / "small-B2.sro.json").read_text(encoding="utf-8"))
    assert report["status"] == "invalid_self_image"
    assert "Increase the supercell" in report["warnings"][0]
    assert report.get("shells") is None


def test_public_sro_cli_reports_invalid_cumulative_boundaries(tmp_path):
    input_path = tmp_path / "B2"
    write_b2(input_path)
    output_dir = tmp_path / "invalid-boundaries"

    result = run_cli("sro", "--input", input_path, "--outdir", output_dir, "--nneigh", "1", "8")

    assert result.returncode == 2
    report = json.loads((output_dir / "B2.sro.json").read_text(encoding="utf-8"))
    assert report["status"] == "invalid_shell_boundaries"
    assert "start with 0" in report["warnings"][0]


def test_public_sro_cli_does_not_fall_back_when_template_mapping_fails(tmp_path):
    input_path = tmp_path / "B2"
    primitive, factors = write_b2(input_path)
    template = tmp_path / "wrong-origin.json"
    write_template(template, primitive, factors)
    data = json.loads(template.read_text(encoding="utf-8"))
    data["origin"] = [0.1, 0, 0]
    template.write_text(json.dumps(data), encoding="utf-8")
    output_dir = tmp_path / "mapping-failure"

    result = run_cli("sro", "--input", input_path, "--outdir", output_dir,
                     "--nneigh", "0", "8", "14", "--template", template)

    assert result.returncode == 2
    report = json.loads((output_dir / "B2.sro.json").read_text(encoding="utf-8"))
    assert report["status"] == "template_mapping_failed"
    assert report["mapping"]["status"] == "unmatched_sites"
    assert report.get("shells") is None


def test_public_sro_cli_writes_json_and_csv_diagnostics_for_unreadable_input(tmp_path):
    missing_input = tmp_path / "missing-CONTCAR"
    output_dir = tmp_path / "read-error"

    result = run_cli("sro", "--input", missing_input, "--outdir", output_dir, "--nneigh", "0", "8")

    assert result.returncode == 1
    report = json.loads((output_dir / "missing-CONTCAR.sro.json").read_text(encoding="utf-8"))
    assert report["status"] == "input_error"
    csv_rows = list(csv.DictReader((output_dir / "missing-CONTCAR.sro.csv").open(encoding="utf-8")))
    assert csv_rows[0]["record_type"] == "diagnostic"
    assert csv_rows[0]["diagnostic"]
