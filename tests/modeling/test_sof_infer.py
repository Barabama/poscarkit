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
        timeout=60,
    )


def write_template(path, *, lattice, sites, factors, origin=(0, 0, 0)):
    path.write_text(json.dumps({
        "schema": "poscarkit.site-template/v1",
        "lattice": lattice,
        "sites": sites,
        "factors": factors,
        "origin": origin,
        "origin_convention": "Explicit origin fixed at A-0; test fixture convention",
    }), encoding="utf-8")


def test_cli_recovers_shared_element_groups_after_reorder_pbc_and_small_relaxation(tmp_path):
    primitive = [[2.0, 0, 0], [0.35, 3.0, 0], [0.2, 0.3, 4.0]]
    factors = (2, 1, 1)
    expanded = np.diag(factors) @ np.asarray(primitive)
    template = tmp_path / "template.json"
    write_template(template, lattice=primitive, factors=factors, sites=[
        {"site_id": "A-0", "fractional": [0, 0, 0], "group": "A", "tdb_sublattice": 1},
        {"site_id": "B-0", "fractional": [0.5, 0.5, 0.5], "group": "B", "tdb_sublattice": 2},
    ])
    target_path = tmp_path / "target.json"
    target_path.write_text(json.dumps({"A": {"Al": 0.4, "Ti": 0.6}, "B": {"Al": 0.25, "Zr": 0.75}}))

    frac = np.array([
        [0.0, 0.0, 0.0],
        [0.5, 0.0, 0.0],
        [0.25, 0.5, 0.5],
        [0.75, 0.5, 0.5],
    ])
    # Independently assign the expected species, then reorder rows and perturb
    # one site through a periodic boundary by a small displacement.
    symbols = ["Al", "Ti", "Al", "Zr"]
    frac[0] += [-0.004, 0.003, 0.0]
    order = [3, 1, 0, 2]
    structure = Structure(Lattice(expanded), [symbols[i] for i in order], frac[order] % 1)
    input_path = tmp_path / "CONTCAR"
    Poscar(structure).write_file(input_path)
    output_path = tmp_path / "inferred.json"

    result = run_cli("sof-infer", "--input", input_path, "--template", template,
                     "--target", target_path, "--out", output_path)

    assert result.returncode == 0, result.stderr + result.stdout
    report = json.loads(output_path.read_text(encoding="utf-8"))
    assert report["status"] == "ok"
    assert report["groups"]["A"]["counts"] == {"Al": 1, "Ti": 1}
    assert report["groups"]["B"]["counts"] == {"Al": 1, "Zr": 1}
    assert report["groups"]["A"]["fractions"] == {"Al": 0.5, "Ti": 0.5}
    assert report["groups"]["B"]["fractions"] == {"Al": 0.5, "Zr": 0.5}
    assert report["groups"]["A"]["target_difference"] == {"Al": pytest.approx(0.1), "Ti": pytest.approx(-0.1)}
    assert report["groups"]["B"]["target_difference"] == {"Al": pytest.approx(0.25), "Zr": pytest.approx(-0.25)}
    assert report["matched_distance_angstrom"]["max"] < 0.1
    assert len(report["atom_mapping"]) == 4


def test_cli_rejects_periodic_duplicate_coordinates_even_with_large_tolerance(tmp_path):
    lattice = [[4.0, 0, 0], [0, 5.0, 0], [0, 0, 6.0]]
    template = tmp_path / "duplicate-template.json"
    write_template(template, lattice=lattice, factors=[1, 1, 1], sites=[
        {"site_id": "left", "fractional": [0, 0, 0], "group": "A"},
        {"site_id": "right", "fractional": [0.5, 0, 0], "group": "B"},
    ])
    structure = Structure(Lattice(lattice), ["Al", "Ti"], [[0, 0, 0], [0, 0, 0]])
    input_path = tmp_path / "overlap.vasp"
    Poscar(structure).write_file(input_path)
    output_path = tmp_path / "overlap-result.json"

    result = run_cli("sof-infer", "--input", input_path, "--template", template,
                     "--distance-tolerance", "2.1", "--out", output_path)

    assert result.returncode == 2
    report = json.loads(output_path.read_text(encoding="utf-8"))
    assert report["status"] == "duplicate_coordinates"
    assert report["duplicate_atom_pairs"][0]["atom_indices"] == [0, 1]
    assert report["groups"] == {}


def test_cli_reports_equal_cost_complete_mappings_that_change_group_sof(tmp_path):
    lattice = np.eye(3) * 4
    template = tmp_path / "ambiguous-template.json"
    write_template(template, lattice=lattice.tolist(), factors=[1, 1, 1], sites=[
        {"site_id": "A-0", "fractional": [0, 0, 0], "group": "A"},
        {"site_id": "B-0", "fractional": [0.5, 0, 0], "group": "B"},
    ])
    structure = Structure(
        Lattice(lattice), ["Al", "Ti"], [[0.22, 0.05, 0], [0.22, -0.05, 0]],
        to_unit_cell=True, validate_proximity=False,
    )
    input_path = tmp_path / "ambiguous.vasp"
    Poscar(structure).write_file(input_path)
    output_path = tmp_path / "ambiguous-result.json"

    result = run_cli("sof-infer", "--input", input_path, "--template", template,
                     "--distance-tolerance", "1.15", "--out", output_path)

    assert result.returncode == 2
    report = json.loads(output_path.read_text(encoding="utf-8"))
    assert report["status"] == "ambiguous_mapping"
    assert report["ambiguity"]["difference_per_atom_angstrom"] == pytest.approx(0.0, abs=1e-10)
    assert {row["atom_index"] for row in report["ambiguous_atoms"]} == {0, 1}
    assert report["groups"] == {}


def test_cli_finds_valid_one_to_one_mapping_when_unconstrained_shortest_sum_is_invalid(tmp_path):
    # This geometry has a valid assignment with every edge <= 6.83 Å. The
    # unconstrained minimum-total-distance assignment uses one 8.20 Å edge.
    sites_cart = np.array([
        [6.6480143526, 7.9342429703, 8.4575791237],
        [4.5211828721, 4.9676305079, 8.1978605634],
        [7.4927743562, 1.4502256285, 0.8788206100],
    ])
    atoms_cart = np.array([
        [1.9669198041, 7.2479786946, 9.8715070340],
        [4.5904784450, 7.5638590373, 0.5314819404],
        [2.7261936854, 1.0103651321, 3.8676893980],
    ])
    lattice = np.eye(3) * 20
    template = tmp_path / "matching-template.json"
    write_template(template, lattice=lattice.tolist(), factors=[1, 1, 1], sites=[
        {"site_id": f"site-{i}", "fractional": (position / 20).tolist(), "group": "shared"}
        for i, position in enumerate(sites_cart)
    ])
    structure = Structure(Lattice(lattice), ["Al", "Ti", "Zr"], atoms_cart / 20)
    input_path = tmp_path / "matching.vasp"
    Poscar(structure).write_file(input_path)
    output_path = tmp_path / "matching-result.json"

    result = run_cli("sof-infer", "--input", input_path, "--template", template,
                     "--distance-tolerance", "6.83", "--out", output_path)

    assert result.returncode == 0, result.stderr + result.stdout
    report = json.loads(output_path.read_text(encoding="utf-8"))
    assert report["status"] == "ok"
    assert report["matched_distance_angstrom"]["max"] <= 6.83
    assert report["groups"]["shared"]["counts"] == {"Al": 1, "Ti": 1, "Zr": 1}


def test_cli_rejects_vasp4_without_trusted_element_names(tmp_path):
    template = tmp_path / "template.json"
    write_template(template, lattice=[[2, 0, 0], [0, 2, 0], [0, 0, 2]], factors=[1, 1, 1], sites=[
        {"site_id": "only", "fractional": [0, 0, 0], "group": "A"},
    ])
    input_path = tmp_path / "VASP4"
    Poscar(Structure(Lattice.cubic(2), ["Al"], [[0, 0, 0]])).write_file(input_path)
    vasp5_lines = input_path.read_text(encoding="utf-8").splitlines()
    del vasp5_lines[5]  # VASP4 count line remains, while the trusted species line is absent.
    vasp5_lines[7] = " ".join(vasp5_lines[7].split()[:3])  # Also remove pymatgen's per-site species annotation.
    input_path.write_text("\n".join(vasp5_lines) + "\n", encoding="utf-8")
    output_path = tmp_path / "vasp4-result.json"

    result = run_cli("sof-infer", "--input", input_path, "--template", template, "--out", output_path)

    assert result.returncode == 1
    assert "no trusted element names" in result.stderr
    assert not output_path.exists()


def test_cli_requires_explicit_template_origin_and_does_not_overwrite_input(tmp_path):
    template = tmp_path / "missing-origin.json"
    template.write_text(json.dumps({
        "schema": "poscarkit.site-template/v1",
        "lattice": [[2, 0, 0], [0, 2, 0], [0, 0, 2]],
        "sites": [{"site_id": "only", "fractional": [0, 0, 0], "group": "A"}],
        "factors": [1, 1, 1],
    }), encoding="utf-8")
    structure = Structure(Lattice.cubic(2), ["Al"], [[0, 0, 0]])
    input_path = tmp_path / "POSCAR"
    Poscar(structure).write_file(input_path)

    result = run_cli("sof-infer", "--input", input_path, "--template", template,
                     "--out", tmp_path / "origin-report.json")

    assert result.returncode == 1
    assert "missing required 'origin'" in result.stderr
    assert Poscar.from_file(input_path).structure.composition.reduced_formula == "Al"


def test_cli_refuses_output_path_that_would_overwrite_input(tmp_path):
    template = tmp_path / "template.json"
    write_template(template, lattice=[[2, 0, 0], [0, 2, 0], [0, 0, 2]], factors=[1, 1, 1], sites=[
        {"site_id": "only", "fractional": [0, 0, 0], "group": "A"},
    ])
    structure = Structure(Lattice.cubic(2), ["Al"], [[0, 0, 0]])
    input_path = tmp_path / "POSCAR"
    Poscar(structure).write_file(input_path)
    original = input_path.read_bytes()

    result = run_cli("sof-infer", "--input", input_path, "--template", template, "--out", input_path)

    assert result.returncode == 1
    assert "must not overwrite" in result.stderr
    assert input_path.read_bytes() == original
