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


def write_fcc_supercell(path, *, shape=2, lattice_a=3.6, shift=(0, 0, 0), reorder=False):
    """Write a cubic FCC supercell with an optional global fractional shift."""
    basis = np.array([[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]])
    indices = np.array(np.meshgrid(
        *[np.arange(shape)] * 3, indexing="ij"
    )).reshape(3, -1).T
    fractional = ((indices[:, None, :] + basis[None, :, :]) / shape).reshape(-1, 3)
    fractional = (fractional + np.asarray(shift) / shape) % 1.0
    symbols = np.array(["Al", "Ti"] * (len(fractional) // 2))
    order = np.arange(len(fractional))
    if reorder:
        order = order[::-1]
    structure = Structure(
        Lattice(np.eye(3) * lattice_a * shape),
        symbols[order].tolist(),
        fractional[order],
        to_unit_cell=False,
        validate_proximity=False,
    )
    Poscar(structure).write_file(path)
    return np.eye(3) * lattice_a


def test_basis_cli_validates_entire_selective_dynamics_tail(tmp_path):
    source = tmp_path / "FCC"
    output = tmp_path / "result.json"
    coordinates = ("\n2\n2 0 0\n0 2 0\n0 0 2\nAu Cu\n1 3\nSelective Dynamics\nCartesian\n"
                   "0 0 0 F F F\n0 1 1 T T T\n1 0 1 T T T\n1 1 0 T T T\n")
    args = ("sof-infer", "--method", "basis", "--input", source, "--origin", "0", "0", "0", "--out", output)
    source.write_text(coordinates + "\n0 0 0 T T T\n")
    result = run_cli(*args)
    assert result.returncode == 1
    assert "velocity" in result.stderr and not output.exists()
    source.write_text(coordinates + "\n" + "0.1 0 0\n" * 4)
    result = run_cli(*args)
    assert result.returncode == 0, result.stderr
    report = json.loads(output.read_text())
    assert report["groups"]["3c"]["counts"] == {"Cu": 3}
    message, = report["warnings"]
    assert "as ion velocities" in message and "excluded from atom coordinates" in message
    assert result.stderr.count(message) == 1 and message not in result.stdout


def test_direct_velocity_blocks_preserve_geometry_and_reject_extra_rows(tmp_path):
    from src.modeling.sof_infer import read_poscar_struct

    source = tmp_path / "CONTCAR"
    coordinates = "\n1\n4 0 0\n0 4 0\n0 0 4\nAl Ti\n1 1\nDirect\n0 0 0\n.5 .5 .5\n"
    lattice = "Lattice velocities and vectors\n 1\n" + "0 0 0\n" * 3 + "4 0 0\n0 4 0\n0 0 4\n"
    ions = "+.01 0 -1.e-3\n0 +2E-2 0\n"
    for tail in ("\n\n", lattice, lattice + "\n" + ions, "Direct\n" + ions, "Cartesian\n" + ions):
        source.write_text(coordinates + tail)
        diagnostics = []
        struct = read_poscar_struct(source, diagnostics=diagnostics)
        assert len(diagnostics) == int(tail == lattice + "\n" + ions)
        np.testing.assert_allclose([atom.coord for atom in struct], [[0, 0, 0], [.5, .5, .5]])
    for tail in ("\n0 0 0\n", "Direct\n0 0 0\n", "\ninvalid\n", "\n" + ions + "\n0 0 0\n",
                 lattice.rsplit("0 0 4", 1)[0], "Cartesian\nNaN 0 0\n0 0 0\n"):
        source.write_text(coordinates + tail)
        with pytest.raises(ValueError, match="velocity"):
            read_poscar_struct(source)
    for token in ("1_0", "１", "1e309", "2e+"):
        source.write_text(coordinates + f"C\n{token} 0 0\n0 0 0\n", encoding="utf-8")
        with pytest.raises(ValueError, match="ion velocity row 1 of 2"):
            read_poscar_struct(source)
        source.write_text(coordinates + lattice.replace("0 0 4", f"0 0 {token}"), encoding="utf-8")
        with pytest.raises(ValueError, match="lattice velocity/vector row 6 of 6"):
            read_poscar_struct(source)


def test_basis_method_is_translation_invariant_with_explicit_origin(tmp_path):
    baseline = tmp_path / "baseline"
    write_fcc_supercell(baseline)
    baseline_out = tmp_path / "baseline.json"
    result = run_cli(
        "sof-infer", "--method", "basis", "--input", baseline,
        "--origin", "0", "0", "0", "--out", baseline_out,
    )
    assert result.returncode == 0, result.stderr + result.stdout
    expected = json.loads(baseline_out.read_text(encoding="utf-8"))
    assert expected["labels_absolute"] is True
    assert expected["origin_source"] == "explicit_origin"
    assert expected["groups"]["1a"]["site_count"] == 8
    assert expected["groups"]["3c"]["site_count"] == 24
    assert sum(expected["groups"]["1a"]["counts"].values()) == 8

    shift = (0.125, 0.25, 0.375)
    shifted = tmp_path / "shifted"
    write_fcc_supercell(shifted, shift=shift, reorder=True)
    shifted_out = tmp_path / "shifted.json"
    result = run_cli(
        "sof-infer", "--method", "basis", "--input", shifted,
        "--origin", *map(str, shift), "--out", shifted_out,
    )
    assert result.returncode == 0, result.stderr + result.stdout
    shifted_report = json.loads(shifted_out.read_text(encoding="utf-8"))

    def by_atom_symbol(report):
        mapping = {}
        for row in report["atom_mapping"]:
            mapping.setdefault(row["symbol"], []).append(row["group"])
        return mapping

    baseline_groups = by_atom_symbol(expected)
    shifted_groups = by_atom_symbol(shifted_report)
    for symbol in baseline_groups:
        assert sorted(baseline_groups[symbol]) == sorted(shifted_groups[symbol])
    assert shifted_report["groups"]["1a"]["fractions"] == expected["groups"]["1a"]["fractions"]
    assert shifted_report["groups"]["3c"]["fractions"] == expected["groups"]["3c"]["fractions"]
    assert max(
        row["distance_angstrom"] for row in shifted_report["atom_mapping"]
    ) < 1e-9


def test_basis_method_uses_reference_poscar_for_absolute_labels(tmp_path):
    reference = tmp_path / "ideal.vasp"
    write_fcc_supercell(reference)
    shifted = tmp_path / "shifted.vasp"
    write_fcc_supercell(shifted, shift=(0.125, 0.25, 0.375))
    output = tmp_path / "reference.json"

    result = run_cli(
        "sof-infer", "--method", "basis", "--input", shifted,
        "--reference-poscar", reference, "--out", output,
    )

    assert result.returncode == 0, result.stderr + result.stdout
    report = json.loads(output.read_text(encoding="utf-8"))
    assert report["origin_source"] == "reference_poscar"
    assert report["groups"]["1a"]["site_count"] == 8
    assert report["groups"]["3c"]["site_count"] == 24


def test_basis_method_without_origin_reports_relative_clusters_and_warns(tmp_path):
    input_path = tmp_path / "POSCAR"
    write_fcc_supercell(input_path)
    output = tmp_path / "relative.json"

    result = run_cli(
        "sof-infer", "--method", "basis", "--input", input_path, "--out", output,
    )

    assert result.returncode == 0, result.stderr + result.stdout
    report = json.loads(output.read_text(encoding="utf-8"))
    assert report["labels_absolute"] is False
    assert report["origin_source"] == "none_relative_clusters"
    assert set(report["groups"]) == {f"cluster_{index}" for index in range(4)}
    assert any("absolute FCC 1a/3c labels" in warning for warning in report["warnings"])
    assert "Diagnostic:" in result.stdout


def test_basis_method_require_origin_rejects_missing_source(tmp_path):
    input_path = tmp_path / "POSCAR"
    write_fcc_supercell(input_path)
    output = tmp_path / "strict.json"

    result = run_cli(
        "sof-infer", "--method", "basis", "--input", input_path,
        "--require-origin", "--out", output,
    )

    assert result.returncode == 1
    assert "require_origin" in result.stderr
    assert not output.exists()


def test_basis_method_reports_non_cubic_cells_with_template_hint(tmp_path):
    structure = Structure(
        Lattice([[3.0, 0, 0], [0.2, 4.0, 0], [0.1, 0.3, 5.0]]),
        ["Al", "Ti", "Al", "Ti"],
        [[0, 0, 0], [0.5, 0.5, 0.5], [0.25, 0.25, 0.25], [0.75, 0.75, 0.75]],
    )
    input_path = tmp_path / "triclinic"
    Poscar(structure).write_file(input_path)

    result = run_cli(
        "sof-infer", "--method", "basis", "--input", input_path,
        "--origin", "0", "0", "0", "--out", tmp_path / "triclinic.json",
    )

    assert result.returncode == 1
    assert "cubic FCC supercells" in result.stderr
    assert "--method template" in result.stderr


def test_methods_do_not_silently_fall_back_and_reject_foreign_options(tmp_path):
    input_path = tmp_path / "POSCAR"
    write_fcc_supercell(input_path)

    template = tmp_path / "template.json"
    write_template(
        template, lattice=np.eye(3).tolist(), factors=[2, 2, 2],
        sites=[{"site_id": "A", "fractional": [0, 0, 0], "group": "A"}],
    )
    basis_with_template = run_cli(
        "sof-infer", "--method", "basis", "--input", input_path,
        "--template", template, "--out", tmp_path / "a.json",
    )
    assert basis_with_template.returncode == 1
    assert "only valid with --method template" in basis_with_template.stderr

    template_with_origin = run_cli(
        "sof-infer", "--method", "template", "--input", input_path,
        "--template", template, "--origin", "0", "0", "0",
        "--out", tmp_path / "b.json",
    )
    assert template_with_origin.returncode == 1
    assert "only valid with --method basis" in template_with_origin.stderr

    missing_template = run_cli(
        "sof-infer", "--method", "template", "--input", input_path,
        "--out", tmp_path / "c.json",
    )
    assert missing_template.returncode == 1
    assert "requires --template" in missing_template.stderr


def test_sof_infer_help_lists_both_methods_and_origin_options():
    result = run_cli("sof-infer", "--help")

    assert result.returncode == 0
    for text in (
        "--method", "--template", "--origin", "--basis-offset",
        "--reference-poscar", "--require-origin", "--target",
    ):
        assert text in result.stdout
