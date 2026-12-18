import csv
import hashlib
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


def test_public_sro_cli_refuses_to_overwrite_existing_reports(tmp_path):
    input_path = tmp_path / "B2"
    write_b2(input_path)
    input_hash = hashlib.sha256(input_path.read_bytes()).hexdigest()
    output_dir = tmp_path / "sro-existing"
    output_dir.mkdir()
    sentinels = {
        output_dir / "B2.sro.json": b"preserve-json\n",
        output_dir / "B2.sro.csv": b"preserve-csv\n",
    }
    for path, content in sentinels.items():
        path.write_bytes(content)
    hashes = {path: hashlib.sha256(path.read_bytes()).hexdigest() for path in sentinels}

    result = run_cli("sro", "--input", input_path, "--outdir", output_dir,
                     "--nneigh", "0", "8", "14")

    assert result.returncode == 1
    assert "Refusing to overwrite existing SRO outputs" in result.stderr
    assert all(str(path) in result.stderr for path in sentinels)
    assert hashlib.sha256(input_path.read_bytes()).hexdigest() == input_hash
    assert {path: hashlib.sha256(path.read_bytes()).hexdigest() for path in sentinels} == hashes


def test_public_countcn_cli_preserves_existing_output_directory(tmp_path):
    input_path = tmp_path / "FCC"
    write_b2(input_path)
    input_hash = hashlib.sha256(input_path.read_bytes()).hexdigest()
    output_root = tmp_path / "countcn"
    output_dir = output_root / "audit-cn-count"
    output_dir.mkdir(parents=True)
    sentinel = output_dir / "user-data.txt"
    sentinel.write_bytes(b"do not remove\n")
    sentinel_hash = hashlib.sha256(sentinel.read_bytes()).hexdigest()

    result = run_cli("countcn", "--poscar", input_path, "--name", "audit",
                     "--outdir", output_root, "--pbc")

    assert result.returncode == 1
    assert "Refusing to overwrite existing countcn output" in result.stderr
    assert str(output_dir) in result.stderr
    assert output_dir.is_dir()
    assert hashlib.sha256(sentinel.read_bytes()).hexdigest() == sentinel_hash
    assert hashlib.sha256(input_path.read_bytes()).hexdigest() == input_hash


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


def test_periodic_overlap_has_no_alpha(tmp_path):
    source = tmp_path / "overlap"
    source.write_text("\n2\n2 0 0\n0 2 0\n0 0 2\nAl Ti\n1 1\nCartesian\n0 0 0\n2 0 0\n")
    result = run_cli("sro", "--input", source, "--outdir", tmp_path, "--nneigh", "0", "1")
    assert result.returncode == 2
    report = json.loads((tmp_path / "overlap.sro.json").read_text(encoding="utf-8"))
    assert report["status"] == "overlapping_atoms"
    assert "shells" not in report


def test_legacy_pure_element_heatmap(tmp_path):
    source = tmp_path / "Ni"
    source.write_text("\n1\n4 0 0\n0 4 0\n0 0 4\nNi\n2\nDirect\n0 0 0\n.5 .5 .5\n")
    script = REPO / "scripts" / "sro_warren_cowley.py"
    result = subprocess.run([sys.executable, str(script), str(source), "--nneigh", "0", "8"],
                            capture_output=True, text=True, timeout=90)
    assert result.returncode == 0, result.stderr
    assert "+0.0000 .. +0.0000" in result.stdout
    assert (tmp_path / "Ni_warren_cowley.txt").exists()
    assert (tmp_path / "Ni_warren_cowley.csv").exists()
    assert (tmp_path / "Ni_warren_cowley_heatmap.png").read_bytes().startswith(b"\x89PNG")


@pytest.mark.parametrize("conflict_kind", ["file", "valid_symlink", "dangling_symlink", "directory"])
def test_legacy_sro_script_refuses_all_existing_output_kinds(tmp_path, conflict_kind):
    source = tmp_path / "Ni"
    source.write_text("\n1\n4 0 0\n0 4 0\n0 0 4\nNi\n2\nDirect\n0 0 0\n.5 .5 .5\n")
    output = tmp_path / "Ni_warren_cowley.txt"
    if conflict_kind == "file":
        output.write_bytes(b"caller sentinel\n")
        original = output.read_bytes()
    elif conflict_kind == "valid_symlink":
        target = tmp_path / "sentinel-target.txt"
        target.write_bytes(b"caller sentinel\n")
        try:
            output.symlink_to(target)
        except OSError as exc:
            pytest.skip(f"Cannot create symlink on this platform: {exc}")
        original = output.readlink()
    elif conflict_kind == "dangling_symlink":
        target = tmp_path / "missing-target.txt"
        try:
            output.symlink_to(target)
        except OSError as exc:
            pytest.skip(f"Cannot create symlink on this platform: {exc}")
        original = output.readlink()
    else:
        output.mkdir()
        (output / "sentinel").write_bytes(b"caller sentinel\n")
        original = (output / "sentinel").read_bytes()

    script = REPO / "scripts" / "sro_warren_cowley.py"
    result = subprocess.run(
        [sys.executable, str(script), str(source), "--nneigh", "0", "8"],
        cwd=tmp_path, capture_output=True, text=True, timeout=90,
    )
    assert result.returncode == 1
    assert "Refusing to overwrite existing SRO outputs" in result.stderr
    if conflict_kind == "file":
        assert output.read_bytes() == original
    elif conflict_kind in {"valid_symlink", "dangling_symlink"}:
        assert output.is_symlink()
        assert output.readlink() == original
    else:
        assert output.is_dir()
        assert (output / "sentinel").read_bytes() == original
    assert not (tmp_path / "Ni_warren_cowley.csv").exists()
    assert not (tmp_path / "Ni_warren_cowley_heatmap.png").exists()


def test_legacy_sro_script_failure_leaves_no_outputs(tmp_path):
    source = tmp_path / "invalid"
    source.write_text("not a POSCAR")
    script = REPO / "scripts" / "sro_warren_cowley.py"
    result = subprocess.run(
        [sys.executable, str(script), str(source), "--nneigh", "0", "8"],
        cwd=tmp_path, capture_output=True, text=True, timeout=90,
    )
    assert result.returncode == 1
    assert "ERROR on" in result.stderr
    assert not list(tmp_path.glob("invalid_warren_cowley.*"))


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


def write_ideal_fcc(path, *, size=2, lattice_a=3.6, symbols=("Al", "Ti")):
    """Write a cubic FCC supercell with alternating species on the 4 basis sites."""
    basis = np.array([[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]])
    indices = np.array(np.meshgrid(
        *[np.arange(size)] * 3, indexing="ij"
    )).reshape(3, -1).T
    fractional = ((indices[:, None, :] + basis[None, :, :]) / size).reshape(-1, 3)
    species = [
        symbols[index % len(symbols)] for index in range(len(fractional))
    ]
    structure = Structure(
        Lattice(np.eye(3) * lattice_a * size), species, fractional,
        to_unit_cell=False, validate_proximity=False,
    )
    Poscar(structure).write_file(path)


def test_public_sro_cli_matches_ideal_fcc_cumulative_shell_counts(tmp_path):
    input_path = tmp_path / "FCC"
    write_ideal_fcc(input_path)
    output_dir = tmp_path / "fcc-sro"

    result = run_cli(
        "sro", "--input", input_path, "--outdir", output_dir,
        "--nneigh", "0", "12", "18", "42", "54",
    )

    assert result.returncode == 0, result.stderr + result.stdout
    report = json.loads((output_dir / "FCC.sro.json").read_text(encoding="utf-8"))
    assert report["status"] == "ok"
    assert report["cumulative_neighbor_boundaries"] == [0, 12, 18, 42, 54]
    assert [
        shell["neighbors_per_center"] for shell in report["shells"]
    ] == [12, 6, 24, 12]
    # Ideal FCC cumulative shell distances for a = 3.6 Å.
    expected = [2.5456, 3.6, 4.4091, 5.0912]
    for shell, distance in zip(report["shells"], expected):
        assert shell["distance_angstrom"]["max"] == pytest.approx(distance, abs=1e-4)
        assert shell["distance_angstrom"]["min"] == pytest.approx(distance, abs=1e-4)
    assert sum(
        record["pair_count"] for record in report["pair_counts"]
        if record["shell"] == 1
    ) == 32 * 12
    al_ti = next(
        record for record in report["pair_counts"]
        if record["shell"] == 1
        and record["center_element"] == "Al"
        and record["neighbor_element"] == "Ti"
    )
    # Alternating basis-site species: 8 of the 12 first-shell neighbors are Ti.
    assert al_ti["conditional_probability"] == pytest.approx(8 / 12)
    assert al_ti["bulk_concentration"] == pytest.approx(0.5)
    assert al_ti["alpha"] == pytest.approx(1 - (8 / 12) / 0.5)


def test_public_sro_cli_matches_hand_counted_b2_shell_alpha(tmp_path):
    input_path = tmp_path / "B2"
    write_b2(input_path)
    output_dir = tmp_path / "b2-sro"

    result = run_cli(
        "sro", "--input", input_path, "--outdir", output_dir,
        "--nneigh", "0", "8", "14",
    )

    assert result.returncode == 0, result.stderr + result.stdout
    report = json.loads((output_dir / "B2.sro.json").read_text(encoding="utf-8"))
    assert [shell["neighbors_per_center"] for shell in report["shells"]] == [8, 6]
    # B2: shell 1 is the 8 unlike neighbors; shell 2 is 6 like neighbors.
    assert alpha(report, 1, "Al", "Ti") == pytest.approx(-1.0)
    assert alpha(report, 1, "Al", "Al") == pytest.approx(1.0)
    assert alpha(report, 2, "Al", "Al") == pytest.approx(-1.0)
    assert alpha(report, 2, "Al", "Ti") == pytest.approx(1.0)
    assert alpha(report, 1, "Ti", "Al") == pytest.approx(-1.0)
    assert alpha(report, 2, "Ti", "Ti") == pytest.approx(-1.0)
    assert sum(
        record["pair_count"] for record in report["pair_counts"]
        if record["shell"] == 1 and record["center_element"] == "Al"
    ) == 8 * 8


def test_legacy_sro_script_matches_public_cli_numbers(tmp_path):
    input_path = tmp_path / "B2"
    write_b2(input_path)
    cli_dir = tmp_path / "cli"
    cli_result = run_cli(
        "sro", "--input", input_path, "--outdir", cli_dir, "--nneigh", "0", "8", "14",
    )
    assert cli_result.returncode == 0, cli_result.stderr + cli_result.stdout

    script = REPO / "scripts" / "sro_warren_cowley.py"
    if not script.exists():
        pytest.skip("development-only scripts/ directory is not present")
    script_result = subprocess.run(
        [sys.executable, str(script), str(input_path), "--nneigh", "0", "8", "14"],
        cwd=tmp_path, capture_output=True, text=True, timeout=90,
    )
    assert script_result.returncode == 0, script_result.stderr + script_result.stdout

    cli_report = json.loads((cli_dir / "B2.sro.json").read_text(encoding="utf-8"))
    legacy_rows = list(csv.DictReader(
        (tmp_path / "B2_warren_cowley.csv").open(encoding="utf-8")
    ))
    assert len(legacy_rows) == len(cli_report["pair_counts"])
    for row, record in zip(legacy_rows, cli_report["pair_counts"]):
        assert row["element_i"] == record["center_element"]
        assert row["element_j"] == record["neighbor_element"]
        assert int(row["shell"]) == record["shell"]
        assert float(row["alpha"]) == pytest.approx(record["alpha"], abs=1e-8)
    assert (tmp_path / "B2_warren_cowley.txt").exists()
    assert (tmp_path / "B2_warren_cowley_heatmap.png").exists()


def test_public_sro_help_lists_shell_and_output_parameters():
    result = run_cli("sro", "--help")

    assert result.returncode == 0
    for text in ("--nneigh", "--template", "--outdir", "--input"):
        assert text in result.stdout


def test_optional_ovito_backend_matches_core_when_installed(tmp_path):
    pytest.importorskip(
        "ovito",
        reason=(
            "OVITO is an optional external cross-check and is not installed; "
            "poscarkit sro uses the package backend in src/modeling/sro.py"
        ),
    )
    pytest.importorskip(
        "WarrenCowleyParameters",
        reason="WarrenCowleyParameters is optional and not installed",
    )
    from ovito.io import import_file
    import WarrenCowleyParameters

    input_path = tmp_path / "B2"
    write_b2(input_path)
    output_dir = tmp_path / "ovito-compare"
    cli_result = run_cli(
        "sro", "--input", input_path, "--outdir", output_dir,
        "--nneigh", "0", "8", "14",
    )
    assert cli_result.returncode == 0, cli_result.stderr + cli_result.stdout
    report = json.loads((output_dir / "B2.sro.json").read_text(encoding="utf-8"))

    pipeline = import_file(str(input_path))
    pipeline.compute()
    pipeline.modifiers.append(
        WarrenCowleyParameters.WarrenCowleyParameters(nneigh=[0, 8, 14], only_selected=False)
    )
    result = pipeline.compute()
    shells = np.asarray(result.attributes["Warren-Cowley parameters"])
    names_by_id = {
        particle_type.id: particle_type.name
        for particle_type in result.particles["Particle Type"].types
    }
    type_ids = np.array(result.particles.particle_type)
    ovito_names = [names_by_id[index] for index in np.sort(np.unique(type_ids))]
    for shell_index, shell in enumerate(report["shells"]):
        for center, neighbor in (
            (center, neighbor)
            for center in report["elements"]
            for neighbor in report["elements"]
        ):
            assert shells[
                shell_index, ovito_names.index(center), ovito_names.index(neighbor)
            ] == pytest.approx(
                    shell["alpha"][center][neighbor], abs=1e-6
                )
