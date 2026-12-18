"""Public modeling behavior for the opt-in SOF-SQS-v2 backend."""

from __future__ import annotations

from collections import Counter
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest
from pymatgen.io.vasp import Poscar
from src.modeling.sof_sqs import integerize_targets


FACTORS = (2, 2, 3)


def test_disjoint_support_cli_readback(tmp_path, cli):
    config = tmp_path / "disjoint.toml"
    config.write_text('''[B2]
cell = [3, 3, 3]
A.atoms = ["Ni", [[0, 0, 0]]]
B.atoms = ["Ni", [[0.5, 0.5, 0.5]]]
A.sofs = {Al=0.5625, Co=0.4375}
B.sofs = {Fe=0.2925, Ni=0.29125, Ti=0.41625}
''', encoding="utf-8")
    result = cli("modeling", "--config", config, "--phase", "B2", "--name", "joint",
                 "--factors", 2, 2, 2, "--enable-sqs", "--nneigh", 0, 8, "--iterations", 10)
    assert result.returncode == 0, result.stderr
    folder = tmp_path / "output/joint"
    manifest = json.loads((folder / "joint-sqs-v2-manifest.json").read_text())
    run = manifest["runs"][0]
    path = folder / run["poscar"]
    assert hashlib.sha256(path.read_bytes()).hexdigest() == run["poscar_sha256"]
    structure = Poscar.from_file(path).structure
    grid = structure.frac_coords * 4
    np.testing.assert_allclose(grid, np.rint(grid), atol=1e-8)
    sites = {tuple(key): atom.species_string for key, atom in zip(np.rint(grid).astype(int) % 4, structure, strict=True)}
    assert len(sites) == len(structure) == 16
    for parity, expected in enumerate((Counter(Al=5, Co=3), Counter(Fe=3, Ni=2, Ti=3))):
        assert Counter(sites[tuple(2 * np.array(key) + parity)] for key in np.ndindex(2, 2, 2)) == expected
    assert Counter(sites.values()) == manifest["integerization"]["actual_total_counts"]


def test_joint_rounding_balances_shared_elements():
    targets = {name: {"Al": 0.5, "Ni": 0.5} for name in ("A", "B")}
    result = integerize_targets(["A", "B"], ["Al", "Ni"], np.array([0, 1]), targets)
    np.testing.assert_array_equal(result["counts"], [[1, 0], [0, 1]])


def test_joint_integerization_respects_group_support_and_matches_brute_force_oracle():
    groups = ["A", "B"]
    elements = ["Al", "Co", "Fe", "Ni", "Ti"]
    labels = np.repeat([0, 1], 8)
    targets = {
        "A": {"Al": 0.5625, "Co": 0.4375},
        "B": {"Fe": 0.2925, "Ni": 0.29125, "Ti": 0.41625},
    }
    manifest = integerize_targets(groups, elements, labels, targets)
    actual = manifest["counts"]

    choices = []
    for group in groups:
        allowed = [element for element in elements if targets[group].get(element, 0) > 0]
        capacity = 8
        options = []
        for first in range(capacity + 1):
            for second in range(capacity - first + 1):
                if len(allowed) == 2:
                    vector = {allowed[0]: first, allowed[1]: second, "remainder": capacity - first - second}
                    if vector["remainder"]:
                        continue
                else:
                    third = capacity - first - second
                    vector = dict(zip(allowed, (first, second, third), strict=True))
                error = sum(
                    (vector.get(element, 0) - 8 * targets[group].get(element, 0)) ** 2
                    for element in elements
                )
                tie = sum(index * vector.get(element, 0) for index, element in enumerate(elements))
                options.append((error, tie, vector))
        choices.append(options)
    oracle = min(
        (
            round(left[0] + right[0], 12), left[1] + right[1],
            tuple(left[2].get(element, 0) for element in elements),
            tuple(right[2].get(element, 0) for element in elements),
        )
        for left in choices[0] for right in choices[1]
    )
    expected = np.asarray([oracle[2], oracle[3]])
    np.testing.assert_array_equal(actual, expected)
    np.testing.assert_array_equal(actual, [[5, 3, 0, 0, 0], [0, 0, 3, 2, 3]])


def _b2_config(path: Path) -> Path:
    path.write_text(
        """[B2]
cell = [3.0, 3.0, 3.0]
A.atoms = ["Al", [[0, 0, 0]]]
B.atoms = ["Al", [[0.5, 0.5, 0.5]]]

[B2.A.sofs]
Al = 0.8333333333333334
Ti = 0.16666666666666666

[B2.B.sofs]
Al = 0.9166666666666666
Zr = 0.08333333333333333
""",
        encoding="utf-8",
    )
    return path


def _run_b2(cli, config: Path, outdir: Path, *extra: str):
    return cli(
        "modeling", "--config", config, "--phase", "b2", "--name", "b2",
        "--outdir", outdir, "--factors", *FACTORS,
        "--enable-sqs", "--sqs-engine", "v2", *extra,
    )


def _independent_pair_scores(structure, inferred, manifest, shell_distances):
    elements = manifest["elements"]
    groups = manifest["groups"]
    group_index = {group: index for index, group in enumerate(groups)}
    element_index = {element: index for index, element in enumerate(elements)}
    atom_mapping = inferred["atom_mapping"]
    shell_distances = np.asarray(shell_distances, dtype=float)
    center, neighbor, _, distances = structure.get_neighbor_list(shell_distances[-1] + 1e-6)
    widths = np.diff(manifest["pair_graph"]["boundaries"])
    assert len(center) == len(structure) * int(widths.sum())
    counts = np.zeros((len(widths), len(groups), len(groups), len(elements), len(elements)), dtype=int)
    edges = np.zeros((len(widths), len(groups), len(groups)), dtype=int)
    for first, second, distance in zip(center, neighbor, distances, strict=True):
        shell = int(np.argmin(np.abs(shell_distances - distance)))
        assert distance == pytest.approx(shell_distances[shell], abs=1e-7)
        g0 = group_index[atom_mapping[int(first)]["group"]]
        g1 = group_index[atom_mapping[int(second)]["group"]]
        e0 = element_index[structure[int(first)].specie.symbol]
        e1 = element_index[structure[int(second)].specie.symbol]
        counts[shell, g0, g1, e0, e1] += 1
        edges[shell, g0, g1] += 1
    frequencies = np.divide(
        counts,
        edges[..., None, None],
        out=np.zeros_like(counts, dtype=float),
        where=edges[..., None, None] > 0,
    )

    group_counts = manifest["integerization"]["group_counts"]
    target_s = np.zeros((len(groups), len(groups), len(elements), len(elements)), dtype=float)
    for first, group_a in enumerate(groups):
        n_a = sum(group_counts[group_a].values())
        counts_a = np.asarray([group_counts[group_a].get(element, 0) for element in elements])
        for second, group_b in enumerate(groups):
            n_b = sum(group_counts[group_b].values())
            frac_b = np.asarray([group_counts[group_b].get(element, 0) for element in elements]) / n_b
            if first == second:
                target_s[first, second] = (
                    np.outer(counts_a, counts_a) - np.diag(counts_a)
                ) / (n_a * (n_a - 1))
            else:
                target_s[first, second] = np.outer(counts_a / n_a, frac_b)

    total_counts = manifest["integerization"]["actual_total_counts"]
    total = np.asarray([total_counts[element] for element in elements])
    target_r = (np.outer(total, total) - np.diag(total)) / (total.sum() * (total.sum() - 1))
    target_s = np.broadcast_to(target_s, frequencies.shape)
    active = np.broadcast_to((edges > 0)[..., None, None], frequencies.shape)
    score_s = np.sqrt(np.mean((frequencies[active] - target_s[active]) ** 2)) * 100
    target_r_by_block = np.broadcast_to(target_r, frequencies.shape)
    score_r = np.sqrt(np.mean((frequencies[active] - target_r_by_block[active]) ** 2)) * 100
    return score_s, score_r


def test_v2_outputs_only_requested_structures_and_scores_frozen_b2_targets(tmp_path, cli):
    config = _b2_config(tmp_path / "b2.toml")
    result = _run_b2(
        cli, config, "v2-only", "--seeds", 11, "--iterations", 80,
        "--nneigh", 0, 8, "--strict-total-counts", "Al=21", "Ti=2", "Zr=1",
    )
    assert result.returncode == 0, result.stderr + result.stdout
    output = tmp_path / "v2-only" / "b2"
    structures = sorted(output.glob("*.vasp"))
    assert [path.name for path in structures] == ["b2-sqs-v2-seed11.vasp"]
    assert "Generated 1 structures" in result.stdout + result.stderr

    manifest = json.loads((output / "b2-sqs-v2-manifest.json").read_text(encoding="utf-8"))
    assert manifest["control_methods_included"] is False
    assert [run["method"] for run in manifest["runs"]] == ["sof-sqs-v2"]
    assert manifest["integerization"]["group_counts"] == {
        "A": {"Al": 10, "Ti": 2, "Zr": 0},
        "B": {"Al": 11, "Ti": 0, "Zr": 1},
    }
    assert manifest["integerization"]["actual_total_counts"] == {"Al": 21, "Ti": 2, "Zr": 1}
    assert manifest["pair_graph"]["directed_edges_by_shell_group"] == [[[0, 96], [96, 0]]]

    poscar = structures[0]
    structure = Poscar.from_file(poscar).structure
    assert len(structure) == 24
    assert len(structure.composition.elements) == 3
    inferred_path = Path(str(poscar) + ".sof-inference.json")
    inferred_result = cli(
        "sof-infer", "--input", poscar, "--template", output / "b2-sqs-v2-template.json",
    )
    assert inferred_result.returncode == 0, inferred_result.stderr + inferred_result.stdout
    inferred = json.loads(inferred_path.read_text(encoding="utf-8"))
    assert inferred["groups"]["A"]["counts"] == {"Al": 10, "Ti": 2}
    assert inferred["groups"]["B"]["counts"] == {"Al": 11, "Zr": 1}

    score_s, score_r = _independent_pair_scores(
        structure, inferred, manifest, [3.0 * np.sqrt(3.0) / 2.0]
    )
    assert manifest["runs"][0]["group_pair_to_S_pp"] == pytest.approx(score_s, abs=1e-10)
    assert manifest["runs"][0]["group_pair_to_R_pp"] == pytest.approx(score_r, abs=1e-10)

    sro_dir = tmp_path / "sro"
    sro_result = cli(
        "sro", "--input", poscar, "--outdir", sro_dir,
        "--nneigh", 0, 8, "--template", output / "b2-sqs-v2-template.json",
    )
    assert sro_result.returncode == 0, sro_result.stderr + sro_result.stdout
    sro = json.loads((sro_dir / f"{poscar.name}.sro.json").read_text(encoding="utf-8"))
    assert sro["status"] == "ok"
    assert len(sro["directed_edges"]) == 192


def test_v2_control_methods_use_same_template_with_nonzero_origin(tmp_path, cli):
    config = _b2_config(tmp_path / "b2.toml")
    explicit_template = tmp_path / "shifted-template.json"
    explicit_template.write_text(json.dumps({
        "schema": "poscarkit.site-template/v1",
        "lattice": [[3.0, 0, 0], [0, 3.0, 0], [0, 0, 3.0]],
        "sites": [
            {"site_id": "A-1", "fractional": [0, 0, 0], "group": "A"},
            {"site_id": "B-1", "fractional": [0.5, 0.5, 0.5], "group": "B"},
        ],
        "factors": list(FACTORS),
        "origin": [0.1, 0.05, 0.0],
        "origin_convention": "shifted test origin in the expanded cell",
    }), encoding="utf-8")
    result = _run_b2(
        cli, config, "controls", "--template", explicit_template,
        "--compare-methods", "--seeds", 7, "--iterations", 100, "--nneigh", 0, 8,
    )
    assert result.returncode == 0, result.stderr + result.stdout
    output = tmp_path / "controls" / "b2"
    manifest = json.loads((output / "b2-sqs-v2-manifest.json").read_text(encoding="utf-8"))
    assert manifest["control_methods_included"] is True
    assert {run["method"] for run in manifest["runs"]} == {"normal-sqs", "sof-shuffle", "sof-sqs-v2"}
    assert sum(path.suffix == ".vasp" for path in output.iterdir()) == 3
    normal = next(run for run in manifest["runs"] if run["method"] == "normal-sqs")
    assert normal["seed"] is None
    assert normal["budget"]["rng_seed_controlled"] is False
    assert normal["budget"]["objective_evaluation_count"] is None
    assert manifest["duplicates"]["unique_configurations"] <= 3
    assert all(run["duplicate_members"] for run in manifest["runs"])

    template_path = output / manifest["template"]["path"]
    for run in manifest["runs"]:
        poscar = output / run["poscar"]
        infer = cli("sof-infer", "--input", poscar, "--template", template_path)
        assert infer.returncode == 0, infer.stderr + infer.stdout
        structure = Poscar.from_file(poscar).structure
        # pymatgen writes one contiguous species block per VASP header symbol.
        lines = poscar.read_text(encoding="utf-8").splitlines()
        assert len(lines[5].split()) == len(set(lines[5].split()))
        assert Counter(structure.composition.get_el_amt_dict()) == Counter({"Al": 21, "Ti": 2, "Zr": 1})


def test_v2_supports_seven_elements_and_one_site_group(tmp_path, cli):
    seven_config = tmp_path / "seven.toml"
    seven_config.write_text(
        """[B2]
cell = [3.0, 3.0, 3.0]
A.atoms = ["Al", [[0, 0, 0]]]
B.atoms = ["Al", [[0.5, 0.5, 0.5]]]
[B2.A.sofs]
Al = 0.16666666666666666
Ti = 0.16666666666666666
Zr = 0.16666666666666666
Nb = 0.16666666666666666
Ta = 0.16666666666666666
Hf = 0.16666666666666666
[B2.B.sofs]
Al = 0.25
Ti = 0.08333333333333333
Zr = 0.16666666666666666
Nb = 0.16666666666666666
Ta = 0.16666666666666666
Cr = 0.16666666666666666
""",
        encoding="utf-8",
    )
    seven = _run_b2(
        cli, seven_config, "seven", "--seeds", 3, "--iterations", 20, "--nneigh", 0, 8,
    )
    assert seven.returncode == 0, seven.stderr + seven.stdout
    seven_manifest = json.loads((tmp_path / "seven" / "b2" / "b2-sqs-v2-manifest.json").read_text())
    assert len(seven_manifest["elements"]) == 7
    assert sum(seven_manifest["integerization"]["actual_total_counts"].values()) == 24

    one_group = tmp_path / "one-group.toml"
    one_group.write_text(
        """[BCC]
cell = [3.0, 3.0, 3.0]
bulk.atoms = ["Al", [[0, 0, 0], [0.5, 0.5, 0.5]]]
[BCC.bulk.sofs]
Al = 0.5
Ti = 0.5
""",
        encoding="utf-8",
    )
    single = cli(
        "modeling", "--config", one_group, "--phase", "bcc", "--name", "single",
        "--outdir", "single", "--factors", 2, 2, 2,
        "--enable-sqs", "--sqs-engine", "v2", "--seeds", 5,
        "--iterations", 20, "--nneigh", 0, 8,
    )
    assert single.returncode == 0, single.stderr + single.stdout
    single_manifest = json.loads((tmp_path / "single" / "single" / "single-sqs-v2-manifest.json").read_text())
    assert single_manifest["groups"] == ["bulk"]
    assert single_manifest["integerization"]["actual_total_counts"] == {"Al": 8, "Ti": 8}


def test_v2_rejects_infeasible_or_duplicate_seed_requests(tmp_path, cli):
    config = _b2_config(tmp_path / "b2.toml")
    infeasible = _run_b2(
        cli, config, "infeasible", "--seeds", 2, "--iterations", 10,
        "--nneigh", 0, 8, "--strict-total-counts", "Al=10", "Ti=13", "Zr=1",
    )
    assert infeasible.returncode != 0
    assert "maximum_sites_allowed_by_SOFS" in infeasible.stderr
    assert '"element": "Ti"' in infeasible.stderr
    duplicate = _run_b2(
        cli, config, "duplicate", "--seeds", 2, 2, "--iterations", 10, "--nneigh", 0, 8,
    )
    assert duplicate.returncode != 0
    assert "seeds must be unique" in duplicate.stderr


def test_b2_seed3_v2_improves_cross_group_pairs_over_sof_shuffle(tmp_path, cli):
    config = _b2_config(tmp_path / "b2.toml")
    result = _run_b2(
        cli, config, "seed3", "--compare-methods", "--seeds", 3,
        "--iterations", 4000, "--nneigh", 0, 8, 14, 26,
    )
    assert result.returncode == 0, result.stderr + result.stdout
    manifest = json.loads(
        (tmp_path / "seed3" / "b2" / "b2-sqs-v2-manifest.json").read_text(encoding="utf-8")
    )
    shuffle = next(run for run in manifest["runs"] if run["method"] == "sof-shuffle")
    optimized = next(run for run in manifest["runs"] if run["method"] == "sof-sqs-v2")
    assert shuffle["seed"] == optimized["seed"] == 3
    assert optimized["budget"]["proposal_count"] == 4000
    assert optimized["budget"]["objective_evaluation_count"] > 1
    assert optimized["group_pair_to_S_pp"] == pytest.approx(0.55317506, abs=1e-7)
    assert shuffle["group_pair_to_S_pp"] == pytest.approx(1.2903796, abs=1e-7)
    assert optimized["cross_group_pair_to_S_pp"] < shuffle["cross_group_pair_to_S_pp"]

    output = tmp_path / "seed3" / "b2"
    template = output / manifest["template"]["path"]
    shell_radii = [3.0 * np.sqrt(3.0) / 2.0, 3.0, 3.0 * np.sqrt(2.0)]
    for run in (shuffle, optimized):
        poscar = output / run["poscar"]
        inferred_result = cli("sof-infer", "--input", poscar, "--template", template)
        assert inferred_result.returncode == 0, inferred_result.stderr + inferred_result.stdout
        inferred = json.loads(Path(str(poscar) + ".sof-inference.json").read_text(encoding="utf-8"))
        structure = Poscar.from_file(poscar).structure
        independent_s, independent_r = _independent_pair_scores(
            structure, inferred, manifest, shell_radii
        )
        assert run["group_pair_to_S_pp"] == pytest.approx(independent_s, abs=1e-10)
        assert run["group_pair_to_R_pp"] == pytest.approx(independent_r, abs=1e-10)
