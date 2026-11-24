"""The modeling CLI must deliver usable structures, not just a supercell template."""

import csv
from collections import Counter
from itertools import combinations_with_replacement
from math import sqrt

import pytest


@pytest.fixture
def model(cli, tmp_path):
    def run(sof_1a, *args):
        config = tmp_path / "prototype.toml"
        config.write_text(
            f"""[FCC]
cell = [3.8, 3.8, 3.8]
1a.atoms = ["Al", [[0, 0, 0]]]
3c.atoms = ["Ti", [[0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]]]

[FCC.1a.sofs]
{sof_1a}

[FCC.3c.sofs]
Al = 0.25
Ti = 0.25
Zr = 0.5
""",
            encoding="utf-8",
        )
        return cli("modeling", "--config", config, "--phase", "fcc", "--name", "l12",
                   "--factors", 2, 2, 2, *args)

    return run


def _read_models(model_dir, mode, batches, read_l12):
    paths = sorted(model_dir.glob(f"l12-{mode}[0-9]*.vasp"))
    models = [path for path in paths if path.stem.removeprefix(f"l12-{mode}").isdigit()]
    assert len(models) == batches, f"Expected {batches} complete models, found {models}"
    with (model_dir / "l12-sof-integers.csv").open(newline="", encoding="utf-8") as file:
        rows = list(csv.DictReader(file))

    assignments = []
    for path in models:
        structure, geometry = read_l12(path, 3.8)
        occupancy = {
            group: {coord: structure[i].species_string for coord, i in sites.items()}
            for group, sites in geometry.items()
        }
        for group, sites in occupancy.items():
            logged = {row["Element"]: int(row["Adjusted"]) for row in rows
                      if row["Site"].partition("-")[0] == group}
            assert all(count >= 0 for count in logged.values())
            assert +Counter(logged) == Counter(sites.values())
        assignments.append((structure, geometry, occupancy))
    return assignments, rows


def test_shuffle_fills_rounded_sites_and_repeats_coordinate_occupancy(tmp_path, model, read_l12):
    # On eight 1a sites the raw counts are 1.51, 1.45, 1.39, 1.34 and 2.31.
    # Nearest integers fill seven sites; adding a Ti is the closest correction.
    sof = "Al = 0.18875\nTi = 0.18125\nZr = 0.17375\nNb = 0.1675\nTa = 0.28875"
    runs = []
    for output, seeds in (("first", (17, 29, 41)), ("repeat", (41, 17, 29))):
        result = model(sof, "--outdir", output, "--batch-size", 3, "--seeds", *seeds)
        assert result.returncode == 0, result.stderr
        assignments, rows = _read_models(tmp_path / output / "l12", "shuffle", 3, read_l12)
        ti = next(row for row in rows if row["Site"].startswith("1a-") and row["Element"] == "Ti")
        assert (int(ti["Rounded"]), int(ti["Adjusted"])) == (1, 2)
        for _, _, occupancy in assignments:
            assert Counter(occupancy["1a"].values()) == Counter(Al=2, Ti=2, Zr=1, Nb=1, Ta=2)
            assert Counter(occupancy["3c"].values()) == Counter(Al=6, Ti=6, Zr=12)
        runs.append({seed: occupancy for seed, (_, _, occupancy) in zip(seeds, assignments, strict=True)})

    assert runs[0] == runs[1], "A shuffle seed must reproduce species at each site"
    assert any(occupancy != runs[0][17] for occupancy in runs[0].values()), "All seeds gave the same layout"


def _pair_error(structure, indices, nearest):
    """Mean squared 3c bond-frequency error against independent mixing."""
    selected = set(indices)
    counts = Counter(
        tuple(sorted((structure[i].species_string, neighbor.species_string)))
        for i in selected
        for neighbor in structure.get_neighbors(structure[i], nearest + 1e-6)
        if neighbor.index in selected and abs(neighbor.nn_distance - nearest) < 1e-6
    )
    # The 24 face centers have eight same-group first neighbors each. Count
    # directed bonds here; the independent-mixing reference uses the same basis.
    assert sum(counts.values()) == 192
    fractions = {"Al": 0.25, "Ti": 0.25, "Zr": 0.5}
    return sum(
        (counts[a, b] / 192 - fractions[a] * fractions[b] * (1 if a == b else 2)) ** 2
        for a, b in combinations_with_replacement(fractions, 2)
    ) / 6


def test_sqs_v1_preserves_shared_elements_and_reduces_visible_clustering(tmp_path, model, read_l12):
    result = model("Al = 0.5\nTi = 0.5", "--enable-sqs", "--sqs-engine", "v1", "--iterations", 2000, "--batch-size", 2)
    assert result.returncode == 0, result.stderr
    assignments, _ = _read_models(tmp_path / "output" / "l12", "sqsgen", 2, read_l12)
    for structure, geometry, occupancy in assignments:
        assert Counter(occupancy["1a"].values()) == Counter(Al=4, Ti=4)
        assert Counter(occupancy["3c"].values()) == Counter(Al=6, Ti=6, Zr=12)
        indices = [geometry["3c"][coord] for coord in sorted(geometry["3c"])]
        segregated = structure.copy()
        for i, element in zip(indices, ["Al"] * 6 + ["Ti"] * 6 + ["Zr"] * 12, strict=True):
            segregated.replace(i, element)
        nearest = 3.8 / sqrt(2)
        assert _pair_error(structure, indices, nearest) < _pair_error(segregated, indices, nearest)


@pytest.mark.parametrize("sof", ["", "Al = 0.0\nTi = 0.0"], ids=["use-template-element", "reject-zero-sum"])
def test_empty_sof_and_zero_sum_have_different_user_outcomes(tmp_path, model, read_l12, sof):
    result = model(sof, "--seeds", 17)
    if sof:
        assert result.returncode != 0
        assert "site 1a" in result.stderr and "zero" in result.stderr
    else:
        assert result.returncode == 0, result.stderr
        assignments, _ = _read_models(tmp_path / "output" / "l12", "shuffle", 1, read_l12)
        assert Counter(assignments[0][2]["1a"].values()) == Counter(Al=8)
