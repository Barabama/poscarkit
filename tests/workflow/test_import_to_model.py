"""Import real table layouts and check which atoms land on each sublattice."""

import json
import tomllib
from collections import Counter

import pandas as pd
import pytest


@pytest.fixture
def import_model(cli, tmp_path):
    config = tmp_path / "prototype.toml"
    config.write_text(
        """[FCC]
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
    # Both rows represent Al12Ti20 in the expanded cell. T=1000 has Ti on
    # every 1a site, and T=2000 has Al on every 1a site. Bulk count alone
    # cannot detect a swap between these two rows.
    frame = pd.DataFrame({
        "T": [1000, 2000], "X(FCC,AL)": [0.375, 0.375], "X(FCC,TI)": [0.625, 0.625],
        "G(FCC)": [100.0, 200.0], "Y(FCC,AL)": [0.0, 1.0], "Y(FCC,TI)": [1.0, 0.0],
        "Y(FCC,AL#2)": [0.5, 1 / 6], "Y(FCC,TI#2)": [0.5, 5 / 6],
    })
    frame.iloc[::-1].to_csv(tmp_path / "two.csv", index=False)
    with pd.ExcelWriter(tmp_path / "two.xlsx", engine="openpyxl") as writer:
        frame[["T", "X(FCC,AL)", "X(FCC,TI)"]].to_excel(writer, sheet_name="X", index=False)
        frame[["T", "G(FCC)"]].to_excel(writer, sheet_name="G", index=False)
        y_columns = ["T", *(key for key in frame if key.startswith("Y("))]
        frame[y_columns].iloc[::-1].to_excel(writer, sheet_name="Y", index=False)

    def run(data, *args):
        return cli("import-to-model", "--csv", data, "--config", config,
                   "--phase", "fcc", "--factors", 2, 2, 2, "--seeds", 7, *args)

    return run


def _counts(path, read_l12):
    structure, geometry = read_l12(path, 3.774)
    return {group: Counter(structure[i].species_string for i in sites.values())
            for group, sites in geometry.items()}


@pytest.mark.parametrize("table", ["two.csv", "two.xlsx"])
def test_import_uses_source_temperature_not_spreadsheet_row_number(tmp_path, import_model, read_l12, table):
    result = import_model(table, "-t", 1000, 2000, "--name", "two")
    assert result.returncode == 0, result.stderr
    counts = {
        t: _counts(tmp_path / "output" / f"two_{t}K" / f"two_{t}K-shuffle1.vasp", read_l12)
        for t in (1000, 2000)
    }
    assert counts == {
        1000: {"1a": {"Ti": 8}, "3c": {"Al": 12, "Ti": 12}},
        2000: {"1a": {"Al": 8}, "3c": {"Al": 4, "Ti": 20}},
    }


@pytest.mark.parametrize("temperatures", [(2000,), (2000, 1000)], ids=["object", "array"])
def test_import_print_produces_one_json_document(import_model, temperatures):
    result = import_model("two.xlsx", "-t", *temperatures, "-o", "print")
    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    if len(temperatures) == 1:
        assert isinstance(payload, dict)  # Existing single-point scripts use keys directly.
        payload = [payload]
    assert [row["T"] for row in payload] == list(temperatures)
    assert payload[0]["sofs"]["1a"] == {"Al": 1.0}
    assert payload[0]["sofs"]["3c"] == pytest.approx({"Al": 1 / 6, "Ti": 5 / 6})
    if len(temperatures) > 1:
        assert payload[1]["sofs"] == {"1a": {"Ti": 1.0}, "3c": {"Al": 0.5, "Ti": 0.5}}


def test_saved_config_can_be_used_for_modeling(tmp_path, cli, import_model, read_l12):
    result = import_model("two.xlsx", "-t", 2000, "-o", "save-config", "--outdir", "saved")
    assert result.returncode == 0, result.stderr
    config = tmp_path / "saved" / "config_2000K.toml"
    with config.open("rb") as file:
        phase = tomllib.load(file)["FCC"]
    assert phase["1a"]["sofs"] == {"Al": 1.0}
    assert phase["3c"]["sofs"] == pytest.approx({"Al": 1 / 6, "Ti": 5 / 6}, abs=1e-6)

    result = cli("modeling", "--config", config, "--phase", "fcc", "--factors", 2, 2, 2,
                 "--seeds", 11, "--name", "saved")
    assert result.returncode == 0, result.stderr
    assert _counts(tmp_path / "output/saved/saved-shuffle1.vasp", read_l12) == {
        "1a": {"Al": 8}, "3c": {"Al": 4, "Ti": 20},
    }


def test_import_save_config_preserves_inline_layout_as_usable_sof_input(tmp_path, cli, import_model, read_l12):
    config = tmp_path / "prototype.toml"
    config.write_text(
        """# L12 prototype
[FCC]
cell = [3.774, 3.774, 3.774]
1a.atoms = ["Al", [[0, 0, 0]]]
1a.sofs = {Al = 1.0} # corner sites
3c.atoms = ["Ti", [[0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]]]
3c.sofs = {Ti = 1.0}
""",
        encoding="utf-8",
    )
    result = import_model("two.csv", "-t", 1000, "-o", "save-config", "--outdir", "saved")
    assert result.returncode == 0, result.stderr
    saved = tmp_path / "saved/config_1000K.toml"
    assert "# corner sites" in saved.read_text()
    result = cli("modeling", "--config", saved, "--phase", "fcc", "--factors", 2, 2, 2,
                 "--enable-sqs", "--iterations", 100, "--seeds", 7, "--name", "from-inline")
    assert result.returncode == 0, result.stderr
    model = tmp_path / "output/from-inline/from-inline-sqs-v2-seed7.vasp"
    assert _counts(model, read_l12) == {"1a": {"Ti": 8}, "3c": {"Al": 12, "Ti": 12}}


def test_import_to_model_uses_v2_for_sqs_and_retains_temperature_identity(tmp_path, import_model, read_l12):
    result = import_model("two.csv", "-t", 1000, 2000, "--enable-sqs", "--name", "sqs")
    assert result.returncode == 0, result.stderr
    for temperature, expected in ((1000, {"1a": {"Ti": 8}, "3c": {"Al": 12, "Ti": 12}}),
                                  (2000, {"1a": {"Al": 8}, "3c": {"Al": 4, "Ti": 20}})):
        name = f"sqs_{temperature}K"
        folder = tmp_path / "output" / name
        assert [item.name for item in folder.glob("*.vasp")] == [f"{name}-sqs-v2-seed7.vasp"]
        assert _counts(folder / f"{name}-sqs-v2-seed7.vasp", read_l12) == expected


def test_import_reports_missing_table_or_temperature(import_model):
    result = import_model("missing.csv", "-t", 1000)
    assert result.returncode != 0
    assert "not found" in result.stderr and "missing.csv" in result.stderr

    result = import_model("two.csv", "-o", "print")
    assert result.returncode != 0
    assert "No temperatures specified" in result.stderr
    assert not result.stdout.strip()


def test_exported_symbols_are_usable_in_poscar(tmp_path, import_model, read_l12):
    (tmp_path / "symbols.csv").write_text(
        "T,CO,CU,NI,CO#2,CU#2,NI#2\n1000,0.25,0.25,0.5,0.25,0.25,0.5\n", encoding="utf-8"
    )
    result = import_model("symbols.csv", "-t", 1000, "--name", "symbols")
    assert result.returncode == 0, result.stderr
    path = tmp_path / "output/symbols_1000K/symbols_1000K-shuffle1.vasp"
    assert _counts(path, read_l12) == {
        "1a": {"Co": 2, "Cu": 2, "Ni": 4}, "3c": {"Co": 6, "Cu": 6, "Ni": 12},
    }
