"""An analytic binary example checks the numbers users receive from thermo."""

import csv
from math import log

import numpy as np
import pandas as pd
import pytest
from PIL import Image


TDB = """\
ELEMENT CO FCC_A1 58.933 0 0 !
ELEMENT TI HCP_A3 47.867 0 0 !
TYPE_DEFINITION % SEQ * !
PHASE FCC % 2 0.25 0.75 !
CONSTITUENT FCC :CO,TI:CO,TI: !
FUNCTION GHSERCO 1.00 0; 6000 N !
PARAMETER G(FCC,CO:CO;0) 1.00 1000+2*T+GHSERCO#; 6000 N !
PARAMETER G(FCC,CO:TI;0) 1.00 2000+2*T; 6000 N !
PARAMETER G(FCC,TI:CO;0) 1.00 3000+2*T; 6000 N !
PARAMETER G(FCC,TI:TI;0) 1.00 6000+2*T; 6000 N !
"""


@pytest.fixture
def thermo(cli, tmp_path):
    (tmp_path / "binary.tdb").write_text(TDB, encoding="utf-8")
    with (tmp_path / "binary.csv").open("w", newline="", encoding="utf-8") as file:
        csv.writer(file).writerows([
            ["T", "X(FCC,CO)", "X(FCC,TI)", "Y(FCC,CO)", "Y(FCC,TI)",
             "Y(FCC,CO#2)", "Y(FCC,TI#2)", "G(FCC)"],
            [2000, 0.25, 0.75, 0.25, 0.75, 0.25, 0.75, -3000],
            [1500, 0.25, 0.75, 0, 1, 1 / 3, 2 / 3, -4000],
            [1000, 0.25, 0.75, 1, 0, 0, 1, -5000],
        ])

    def run(data="binary.csv", tdb="binary.tdb"):
        return cli("thermo", "--data", data, "--tdb", tdb, "--outdir", "output")

    return run


def test_thermo_csv_matches_analytic_reference_and_plot_is_readable(thermo, tmp_path):
    result = thermo()
    assert result.returncode == 0, result.stderr
    (csv_path,) = (tmp_path / "output").rglob("*.csv")
    table = pd.read_csv(csv_path)
    t = np.array([1000, 1500, 2000])
    r = 8.314462618  # J mol⁻¹ K⁻¹; not imported from the production calculation.
    s_star = -r * (0.25 * log(0.25) + 0.75 * log(0.75))
    s_partial = -0.75 * r * (log(1 / 3) / 3 + 2 * log(2 / 3) / 3)
    # Weights of AA, AB, BA and BB are 1/16, 3/16, 3/16 and 9/16.
    # The partial row mixes only on the 3c group, so its entropy tests the 3/4 weight.
    np.testing.assert_array_equal(table["T (K)"], t)
    # Source rows are 1-based data rows after the header: T=1000 is row 3, T=1500 row 2, T=2000 row 1.
    np.testing.assert_array_equal(table["source_row"], [3, 2, 1])
    np.testing.assert_array_equal(table["DeltaG_f_real (J/mol-atom)"], [-5000, -4000, -3000])
    np.testing.assert_allclose(table["DeltaG_f_random (J/mol-atom)"], 4375 + (2 - s_star) * t, rtol=0, atol=1)
    np.testing.assert_allclose(table["DeltaH_f_random (J/mol-atom)"], 4375, rtol=0, atol=1)
    np.testing.assert_allclose(table["DeltaS_f_random (J/mol-atom-K)"], s_star - 2, rtol=0, atol=5e-4)
    np.testing.assert_allclose(table["S_conf_real (J/mol-atom-K)"], [0, s_partial, s_star], rtol=0, atol=5e-4)
    np.testing.assert_allclose(table["S_conf_random (J/mol-atom-K)"], s_star, rtol=0, atol=5e-4)

    (png_path,) = (tmp_path / "output").rglob("*.png")
    with Image.open(png_path) as image:
        assert image.format == "PNG"
        image.load()


def test_thermo_reports_missing_endmember_without_writing_results(thermo, tmp_path):
    incomplete = "\n".join(line for line in TDB.splitlines() if "G(FCC,CO:TI;0)" not in line)
    (tmp_path / "missing-member.tdb").write_text(incomplete, encoding="utf-8")
    result = thermo(tdb="missing-member.tdb")
    assert result.returncode != 0
    assert "End-member parameter not found" in result.stderr and "FCC,CO:TI" in result.stderr
    assert not list((tmp_path / "output").rglob("*.csv"))


@pytest.mark.parametrize(("overrides", "missing"), [
    ({"data": "missing.csv"}, "missing.csv"), ({"tdb": "missing.tdb"}, "missing.tdb"),
])
def test_thermo_reports_missing_input_file(thermo, overrides, missing):
    result = thermo(**overrides)
    assert result.returncode != 0
    assert "file not found" in result.stderr and missing in result.stderr
