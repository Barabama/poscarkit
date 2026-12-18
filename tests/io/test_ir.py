import unittest
import tempfile
from pathlib import Path

import numpy as np

from src.io.ir import SOFData, get_sofs_at
from src.io.readers import read


def _make_sofdata(**overrides):
    """Build a SOFData with all-caps element symbols (as exported by
    Thermo-Calc / Pandat files)."""
    defaults = dict(
        source_path="dummy.csv",
        phase="FCC",
        site_ratios=[0.25, 0.75],
        T=np.array([1000.0, 1100.0]),
        Y_subl=[
            {"CO": np.array([1.0, 1.0])},
            {"CO": np.array([0.3, 0.3]), "CU": np.array([0.4, 0.4]),
             "NI": np.array([0.3, 0.3])},
        ],
        composition={"CO": 0.525, "CU": 0.3, "NI": 0.175},
        elements=["CO", "CU", "NI"],
    )
    defaults.update(overrides)
    return SOFData(**defaults)


class TestSOFDataCanonicalization(unittest.TestCase):
    """SOFData canonicalizes all-caps element symbols on construction."""

    def test_elements_canonicalized(self):
        ir = _make_sofdata()
        self.assertEqual(ir.elements, ["Co", "Cu", "Ni"])

    def test_tc_exact_rows_and_ambiguous_sheet_alignment(self):
        import pandas as pd

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "sample.csv"
            frame = pd.DataFrame({
                "T": [1000.0000002, 1000.0000001, 1000.0000001],
                "Y(FCC,AL)": [0, 1, .4], "Y(FCC,NI)": [1, 0, .6],
                "Y(FCC,AL#2)": [1, 0, .7], "Y(FCC,NI#2)": [0, 1, .3],
                "G(FCC)": [10, 20, 30],
            })
            frame.to_csv(path, index=False)
            data = read(str(path), "FCC")
            self.assertEqual(data.T.tolist(), [1000.0000001, 1000.0000001, 1000.0000002])
            self.assertEqual(data.source_rows, [1, 2, 0])
            self.assertEqual(data.G_real.tolist(), [20, 30, 10])
            path = path.with_suffix(".xlsx")
            with pd.ExcelWriter(path, engine="openpyxl") as writer:
                frame.drop(columns="G(FCC)").to_excel(writer, index=False, sheet_name="occ")
                frame[["T", "G(FCC)"]].to_excel(writer, index=False, sheet_name="energy")
            with self.assertRaisesRegex(ValueError, "instance key"):
                read(str(path), "FCC")
            path.unlink()

    def test_composition_keys_canonicalized(self):
        ir = _make_sofdata()
        self.assertEqual(sorted(ir.composition.keys()), ["Co", "Cu", "Ni"])

    def test_ysubl_keys_canonicalized(self):
        ir = _make_sofdata()
        for y in ir.Y_subl:
            for elem in y:
                self.assertTrue(
                    elem.istitle() and len(elem) <= 2,
                    f"non-canonical symbol {elem!r} in Y_subl",
                )
        self.assertIn("Co", ir.Y_subl[0])
        self.assertIn("Ni", ir.Y_subl[1])

    def test_validations_still_run(self):
        """Canonicalization does not bypass structural validation."""
        with self.assertRaises(ValueError):
            # length mismatch: 3 site ratios vs 2 Y_subl entries
            _make_sofdata(site_ratios=[0.4, 0.3, 0.3])
        with self.assertRaises(ValueError):
            # does not sum to 1.0: 0.2 + 0.7 = 0.9
            _make_sofdata(site_ratios=[0.2, 0.7])

    def test_temperature_selection_requires_exact_match_by_default(self):
        ir = _make_sofdata(
            T=np.array([1000.1, 1000.9]),
            Y_subl=[{"CO": np.array([1.0, 0.0]), "NI": np.array([0.0, 1.0])},
                    {"NI": np.array([1.0, 1.0])}],
        )
        with self.assertRaisesRegex(ValueError, "absent"):
            get_sofs_at(ir, 3500)
        self.assertEqual(get_sofs_at(ir, 1000.1)["1a"], {"Co": 1.0})
        self.assertEqual(get_sofs_at(ir, 3500, temperature_policy="nearest")["1a"], {"Ni": 1.0})


if __name__ == "__main__":
    unittest.main()
