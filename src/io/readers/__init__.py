"""Format auto-detection and reader dispatch."""

import os
import re

import pandas as pd

from src.io.ir import SOFData

_RE_PANDAT = re.compile(r"y\([^)]*@[^)]*\)", re.IGNORECASE)
_RE_TC_EXPS = re.compile(r"[XY]\([^)]*,[^)]*\)")


def _detect_from_columns(cols: list[str]) -> str:
    """Detect format from column name patterns."""
    for c in cols:
        if _RE_PANDAT.search(str(c)):
            return "pandat"
    for c in cols:
        if _RE_TC_EXPS.search(str(c)):
            return "tc_exps"
    return "teacher"


def detect_format(path: str) -> str:
    """Detect upstream format: 'tc_exps' | 'pandat' | 'teacher'.

    Logic:
      1. Multi-sheet xlsx: collect columns from ALL sheets, detect by pattern.
      2. Column pattern: y(...@...) → pandat, X/Y(...,...) → tc_exps, else teacher.
    """
    if not os.path.isfile(path):
        raise FileNotFoundError(f"File not found: {path}")

    if path.endswith((".xlsx", ".xls")):
        with pd.ExcelFile(path) as workbook:
            all_cols = []
            for sheet in workbook.sheet_names:
                header = pd.read_excel(workbook, sheet_name=sheet, nrows=0)
                all_cols.extend(str(column) for column in header.columns)
            return _detect_from_columns(all_cols)
    else:
        df = pd.read_csv(path, nrows=0, dtype=str)

    return _detect_from_columns([str(c) for c in df.columns])


def read(path: str, phase_hint: str | None = None) -> SOFData:
    """Auto-detect format and read into SOFData.

    Args:
        path: Path to xlsx/xls/csv file.
        phase_hint: Optional phase override (e.g. 'FCC' for teacher format).

    Returns:
        SOFData dataclass.
    """
    fmt = detect_format(path)

    if fmt == "tc_exps":
        from src.io.readers.tc_exps import read_tc_exps
        return read_tc_exps(path, phase_hint=phase_hint)

    elif fmt == "pandat":
        from src.io.readers.pandat import read_pandat
        return read_pandat(path, phase_hint=phase_hint)

    elif fmt == "teacher":
        from src.io.readers.teacher import read_teacher
        return read_teacher(path, phase_hint=phase_hint)

    raise ValueError(f"Unknown format: {fmt}")
