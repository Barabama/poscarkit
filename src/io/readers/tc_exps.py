"""Reader for Thermo-Calc tc_exps format (single-sheet and multi-sheet XLSX).

Column convention (single-sheet or after merge):
  - T: temperature
  - Y(PHASE,EL): site fraction on sublattice 1
  - Y(PHASE,EL#N): site fraction on sublattice N
  - X(PHASE,EL): overall mole fraction
  - G(PHASE): phase Gibbs energy
"""

import re
from collections import Counter

import numpy as np
import pandas as pd

from src.io.ir import SOFData, get_site_ratios

_RE_COL_HAS_PHASE = re.compile(r"[YGHX]\((\w+)", re.IGNORECASE)


def read_tc_exps(path: str, phase_hint: str | None = None) -> SOFData:
    """Read Thermo-Calc exported data (XLSX or CSV) into SOFData.

    Handles:
      - Multi-sheet XLSX: finds Y, G, X sheets by column patterns, aligns T.
      - Single-sheet XLSX/CSV: all columns in one table.
    """
    source_sheet_names = None
    if path.endswith(".csv"):
        df = pd.read_csv(path, float_precision="round_trip", skip_blank_lines=False)
        df.columns = [str(c).strip() for c in df.columns]
        df_y = df_g = df_h = df_s = df_x = df
    else:
        with pd.ExcelFile(path) as workbook:
            sheets = pd.read_excel(workbook, sheet_name=None)
        source_sheet_names = {}
        for sheet, frame in sheets.items():
            frame.columns = [str(column).strip() for column in frame.columns]
            frame.attrs["sheet"] = sheet
            for kind in ("Y", "G", "H", "S", "X"):
                if any(column.upper().startswith(f"{kind}(") for column in frame.columns):
                    if kind in source_sheet_names:
                        raise ValueError(f"Multiple TC {kind} sheets require an explicit instance key")
                    source_sheet_names[kind] = sheet
        if "Y" not in source_sheet_names:
            raise ValueError("Missing TC Y sheet")
        df_y = sheets[source_sheet_names["Y"]]
        df_g, df_h, df_s, df_x = (sheets.get(source_sheet_names.get(kind), df_y)
                                  for kind in ("G", "H", "S", "X"))

    phase_blocks = _phases_from_columns(df_y, df_g, df_h, df_s, df_x)
    if phase_hint:
        phase = phase_hint.upper()
        if phase not in phase_blocks:
            raise ValueError(
                f"TC phase {phase!r} was not found; available phases: "
                f"{', '.join(phase_blocks) or '(none)'}"
            )
    elif len(phase_blocks) == 1:
        phase = phase_blocks[0]
    elif len(phase_blocks) > 1:
        raise ValueError(
            f"Multiple TC phase blocks found: {', '.join(phase_blocks)}; "
            "select one explicitly with --phase"
        )
    else:
        raise ValueError("No TC phase blocks found in Y/G/H/S/X columns")

    original_rows = np.arange(len(df_y))
    if phase_hint and "phase_name" in df_y.columns:
        phases = df_y["phase_name"].astype(str).str.strip().str.upper().to_numpy()
        selected_rows = np.flatnonzero(phases == phase)
        if not len(selected_rows):
            raise ValueError(f"No TC source rows have phase_name={phase!r}")
        original_y = df_y
        df_y = df_y.iloc[selected_rows].reset_index(drop=True)
        original_rows = selected_rows
        for kind, table in (("G", df_g), ("H", df_h), ("S", df_s), ("X", df_x)):
            if table is original_y:
                if kind == "G":
                    df_g = df_y
                elif kind == "H":
                    df_h = df_y
                elif kind == "S":
                    df_s = df_y
                else:
                    df_x = df_y
            elif "phase_name" in table.columns:
                table_phases = table["phase_name"].astype(str).str.strip().str.upper().to_numpy()
                table = table.iloc[np.flatnonzero(table_phases == phase)].reset_index(drop=True)
                if kind == "G":
                    df_g = table
                elif kind == "H":
                    df_h = table
                elif kind == "S":
                    df_s = table
                else:
                    df_x = table

    site_ratios = get_site_ratios(phase)

    T = np.sort(df_y[_find_T_col(df_y)].to_numpy(dtype=float), kind="stable")
    if len(np.unique(T)) != len(T):
        for table, prefix in ((df_g, "G("), (df_h, "H("), (df_s, "S(")):
            if table is not df_y and any(column.startswith(prefix) for column in table.columns):
                if table.attrs.get("sheet") != df_y.attrs.get("sheet"):
                    raise ValueError("Duplicate temperatures across TC sheets require an explicit instance key")
    selected_y_rows = _T_indices(df_y, T)
    source_rows = original_rows[selected_y_rows].tolist()

    try:
        composition = _extract_composition_from_x(df_x, phase)
    except ValueError:
        # No X sheet — derive composition from Y site fractions + site ratios
        composition = _derive_composition_from_y(df_y, phase, site_ratios)

    elements = sorted(set(composition) | {
        match.group(1).upper() for column in df_y.columns
        if (match := re.fullmatch(rf"Y\({re.escape(phase)},\s*(\w+)(?:#\d+)?\)", column, re.I))
    })

    Y_subl = _extract_Y_columns(df_y, phase, elements, T)

    G_real = _extract_G_real(df_g, phase, T)
    H_real = _extract_H_real(df_h, phase, T)
    S_real = _extract_S_real(df_s, phase, T)

    return SOFData(
        source_path=path,
        phase=phase,
        site_ratios=site_ratios,
        T=T,
        Y_subl=Y_subl,
        composition=composition,
        elements=elements,
        G_real=G_real,
        H_real=H_real,
        S_real=S_real,
        source_rows=source_rows,
        source_phases=(df_y["phase_name"].iloc[selected_y_rows].astype(str).str.strip().tolist()
                       if "phase_name" in df_y else None),
        source_sheets=(
            [source_sheet_names["Y"]] * len(source_rows)
            if source_sheet_names is not None else None
        ),
        source_sheet_names=source_sheet_names,
        source_columns={
            "Y": [str(column) for column in df_y.columns],
            "G": [str(column) for column in df_g.columns],
        },
        phase_selection="explicit" if phase_hint else "single-phase-auto",
    )


def _find_T_col(df: pd.DataFrame) -> str:
    for col in df.columns:
        if str(col).strip().upper() == "T":
            return col
    raise ValueError("Missing T column in TC table")


def _T_indices(df: pd.DataFrame, T_common: np.ndarray) -> np.ndarray:
    temperatures = df[_find_T_col(df)].to_numpy(dtype=float)
    if Counter(temperatures) != Counter(T_common):
        raise ValueError("TC source temperature rows do not match across sheets")
    used: Counter[float] = Counter()
    indices = []
    for temperature in T_common:
        candidates = np.flatnonzero(temperatures == temperature)
        occurrence = used[float(temperature)]
        if occurrence >= len(candidates):
            raise ValueError(
                f"TC table has too few rows at T={temperature}; cannot align source rows safely"
            )
        indices.append(int(candidates[occurrence]))
        used[float(temperature)] += 1
    return np.asarray(indices, dtype=int)


def _phases_from_columns(*tables: pd.DataFrame) -> list[str]:
    """Return every phase identity represented in TC thermodynamic columns."""
    phases = {
        match.group(1).upper()
        for table in tables
        for column in table.columns
        if (match := _RE_COL_HAS_PHASE.search(str(column)))
    }
    return sorted(phases)


def _extract_composition_from_x(
    df_x: pd.DataFrame, phase: str
) -> dict[str, float]:
    """Extract nominal composition from X(PHASE,EL) columns."""
    comp: dict[str, float] = {}
    pattern = re.compile(rf"X\({phase},\s*(\w+)\)", re.IGNORECASE)
    for col in df_x.columns:
        m = pattern.match(str(col))
        if m:
            elem = m.group(1).upper()
            val = float(df_x[col].iloc[0])
            if val > 1e-12:
                comp[elem] = val
    if not comp:
        raise ValueError(f"No X({phase},ELEM) columns found in TC data")
    return comp


def _derive_composition_from_y(
    df_y: pd.DataFrame, phase: str, site_ratios: list[float]
) -> dict[str, float]:
    """Derive nominal composition from Y site fractions when X sheet is absent.

    x_j = Σ_k (ratio_k * y_j^(k))  — weighted average across sublattices.
    Composition is T-independent; uses mean Y across all rows for noise reduction.
    """
    n_subl = len(site_ratios)
    # Collect mean Y values per (subl, element) across all T
    subl_means: list[dict[str, float]] = [{} for _ in range(n_subl)]
    for col in df_y.columns:
        m = re.match(
            rf"Y\({phase},\s*(\w+)(?:#(\d+))?\)", str(col), re.IGNORECASE
        )
        if not m:
            continue
        elem = m.group(1).upper()
        subl = int(m.group(2)) - 1 if m.group(2) else 0
        if subl < n_subl:
            subl_means[subl][elem] = float(df_y[col].mean())

    comp: dict[str, float] = {}
    for k, ratio in enumerate(site_ratios):
        for elem, y_mean in subl_means[k].items():
            comp[elem] = comp.get(elem, 0.0) + ratio * y_mean

    # Drop near-zero elements
    return {e: v for e, v in comp.items() if v > 1e-12}


def _extract_Y_columns(
    df_y: pd.DataFrame,
    phase: str,
    elements: list[str],
    T: np.ndarray,
) -> list[dict[str, np.ndarray]]:
    """Extract Y site fractions from Y(PHASE,EL#N) columns."""
    idx_y = _T_indices(df_y, T)
    subl_cols: dict[int, dict[str, str]] = {}

    for col in df_y.columns:
        m = re.match(
            rf"Y\({phase},\s*(\w+)(?:#(\d+))?\)", str(col), re.IGNORECASE
        )
        if not m:
            continue
        elem = m.group(1).upper()
        if elem not in elements:
            continue
        if m.group(2):
            subl_idx = int(m.group(2)) - 1
        else:
            subl_idx = 0
        subl_cols.setdefault(subl_idx, {})[elem] = col

    n_subl = max(subl_cols.keys()) + 1 if subl_cols else 0
    result: list[dict[str, np.ndarray]] = []
    for i in range(n_subl):
        d: dict[str, np.ndarray] = {}
        for elem in elements:
            if i in subl_cols and elem in subl_cols[i]:
                d[elem] = df_y[subl_cols[i][elem]].values[idx_y]
        result.append(d)

    return result


def _extract_G_real(
    df_g: pd.DataFrame, phase: str, T: np.ndarray
) -> np.ndarray | None:
    """Extract Gibbs energy from G(PHASE) column, aligned to T."""
    col_name = f"G({phase})"
    target_col = None
    if col_name in df_g.columns:
        target_col = col_name
    else:
        for col in df_g.columns:
            if re.match(rf"G\({phase}\)", str(col), re.IGNORECASE):
                target_col = col
                break
    if target_col is None:
        return None
    idx_g = _T_indices(df_g, T)
    return df_g[target_col].values[idx_g]


def _extract_H_real(
    df_h: pd.DataFrame, phase: str, T: np.ndarray
) -> np.ndarray | None:
    """Extract enthalpy from H(PHASE) column, aligned to T."""
    col_name = f"H({phase})"
    target_col = None
    if col_name in df_h.columns:
        target_col = col_name
    else:
        for col in df_h.columns:
            if re.match(rf"H\({phase}\)", str(col), re.IGNORECASE):
                target_col = col
                break
    if target_col is None:
        return None
    idx_h = _T_indices(df_h, T)
    return df_h[target_col].values[idx_h]


def _extract_S_real(
    df_s: pd.DataFrame, phase: str, T: np.ndarray
) -> np.ndarray | None:
    """Extract entropy from S(PHASE) column, aligned to T."""
    col_name = f"S({phase})"
    target_col = None
    if col_name in df_s.columns:
        target_col = col_name
    else:
        for col in df_s.columns:
            if re.match(rf"S\({phase}\)", str(col), re.IGNORECASE):
                target_col = col
                break
    if target_col is None:
        return None
    idx_s = _T_indices(df_s, T)
    return df_s[target_col].values[idx_s]
