"""Intermediate Representation — unified data model for imported SOF data."""

import logging
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from src.utils.elements import canonicalize_element

# Fallback phase name → sublattice site ratios (must sum to 1.0).
# When a TDB is provided, ratios are extracted from the TDB's PHASE records
# and take precedence over this map via get_site_ratios().
PHASE_SITE_RATIOS: dict[str, list[float]] = {
    "FCC": [0.25, 0.75],
    "BCC": [0.5, 0.5],
    "HCP": [0.25, 0.75],
}

PHASE_SUBLATTICE_MAP: dict[str, dict[int, str]] = {
    "FCC": {1: "1a", 2: "3c"},
    "BCC": {1: "1a", 2: "1b"},
    "HCP": {1: "2a", 2: "6c"},
}

_RE_MAP_SPEC = re.compile(r"(\d+):(\w+)")


def parse_sublattice_map(spec: str) -> dict[int, str]:
    """Parse a sublattice-map string like '1:1a,2:3c' into {1: '1a', 2: '3c'}.

    Tolerates common input variations:
    Chinese punctuation (：，) to ASCII (: ,), extra whitespace.
    """
    spec = spec.replace("：", ":").replace("，", ",")
    spec = spec.replace("．", ".").replace("、", ",")
    spec = re.sub(r"\s+", "", spec)

    result: dict[int, str] = {}
    for part in spec.split(","):
        if not part:
            continue
        m = _RE_MAP_SPEC.search(part)
        if not m:
            raise ValueError(f"Invalid sublattice mapping '{part}'. Expected 'N:name'")
        result[int(m.group(1))] = m.group(2)
    return result


def get_site_ratios(
    phase: str,
    tdb_phase_ratios: dict[str, list[float]] | None = None,
) -> list[float]:
    """Resolve site ratios for a phase, preferring TDB data over fallback map."""
    phase_up = phase.upper()
    if tdb_phase_ratios and phase_up in tdb_phase_ratios:
        return tdb_phase_ratios[phase_up]
    if phase_up in PHASE_SITE_RATIOS:
        return PHASE_SITE_RATIOS[phase_up]
    raise KeyError(
        f"Unknown phase '{phase}'. Add it to PHASE_SITE_RATIOS "
        f"or ensure the TDB file contains a PHASE definition for it."
    )


@dataclass
class SOFData:
    """Unified intermediate representation emitted by all format readers."""

    source_path: str
    phase: str
    site_ratios: list[float]
    T: np.ndarray
    Y_subl: list[dict[str, np.ndarray]]
    composition: dict[str, float]
    elements: list[str]
    G_real: np.ndarray | None = None
    H_real: np.ndarray | None = None
    S_real: np.ndarray | None = None
    source_rows: list[int] | None = None
    source_sheets: list[str | None] | None = None
    source_sheet_names: dict[str, str] | None = None
    source_columns: dict[str, list[str]] | None = None
    source_phases: list[str] | None = None
    phase_selection: str | None = None

    def __post_init__(self):
        if not len(self.T) or not np.isfinite(self.T).all():
            raise ValueError("Missing or non-finite source temperature")
        for fractions in self.Y_subl:
            if not fractions or any(len(values) != len(self.T) or not np.isfinite(values).all()
                                    or np.any(values < 0) for values in fractions.values()):
                raise ValueError("Missing, negative or non-finite source site fractions")
            if np.any(np.sum(list(fractions.values()), axis=0) <= 0):
                raise ValueError("Source site fractions have zero total")
        # Export files (Thermo-Calc/Pandat/teacher) use all-caps element
        # symbols like 'CO', 'CU', 'NI'.  Canonicalize them to 'Co', 'Cu',
        # 'Ni' so downstream POSCAR generation and ASE backends see valid
        # chemical symbols.
        self.elements = sorted(
            {canonicalize_element(e) for e in self.elements}
        )
        self.composition = {
            canonicalize_element(e): v for e, v in self.composition.items()
        }
        self.Y_subl = [
            {canonicalize_element(e): v for e, v in y.items()} for y in self.Y_subl
        ]
        if not self.site_ratios:
            raise ValueError("site_ratios must not be empty")
        if abs(sum(self.site_ratios) - 1.0) > 1e-6:
            raise ValueError(f"site_ratios must sum to 1.0, got {self.site_ratios}")
        if len(self.Y_subl) != len(self.site_ratios):
            raise ValueError(
                f"Y_subl has {len(self.Y_subl)} sublattices but "
                f"site_ratios has {len(self.site_ratios)}"
            )

    @property
    def n_subl(self) -> int:
        return len(self.site_ratios)

    @property
    def n_points(self) -> int:
        return len(self.T)

    def dump_csv(self, path: str | Path) -> Path:
        """Export SOFData as a flat CSV for inspection or downstream use."""
        path = Path(path)
        rows = []
        for i in range(self.n_points):
            row = {"T": self.T[i]}
            for k, y_dict in enumerate(self.Y_subl):
                for elem in self.elements:
                    row[f"Y_subl{k+1}_{elem}"] = y_dict[elem][i] if elem in y_dict else 0.0
            if self.G_real is not None:
                row["G_real"] = self.G_real[i]
            rows.append(row)

        df = pd.DataFrame(rows)
        df.to_csv(path, index=False)
        return path


def get_sofs_at(
    ir: SOFData,
    T: float,
    sublattice_map: dict[int, str] | None = None,
    temperature_policy: str = "exact",
    source_row_index: int | None = None,
) -> dict[str, dict[str, float]]:
    """Extract SOFs at a single temperature, mapped to Wyckoff site names.

    Args:
        ir: SOFData from a reader.
        T: Target temperature.
        sublattice_map: CALPHAD sub-lattice # to Wyckoff name. Defaults to
            PHASE_SUBLATTICE_MAP[phase].

    Returns:
        {wyckoff_site: {element: fraction, ...}, ...}
    """
    if sublattice_map is None:
        sublattice_map = PHASE_SUBLATTICE_MAP.get(ir.phase.upper(), {})

    idx, _ = select_temperature_row(
        ir, T, temperature_policy, source_row_index
    )

    result: dict[str, dict[str, float]] = {}
    for calphad_idx, y_dict in enumerate(ir.Y_subl, start=1):
        site_name = sublattice_map.get(calphad_idx, f"subl{calphad_idx}")
        if site_name in result:
            raise ValueError(f"Multiple source sublattices map to {site_name!r}")
        sofs: dict[str, float] = {}
        for elem in ir.elements:
            if elem in y_dict:
                val = float(y_dict[elem][idx])
                if val > 0:
                    sofs[elem] = val
        total = sum(sofs.values())
        if total > 0 and abs(total - 1.0) > 1e-6:
            logging.warning(
                f"SOFs for site {site_name} sum to {total:.6f}, normalizing."
            )
            sofs = {e: f / total for e, f in sofs.items()}
        elif total == 0:
            raise ValueError(f"No SOFs found for site {site_name} at T={T}")
        result[site_name] = sofs

    return result


def select_temperature_row(
    ir: SOFData,
    T: float,
    temperature_policy: str = "exact",
    source_row_index: int | None = None,
) -> tuple[int, float]:
    """Select one source row without silently changing temperature identity."""
    if temperature_policy not in {"exact", "nearest"}:
        raise ValueError("temperature_policy must be 'exact' or 'nearest'")
    temperatures = np.asarray(ir.T, dtype=float)
    if not np.isfinite(temperatures).all() or not np.isfinite(T):
        raise ValueError("Requested and source temperatures must be finite")
    if source_row_index is not None:
        source_rows = ir.source_rows or list(range(len(temperatures)))
        matching_rows = [
            index for index, row in enumerate(source_rows) if row == source_row_index
        ]
        if len(matching_rows) != 1:
            raise ValueError(
                f"Source data row {source_row_index + 1} maps to {len(matching_rows)} "
                "records in the parsed table; selection is ambiguous or absent"
            )
        idx = matching_rows[0]
        if temperatures[idx] != float(T):
            raise ValueError(
                f"Source row {source_row_index + 1} has temperature "
                f"{temperatures[idx]} K, not requested {T} K"
            )
        return idx, float(temperatures[idx])
    matches = np.flatnonzero(temperatures == float(T))
    if len(matches) == 1:
        idx = int(matches[0])
    elif len(matches) > 1:
        raise ValueError(
            f"Temperature {T} K has {len(matches)} source rows; selection is ambiguous. "
            "Select an instance with --source-row (1-based data row)."
        )
    elif temperature_policy == "nearest":
        distance = np.abs(temperatures - float(T))
        nearest = np.flatnonzero(distance == distance.min())
        if len(nearest) != 1:
            raise ValueError(f"Nearest source temperature to {T} K is ambiguous")
        idx = int(nearest[0])
        logging.warning(
            "Requested temperature %s K is absent; explicitly selected nearest source "
            "temperature %s K (policy=nearest)", T, temperatures[idx]
        )
    else:
        raise ValueError(
            f"Temperature {T} K is absent from {ir.source_path}; "
            f"available temperatures: {temperatures.tolist()}. "
            "Use --temperature-policy nearest only if this fallback is intended."
        )
    return idx, float(temperatures[idx])


def build_structure_info(
    config_cfg: dict, sofs_by_site: dict[str, dict[str, float]]
) -> dict:
    """Merge config geometry with SOF data into structure_info dict.

    Args:
        config_cfg: Full config dict (from config.toml).
        sofs_by_site: {wyckoff_site: {element: fraction, ...}} from get_sofs_at.

    Returns:
        structure_info dict ready for run_modeling().
    """
    result = {"cell": config_cfg.get("cell", [])}
    for site_name, sofs in sofs_by_site.items():
        site_data = config_cfg.get(site_name, {})
        result[site_name] = {
            "atoms": site_data.get("atoms", []),
            "sofs": sofs,
        }
    return result
