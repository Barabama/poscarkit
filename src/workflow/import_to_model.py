"""Import SOF data from CSV/XLSX and run modeling — shared by CLI, interactive, GUI."""

import logging
import tomllib
import json
from pathlib import Path

from src.io.readers import detect_format, read as read_sof_data
from src.io.ir import (
    build_structure_info,
    get_sofs_at,
    parse_sublattice_map,
    select_temperature_row,
)
from src.workflow.modeling import run_modeling
from src.config import normalize_config_keys
from src.config.sof import write_sofs


def run_import_to_model(
    csv_path: str,
    config_path: str,
    phase: str,
    temperatures: list[float],
    sublattice_map: str | None = None,
    outdir: str = "output",
    name: str = "modeling",
    factors: tuple[int, int, int] = (3, 3, 3),
    seeds: list[int | None] | None = None,
    batch_size: int = 1,
    enable_sqs: bool = False,
    iterations: int | None = None,
    output_mode: str = "run",
    sqs_engine: str | None = None,
    nneigh: list[int] | None = None,
    compare_methods: bool = False,
    temperature_policy: str = "exact",
    source_row: int | None = None,
) -> list[Path]:
    """Read CSV/XLSX site-fraction data and run modeling for each temperature.

    Args:
        csv_path: Path to CSV or XLSX file.
        config_path: Path to config.toml (geometry source).
        phase: Phase name (FCC, BCC, HCP).
        temperatures: List of temperatures to process.
        sublattice_map: Optional CALPHAD to Wyckoff mapping override.
        outdir: Output root directory.
        name: Work name prefix.
        factors: Supercell factors.
        seeds: Shuffle seeds (None = no seed).
        batch_size: Modeling batch size.
        enable_sqs: Enable SQS generation.
        iterations: SQS search budget. None uses the selected engine's default.
        output_mode: "run" | "save-config" | "print".
        sqs_engine: Choose v2 (default) or archive v1 when SQS is enabled.
        nneigh: Optional cumulative neighbor shell boundaries for v2.
        compare_methods: Generate ordinary SQS and SOF-shuffle controls for v2.

    Returns:
        List of output paths (empty for print mode).
    """
    fmt = detect_format(csv_path)
    logging.info(f"Detected format: {fmt}")
    ir = read_sof_data(csv_path, phase_hint=phase)

    smap = parse_sublattice_map(sublattice_map) if sublattice_map else None

    with open(config_path, "rb") as f:
        cfg = normalize_config_keys(tomllib.load(f))
    phase_cfg = cfg.get(phase.upper(), {})

    results: list[Path] = []
    print_payload: list[dict] = []
    outdir_p = Path(outdir)
    outdir_p.mkdir(parents=True, exist_ok=True)

    for T in temperatures:
        if source_row is not None and (isinstance(source_row, bool) or source_row < 1):
            raise ValueError("source_row must be a positive 1-based data-row number")
        row_index, source_temperature = select_temperature_row(
            ir, T, temperature_policy,
            source_row_index=None if source_row is None else source_row - 1,
        )
        source_data_row = (ir.source_rows or list(range(ir.n_points)))[row_index] + 1
        sofs_by_site = get_sofs_at(ir, source_temperature, smap, source_row_index=source_data_row - 1)
        provenance = {
            "phase": ir.phase,
            "phase_selection": {
                "mode": ir.phase_selection or "explicit",
                "phase": ir.phase,
            },
            "source_phase": ir.source_phases[row_index] if ir.source_phases else ir.phase,
            "source_sublattices": {str(index): site for index, site in enumerate(sofs_by_site, 1)},
            "source_path": str(Path(csv_path).resolve()),
            "source_row": source_data_row,
            "source_row_index": source_data_row - 1,
            "source_data_row": source_data_row,
            "source_file_line": source_data_row + 1 if ir.source_sheet_names is None else None,
            "source_sheet": (ir.source_sheets or [None] * ir.n_points)[row_index],
            "source_sheet_names": ir.source_sheet_names,
            "source_columns": ir.source_columns,
            "requested_temperature_K": float(T),
            "source_temperature_K": source_temperature,
            "temperature_policy": temperature_policy,
        }
        logging.info("Temperature selection: %s", provenance)
        if provenance["source_phase"].upper() != ir.phase.upper():
            raise ValueError(f"Source row phase {provenance['source_phase']} does not match {ir.phase}")

        structure_info = build_structure_info(phase_cfg, sofs_by_site)

        if output_mode == "print":
            print_payload.append({"T": source_temperature, "sofs": sofs_by_site, "provenance": provenance})
            continue

        identity = f"{_temperature_filename(source_temperature)}K"
        if temperature_policy == "nearest":
            identity += f"_nearest_requested{_temperature_filename(T)}K"
        if source_row is not None:
            identity += f"_row{source_data_row}"
        if output_mode == "save-config":
            out_config = outdir_p / f"config_{identity}.toml"
            _ensure_output_available(out_config)
            _ensure_output_available(out_config.with_suffix(".provenance.json"))
            write_sofs(Path(config_path), out_config, phase, sofs_by_site)
            _write_provenance(out_config.with_suffix(".provenance.json"), provenance)
            logging.info(f"Config saved to {out_config}")
            results.append(out_config)
            continue

        # output_mode == "run"
        name_t = f"{name}_{identity}"
        output_dir = outdir_p / name_t
        _ensure_output_available(output_dir)
        run_results = run_modeling(
            name=name_t,
            poscar=Path(),
            outdir=outdir_p,
            supercell_factors=factors,
            structure_info=structure_info,
            shuffle_seeds=seeds or [None],
            batch_size=batch_size,
            enable_sqs=enable_sqs,
            iterations=iterations,
            sqs_engine=sqs_engine,
            nneigh=nneigh,
            compare_methods=compare_methods,
            phase_name=phase,
        )
        results.extend(run_results)
        _write_provenance(output_dir / f"{name_t}.provenance.json", provenance)

    if output_mode == "print":
        payload = print_payload[0] if len(print_payload) == 1 else print_payload
        print(json.dumps(payload, indent=2))

    return results


def _temperature_filename(value: float) -> str:
    """Use a stable, collision-resistant filename representation for a temperature."""
    text = format(float(value), ".17g")
    return text.replace("-", "m").replace(".", "p")


def _ensure_output_available(path: Path) -> None:
    if path.exists():
        raise FileExistsError(f"Refusing to overwrite existing import-to-model output: {path}")


def _write_provenance(path: Path, provenance: dict) -> None:
    with path.open("x", encoding="utf-8") as stream:
        json.dump(provenance, stream, indent=2)
        stream.write("\n")
