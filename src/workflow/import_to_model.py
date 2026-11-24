"""Import SOF data from CSV/XLSX and run modeling — shared by CLI, interactive, GUI."""

import logging
import tomllib
import json
from pathlib import Path

from src.io.readers import detect_format, read as read_sof_data
from src.io.ir import get_sofs_at, build_structure_info, parse_sublattice_map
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
        sofs_by_site = get_sofs_at(ir, T, smap)
        logging.info(f"T={T} K: {sofs_by_site}")

        structure_info = build_structure_info(phase_cfg, sofs_by_site)

        if output_mode == "print":
            print_payload.append({"T": T, "sofs": sofs_by_site})
            continue

        if output_mode == "save-config":
            out_config = outdir_p / f"config_{int(T)}K.toml"
            write_sofs(Path(config_path), out_config, phase, sofs_by_site)
            logging.info(f"Config saved to {out_config}")
            results.append(out_config)
            continue

        # output_mode == "run"
        name_t = f"{name}_{int(T)}K"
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

    if output_mode == "print":
        payload = print_payload[0] if len(print_payload) == 1 else print_payload
        print(json.dumps(payload, indent=2))

    return results
