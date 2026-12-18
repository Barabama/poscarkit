# src/cli/poscarkit.py

import sys
import argparse
import logging
import tomllib
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any

from src.modeling.base import SimplePoscar
from src.modeling.countcn import CNCounter
from src.modeling.layers import DEFAULT_LAYER_GAP
from src.modeling.slice import Slicer
from src.workflow.modeling import DEFAULT_SQS_ENGINE, run_modeling
from src.modeling.supercell import unitcell2file, supercell2file
from src.workflow.slice_to_countcn import slice2files_with_countcn
from src.workflow.thermo import run_thermo
from src.config import VERSION, CONTACT, DEVELOPER, normalize_config_keys


WORKDIR = Path.cwd()


def _print_safe(text: str) -> None:
    """Print text without failing on legacy consoles (e.g. Windows GBK).

    Chinese/Windows terminals often cannot encode characters such as the
    copyright sign.  Unencodable characters are replaced instead of raising
    ``UnicodeEncodeError`` and aborting the command with a traceback.
    """
    stream = sys.stdout
    try:
        text.encode(stream.encoding or "utf-8")
    except (LookupError, UnicodeEncodeError):
        try:
            stream.flush()
            stream.buffer.write(text.encode(stream.encoding or "utf-8", "replace"))
            stream.flush()
            return
        except (AttributeError, OSError):
            text = text.encode("ascii", "replace").decode("ascii")
    print(text)


def _tolerate_unencodable_output() -> None:
    """Never let console encoding abort a command with a traceback."""
    for stream in (sys.stdout, sys.stderr):
        reconfigure = getattr(stream, "reconfigure", None)
        if reconfigure is None:
            continue
        try:
            reconfigure(errors="replace")
        except (OSError, ValueError):
            pass


def cmd_help(args: argparse.Namespace) -> int:
    _print_safe(
        f"""
================================== POSCARKIT ==================================
{DEVELOPER}
{VERSION}
{CONTACT}

A tool for modeling structure POSCAR files, based on Sublattice Occupying 
Fractions (SOFs).

COMMANDS:
  help          Show this help message
  modeling      Run modeling workflow (make supercell and allocate atoms)
  countcn       Calculate coordination numbers and save to files
  slice         Slice a structure by Miller index
  slice-to-countcn Slice a structure and count CNs in each layer
  supercell     Generate supercell from POSCAR file or structure info
  compare       Compare two POSCAR files
  merge         Merge two POSCAR files
  separate      Separate a POSCAR file by groups
  import-to-model  Import SOFs from CSV/XLSX and run modeling
  sof-infer     Infer sublattice occupancies from POSCAR/CONTCAR and a site template
  sro           Calculate Warren-Cowley short-range order from periodic structures
  surface       Generate surface slabs from bulk POSCAR
  thermo        Calculate Sconf and DeltaG from SOF data + TDB

EXAMPLES:
  poscarkit help
  poscarkit modeling --poscar POSCAR.vasp --factors 3 3 3 --name my_model
  poscarkit countcn --poscar POSCAR.vasp --name my_cn --outdir output/
  poscarkit slice --poscar POSCAR.vasp --miller-index 1 1 1 --outdir output/
  poscarkit slice-to-countcn --poscar POSCAR.vasp --miller-index 1 1 1 --outdir output/
  poscarkit supercell --poscar POSCAR.vasp --factors 2 2 2 --outdir output/
  poscarkit compare --poscar1 POSCAR1.vasp --poscar2 POSCAR2.vasp
  poscarkit merge --poscars POSCAR1.vasp POSCAR2.vasp POSCAR3.vasp --outdir output/
  poscarkit separate --poscar POSCAR.vasp --key note --outdir output/
  poscarkit surface POSCAR.vasp --miller 1 1 1 --layers 3 --name my_slab
  poscarkit import-to-model --csv tc_exps.csv --phase fcc -t 473 873 1273
  poscarkit import-to-model --csv pandat-data.csv --phase fcc -t 873 -o print
  poscarkit sof-infer --input CONTCAR --template site-template.json --target target-sof.json
  poscarkit sro --input POSCAR CONTCAR --outdir sro-results --nneigh 0 8 14
  poscarkit thermo --data sof_data.xlsx --tdb database.TDB --outdir output/

SRO uses alpha_ij = 1 - P(j|i)/c_j (dimensionless): alpha < 0 means enrichment,
alpha > 0 means depletion relative to whole-cell concentration. --nneigh gives
cumulative directed periodic-image neighbors per center, not a distance cutoff.
SRO writes one JSON and CSV per input under --outdir; invalid shells, self images,
or failed template mapping are recorded as diagnostics and exit with status 2.
"""
    )
    return 0


def cmd_modeling(args: argparse.Namespace) -> int:
    name = args.name or "modeling"
    poscar = Path(args.poscar) if args.poscar else None
    outdir = Path(args.outdir) if args.outdir else Path("output")
    factors = tuple(args.factors)
    phase = args.phase.upper() if args.phase else args.phase
    config = args.config
    seeds = args.seeds if args.seeds else [None]
    batch_size = args.batch_size
    enable_sqs = args.enable_sqs
    iterations = getattr(args, "iterations", None)
    sqs_engine = getattr(args, "sqs_engine", None)
    template = Path(args.template) if getattr(args, "template", None) else None
    nneigh = getattr(args, "nneigh", None)
    strict_total_counts = _parse_element_counts(getattr(args, "strict_total_counts", None))
    compare_methods = getattr(args, "compare_methods", False)

    structure_info: dict[str, Any] = {}

    if config:
        with open(config, "rb") as f:
            cfg = normalize_config_keys(tomllib.load(f))
    else:
        cfg = {}
    structure_info = cfg.get(phase.upper() if phase else "", {})

    outdir.mkdir(parents=True, exist_ok=True)

    if poscar and not poscar.is_file():
        logging.error(f"POSCAR file not found: {poscar}")
        return 1

    if not poscar and not structure_info:
        logging.error("Either --poscar or (--config and --phase) must be provided")
        return 1

    results = run_modeling(
        name=name,
        poscar=Path(poscar or ""),
        outdir=outdir,
        supercell_factors=factors,
        structure_info=structure_info,
        shuffle_seeds=seeds,
        batch_size=batch_size,
        enable_sqs=enable_sqs,
        iterations=iterations,
        sqs_engine=sqs_engine,
        template_path=template,
        nneigh=nneigh,
        strict_total_counts=strict_total_counts,
        compare_methods=compare_methods,
        phase_name=phase,
    )

    logging.info(f"Modeling completed. Generated {len(results)} structures:")
    for result in results:
        logging.info(f"  - {result}")
    return 0


def _parse_element_counts(values: list[str] | None) -> dict[str, int] | None:
    if not values:
        return None
    result: dict[str, int] = {}
    for value in values:
        if "=" not in value:
            raise ValueError(f"Invalid element count {value!r}; use ELEMENT=COUNT")
        element, raw_count = value.split("=", 1)
        element = element.strip()
        if not element or element in result:
            raise ValueError(f"Invalid or repeated element in strict total counts: {element!r}")
        try:
            count = int(raw_count)
        except ValueError as exc:
            raise ValueError(f"Element count must be an integer: {value!r}") from exc
        if count < 0:
            raise ValueError(f"Element count must be nonnegative: {value!r}")
        from src.utils.elements import canonicalize_element
        element = canonicalize_element(element)
        if element in result:
            raise ValueError(f"Repeated element after canonicalization in strict total counts: {element!r}")
        result[element] = count
    return result


def cmd_countcn(args: argparse.Namespace) -> int:
    name = args.name or "countcn"
    poscar = Path(args.poscar) if args.poscar else None
    outdir = Path(args.outdir) if args.outdir else Path("output")
    cutoff_mult = args.cutoff_mult
    parallel = args.parallel
    by_ase = args.by_ase
    pbc = getattr(args, "pbc", False)

    if not poscar or not poscar.is_file():
        logging.error(f"POSCAR file not found: {poscar}")
        return 1

    outdir.mkdir(parents=True, exist_ok=True)

    counter = CNCounter(name=name, poscar=poscar)
    result = counter.countCN2files(
        outdir=outdir,
        cutoff_mult=cutoff_mult,
        parallel=parallel,
        by_ase=by_ase,
        pbc=pbc,
    )

    logging.info(f"Coordination number analysis completed. Results saved to: {result}")
    return 0


def cmd_slice(args: argparse.Namespace) -> int:
    name = args.name or "slice"
    poscar = Path(args.poscar) if args.poscar else None
    outdir = Path(args.outdir) if args.outdir else Path("output")
    miller_index = tuple(args.miller_index)

    if not poscar or not poscar.is_file():
        logging.error(f"POSCAR file not found: {poscar}")
        return 1

    outdir.mkdir(parents=True, exist_ok=True)

    slicer = Slicer(name=name, poscar=poscar, miller_index=miller_index)
    results = slicer.slice2files(outdir=outdir, gap=getattr(args, "gap", DEFAULT_LAYER_GAP))

    logging.info(f"Slicing completed. Generated {len(results)} layers:")
    for result in results:
        logging.info(f"  - {result}")
    return 0


def cmd_slice_to_countcn(args: argparse.Namespace) -> int:
    name = args.name or "slice-to-countcn"
    poscar = Path(args.poscar) if args.poscar else None
    outdir = Path(args.outdir) if args.outdir else Path("output")
    miller_index = tuple(args.miller_index)
    pbc = getattr(args, "pbc", False)
    by_ase = getattr(args, "by_ase", False)

    if not poscar or not poscar.is_file():
        logging.error(f"POSCAR file not found: {poscar}")
        return 1

    outdir.mkdir(parents=True, exist_ok=True)

    results = slice2files_with_countcn(
        name=name, poscar=poscar, outdir=outdir, miller_index=miller_index,
        pbc=pbc, by_ase=by_ase, gap=getattr(args, "gap", DEFAULT_LAYER_GAP),
    )

    logging.info(f"Slice to CountCN completed. Results saved to:")
    for result in results:
        logging.info(f"  - {result}")
    return 0


def cmd_supercell(args: argparse.Namespace) -> int:
    poscar = Path(args.poscar) if args.poscar else None
    outdir = Path(args.outdir) if args.outdir else Path("output")
    factors = tuple(args.factors)
    by_ase = args.by_ase

    if not poscar or not poscar.is_file():
        logging.error(f"POSCAR file not found: {poscar}")
        return 1

    outdir.mkdir(parents=True, exist_ok=True)

    result = supercell2file(poscar=poscar, outdir=outdir, factors=factors, by_ase=by_ase)

    logging.info(f"Supercell generated: {result}")
    return 0


def cmd_compare(args: argparse.Namespace) -> int:
    poscar1 = Path(args.poscar1) if args.poscar1 else None
    poscar2 = Path(args.poscar2) if args.poscar2 else None

    if not poscar1 or not poscar1.is_file():
        logging.error(f"POSCAR file not found: {poscar1}")
        return 1

    if not poscar2 or not poscar2.is_file():
        logging.error(f"POSCAR file not found: {poscar2}")
        return 1

    SimplePoscar.compare_poscar(poscar1, poscar2)
    return 0


def cmd_merge(args: argparse.Namespace) -> int:
    poscars = [Path(p) for p in args.poscars] if args.poscars else []
    outdir = Path(args.outdir) if args.outdir else Path("output")

    if len(poscars) < 2:
        logging.error("At least 2 POSCAR files are required for merging")
        return 1

    for poscar in poscars:
        if not poscar.is_file():
            logging.error(f"POSCAR file not found: {poscar}")
            return 1

    outdir.mkdir(parents=True, exist_ok=True)

    merged_file = SimplePoscar.merge_poscar(poscars, outdir)
    logging.info(f"Merged POSCAR files saved to {merged_file}")
    return 0


def cmd_separate(args: argparse.Namespace) -> int:
    poscar = Path(args.poscar) if args.poscar else None
    outdir = Path(args.outdir) if args.outdir else Path("output")
    key = args.key if args.key else "note"

    if not poscar or not poscar.is_file():
        logging.error(f"POSCAR file not found: {poscar}")
        return 1

    outdir.mkdir(parents=True, exist_ok=True)

    separated_files = SimplePoscar.separate_poscar(poscar, outdir, key)
    logging.info(f"Separated POSCAR files saved to {outdir}")
    for file in separated_files:
        logging.info(f"- {file}")
    return 0


def cmd_thermo(args: argparse.Namespace) -> int:
    data_path = Path(args.data) if args.data else None
    tdb_path = Path(args.tdb) if args.tdb else None
    outdir = Path(args.outdir) if args.outdir else Path("output")
    name = args.name or "thermo"

    if not data_path or not data_path.is_file():
        logging.error(f"Data file not found: {data_path}")
        return 1
    if not tdb_path or not tdb_path.is_file():
        logging.error(f"TDB file not found: {tdb_path}")
        return 1

    outdir.mkdir(parents=True, exist_ok=True)

    csv_path, png_path = run_thermo(
        data_path=str(data_path),
        tdb_path=str(tdb_path),
        name=name,
        outdir=str(outdir),
        phase=getattr(args, "phase", None),
    )

    logging.info(f"Results saved: {csv_path}, {png_path}")
    return 0


def cmd_import_to_model(args: argparse.Namespace) -> int:
    csv_path = Path(args.csv)
    if not csv_path.is_file():
        logging.error(f"CSV/XLSX file not found: {csv_path}")
        return 1

    config_path = args.config or str(WORKDIR / "config.toml")
    if not Path(config_path).is_file():
        logging.error(f"Config file not found: {config_path}")
        return 1

    temperatures = args.temperatures or []
    if not temperatures:
        logging.error("No temperatures specified. Use --temperatures / -t")
        return 1

    from src.workflow.import_to_model import run_import_to_model

    results = run_import_to_model(
        csv_path=str(csv_path),
        config_path=config_path,
        phase=args.phase,
        temperatures=list(temperatures),
        sublattice_map=args.sublattice_map,
        outdir=args.outdir or str(WORKDIR / "output"),
        name=args.name or "modeling",
        factors=tuple(args.factors) if args.factors else (3, 3, 3),
        seeds=args.seeds,
        batch_size=args.batch_size or 1,
        enable_sqs=args.enable_sqs or False,
        iterations=getattr(args, "iterations", None),
        output_mode=args.output or "run",
        sqs_engine=getattr(args, "sqs_engine", None),
        nneigh=getattr(args, "nneigh", None),
        compare_methods=getattr(args, "compare_methods", False),
        temperature_policy=getattr(args, "temperature_policy", "exact"),
        source_row=getattr(args, "source_row", None),
    )
    logging.info(f"Import-to-model completed. Files: {len(results)}")
    return 0


def cmd_surface(args: argparse.Namespace) -> int:
    poscar = Path(args.poscar) if args.poscar else None
    outdir = Path(args.outdir) if args.outdir else Path("output")
    name = args.name or "surface"
    miller = tuple(args.miller)
    layers = args.layers
    vacuum = args.vacuum
    fix_layers = args.fix_layers
    fix_z_only = args.fix_z_only

    if not poscar or not poscar.is_file():
        logging.error(f"POSCAR file not found: {poscar}")
        return 1

    outdir.mkdir(parents=True, exist_ok=True)

    from src.modeling.surface import SurfaceBuilder

    builder = SurfaceBuilder(
        poscar=poscar,
        miller=miller,
        layers=layers,
        vacuum=vacuum,
        fix_layers=fix_layers,
        fix_z_only=fix_z_only,
        outdir=outdir,
        precision=getattr(args, "precision", 2),
        gap=getattr(args, "gap", DEFAULT_LAYER_GAP),
        name=name,
    )

    try:
        builder._transform_cell()
        builder._identify_layers()
        builder._find_gaps()
        results = builder.build_all(outdir)

        logging.info(f"Surface slab generation completed. Generated {len(results)} slabs:")
        for r in results:
            logging.info(f"  - {r}")
        return 0
    except ValueError as e:
        logging.error(str(e))
        return 1


def _append_input_diagnostics(report, diagnostics):
    for message in dict.fromkeys(diagnostics):
        print(f"Warning: {message}", file=sys.stderr)
        report["warnings"].append(message)


def cmd_sof_infer(args: argparse.Namespace) -> int:
    import json

    input_path = Path(args.input)
    method = args.method or ("template" if args.template else "basis")
    output_path = Path(args.out) if args.out else input_path.with_name(input_path.name + ".sof-inference.json")
    try:
        if method == "template" and not args.template:
            raise ValueError("--method template requires --template SITE_TEMPLATE.json")
        if method == "basis" and args.template:
            raise ValueError(
                "--template is only valid with --method template; the basis method "
                "accepts --origin, --basis-offset, or --reference-poscar"
            )
        if method == "basis" and args.target:
            raise ValueError("--target is only valid with --method template")
        if method == "template" and (args.origin or args.basis_offset or args.reference_poscar):
            raise ValueError(
                "--origin/--basis-offset/--reference-poscar are only valid with "
                "--method basis; the template carries its own explicit origin"
            )
        protected_inputs = [input_path]
        if args.template:
            protected_inputs.append(Path(args.template))
        if args.reference_poscar:
            protected_inputs.append(Path(args.reference_poscar))
        if args.target:
            protected_inputs.append(Path(args.target))
        if any(output_path.resolve() == path.resolve() for path in protected_inputs):
            raise ValueError("--out must not overwrite the structure, template, or target input file")
        diagnostics = []
        if method == "basis":
            from src.modeling.sof_basis import infer_basis_report, read_poscar, supercell_shape

            labels, lattice, _cartesian, fractional = read_poscar(input_path, diagnostics=diagnostics)
            shape = supercell_shape(len(labels), per_cell=4)
            report = infer_basis_report(
                labels,
                lattice,
                fractional,
                shape,
                origin=args.origin,
                basis_offset=args.basis_offset,
                reference_poscar=args.reference_poscar,
                origin_tolerance=args.origin_tolerance,
                reference_tolerance=args.reference_tolerance,
                distance_tolerance=args.distance_tolerance,
                ambiguity_tolerance=args.ambiguity_tolerance,
                require_origin=args.require_origin,
                input_path=input_path,
                diagnostics=diagnostics,
            )
        else:
            from src.modeling.site_geometry import SiteTemplate
            from src.modeling.sof_infer import infer_sof, read_poscar_struct

            template = SiteTemplate.read_json(args.template)
            target = None
            if args.target:
                with Path(args.target).open(encoding="utf-8") as stream:
                    target = json.load(stream)
                if not isinstance(target, dict):
                    raise ValueError("target JSON root must be an object keyed by group")
            struct = read_poscar_struct(input_path, diagnostics=diagnostics)
            report = infer_sof(
                struct,
                template,
                target=target,
                distance_tolerance=args.distance_tolerance,
                cell_tolerance=args.cell_tolerance,
                ambiguity_tolerance=args.ambiguity_tolerance,
            )
        _append_input_diagnostics(report, diagnostics)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
        print(f"SOF inference method: {method}")
        print(f"SOF inference status: {report['status']}")
        print(f"Report saved: {output_path}")
        if report["status"] == "ok":
            for group, values in report["groups"].items():
                print(f"{group}: {values['counts']}  fractions={values['fractions']}")
        for warning in report["warnings"]:
            if warning not in diagnostics:
                print(f"Diagnostic: {warning}")
        return 0 if report["status"] == "ok" else 2
    except (OSError, ValueError, RuntimeError, KeyError, TypeError) as exc:
        logging.error(str(exc))
        return 1


def cmd_sro(args: argparse.Namespace) -> int:
    import csv
    import json

    from src.cli.sro_output import check_sro_outputs, publish_sro_outputs
    from src.modeling.site_geometry import SiteTemplate
    from src.modeling.sof_infer import read_poscar_struct
    from src.modeling.sro import calculate_sro

    input_paths = [Path(path) for path in args.input]
    output_dir = Path(args.outdir)
    staging = None
    try:
        output_dir.mkdir(parents=True, exist_ok=True)
        template = SiteTemplate.read_json(args.template) if args.template else None
        if len({path.name for path in input_paths}) != len(input_paths):
            raise ValueError("Input files must have distinct base names when written to one output directory")
        expected = [
            output_dir / f"{path.name}.sro.{extension}"
            for path in input_paths for extension in ("json", "csv")
        ]
        check_sro_outputs(expected)
        staging = TemporaryDirectory(prefix=".sro-", dir=output_dir)
        staging_dir = Path(staging.name)
        exit_code = 0
        csv_fields = [
            "record_type", "shell", "cumulative_neighbor_start", "cumulative_neighbor_stop",
            "center_group", "center_element", "neighbor_group", "neighbor_element",
            "center_index", "neighbor_index", "center_atom_index", "neighbor_atom_index",
            "center_site_id", "center_site_translation", "neighbor_site_id", "neighbor_site_translation",
            "pair_count", "center_edges", "conditional_probability", "bulk_concentration",
            "alpha", "image_translation", "distance_angstrom", "directed", "status", "diagnostic",
        ]
        for input_path in input_paths:
            json_path = staging_dir / f"{input_path.name}.sro.json"
            csv_path = staging_dir / f"{input_path.name}.sro.csv"
            diagnostics = []
            try:
                struct = read_poscar_struct(input_path, diagnostics=diagnostics)
                report = calculate_sro(
                    struct,
                    args.nneigh,
                    template=template,
                    distance_tolerance=args.distance_tolerance,
                    cell_tolerance=args.cell_tolerance,
                    ambiguity_tolerance=args.ambiguity_tolerance,
                    distance_tie_tolerance=args.distance_tie_tolerance,
                )
                _append_input_diagnostics(report, diagnostics)
                json_path.write_text(
                    json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                    encoding="utf-8",
                )
                with csv_path.open("w", newline="", encoding="utf-8") as stream:
                    writer = csv.DictWriter(stream, fieldnames=csv_fields)
                    writer.writeheader()
                    if report["status"] != "ok":
                        writer.writerow({
                            "record_type": "diagnostic", "status": report["status"],
                            "diagnostic": " | ".join(report.get("warnings", [])),
                        })
                    for record in report.get("pair_counts", []):
                        start, stop = record["cumulative_neighbor_range"]
                        writer.writerow({
                            "record_type": "element_pair", "shell": record["shell"],
                            "cumulative_neighbor_start": start, "cumulative_neighbor_stop": stop,
                            "center_element": record["center_element"], "neighbor_element": record["neighbor_element"],
                            "pair_count": record["pair_count"], "center_edges": record["center_edges"],
                            "conditional_probability": record["conditional_probability"] if record["conditional_probability"] is not None else "null",
                            "bulk_concentration": record["bulk_concentration"] if record["bulk_concentration"] is not None else "null",
                            "alpha": record["alpha"] if record["alpha"] is not None else "null",
                            "directed": True,
                        })
                    for record in report.get("group_pair_counts") or []:
                        writer.writerow({
                            "record_type": "group_pair", "shell": record["shell"],
                            "center_group": record["center_group"], "center_element": record["center_element"],
                            "neighbor_group": record["neighbor_group"], "neighbor_element": record["neighbor_element"],
                            "pair_count": record["pair_count"], "directed": True,
                        })
                    for record in report.get("directed_edges", []):
                        start, stop = record["cumulative_neighbor_range"]
                        writer.writerow({
                            "record_type": "directed_edge", "shell": record["shell"],
                            "cumulative_neighbor_start": start, "cumulative_neighbor_stop": stop,
                            "center_index": record["center_index"], "neighbor_index": record["neighbor_index"],
                            "center_atom_index": record["center_atom_index"],
                            "neighbor_atom_index": record["neighbor_atom_index"],
                            "center_site_id": record["center_site_id"],
                            "center_site_translation": json.dumps(record["center_site_translation"]),
                            "center_group": record["center_group"], "center_element": record["center_element"],
                            "neighbor_site_id": record["neighbor_site_id"],
                            "neighbor_site_translation": json.dumps(record["neighbor_site_translation"]),
                            "neighbor_group": record["neighbor_group"], "neighbor_element": record["neighbor_element"],
                            "image_translation": json.dumps(record["image_translation"]),
                            "distance_angstrom": record["distance_angstrom"], "directed": True,
                        })
                    for record in report.get("periodic_translation_pair_counts", []):
                        writer.writerow({
                            "record_type": "periodic_image_pair", "shell": record["shell"],
                            "center_element": record["center_element"], "neighbor_element": record["neighbor_element"],
                            "pair_count": record["pair_count"],
                            "image_translation": json.dumps(record["image_translation"]), "directed": True,
                        })
                print(
                    f"{input_path}: {report['status']} -> "
                    f"{output_dir / json_path.name}, {output_dir / csv_path.name}"
                )
                if report["status"] != "ok":
                    for warning in report.get("warnings", []):
                        if warning not in diagnostics:
                            print(f"Diagnostic: {warning}")
                    exit_code = 2
            except (OSError, ValueError, RuntimeError, KeyError, TypeError) as exc:
                diagnostic = {
                    "schema": "poscarkit.sro/v1", "status": "input_error",
                    "shell_geometry_source": (
                        "template_ideal_expanded_lattice_and_sites" if template is not None
                        else "input_structure_actual_geometry"
                    ),
                    "cumulative_neighbor_boundaries": list(args.nneigh),
                    "warnings": [str(exc), *diagnostics],
                }
                json_path.write_text(
                    json.dumps(diagnostic, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                    encoding="utf-8",
                )
                with csv_path.open("w", newline="", encoding="utf-8") as stream:
                    writer = csv.DictWriter(stream, fieldnames=csv_fields)
                    writer.writeheader()
                    writer.writerow({
                        "record_type": "diagnostic", "status": diagnostic["status"],
                        "diagnostic": " | ".join(diagnostic["warnings"]),
                    })
                logging.error(f"{input_path}: {exc}")
                exit_code = 1
        publish_sro_outputs(list(staging_dir.iterdir()), output_dir)
        return exit_code
    except (OSError, ValueError, RuntimeError, KeyError, TypeError) as exc:
        logging.error(str(exc))
        return 1
    finally:
        if staging is not None:
            staging.cleanup()


def main() -> int:
    _tolerate_unencodable_output()
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s[%(levelname)s]%(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )

    parser = argparse.ArgumentParser(
        prog="poscarkit",
        description="A tool for modeling structure POSCAR files based on SOFs",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    parser.add_argument(
        "--version", action="store_true", help="Show version and exit"
    )
    parser.add_argument(
        "--check-update", action="store_true", help="Check for updates on GitHub"
    )

    subparsers = parser.add_subparsers(dest="command", help="Available commands")

    # Help command
    parser_help = subparsers.add_parser("help", help="Show help message")
    parser_help.set_defaults(func=cmd_help)

    # Modeling command
    parser_modeling = subparsers.add_parser("modeling", help="Run modeling workflow")
    parser_modeling.add_argument(
        "--name",
        "-n",
        type=str,
        default="modeling",
        help="Name of the modeling task (default: modeling)",
    )
    parser_modeling.add_argument(
        "--poscar",
        "-p",
        type=str,
        help="Path to POSCAR file",
    )
    parser_modeling.add_argument(
        "--factors",
        "-f",
        type=int,
        nargs=3,
        default=(3, 3, 3),
        metavar=("X", "Y", "Z"),
        help="Supercell factors (e.g., 3 3 3)",
    )
    parser_modeling.add_argument(
        "--outdir",
        "-o",
        type=str,
        default="output",
        help="Output directory (default: output)",
    )
    parser_modeling.add_argument(
        "--config",
        "-c",
        type=str,
        help="Path to config.toml file",
    )
    parser_modeling.add_argument(
        "--phase",
        type=str,
        help="Phase name from config file",
    )
    parser_modeling.add_argument(
        "--seeds",
        "-s",
        type=int,
        nargs="+",
        help="Seeds for shuffle or SOF-SQS-v2; unsupported by legacy v1 (e.g., 1 2 3)",
    )
    parser_modeling.add_argument(
        "--batch-size",
        "-b",
        type=int,
        default=1,
        help="Batch size for modeling (default: 1)",
    )
    parser_modeling.add_argument(
        "--enable-sqs",
        "-q",
        action="store_true",
        help="Enable SQS generation (default: False)",
    )
    parser_modeling.add_argument(
        "--sqs-engine",
        choices=("v1", "v2"),
        help=f"SQS engine (default: {DEFAULT_SQS_ENGINE}). Use v1 for legacy split outputs",
    )
    parser_modeling.add_argument(
        "--iterations",
        "-i",
        type=int,
        default=None,
        help="Search budget; defaults to 1e7 for v1 and 20000 for v2",
    )
    parser_modeling.add_argument(
        "--template",
        type=str,
        help="Optional SiteTemplate JSON for stable site mapping; otherwise derive geometry from the phase config",
    )
    parser_modeling.add_argument(
        "--nneigh",
        type=int,
        nargs="+",
        help="Cumulative directed-neighbor boundaries, e.g. 0 8 14; defaults are available for FCC/L12 and BCC/B2",
    )
    parser_modeling.add_argument(
        "--strict-total-counts",
        nargs="+",
        metavar="ELEMENT=COUNT",
        help="Require exact whole-cell counts during joint SOF integerization",
    )
    parser_modeling.add_argument(
        "--compare-methods",
        action="store_true",
        help="Also generate ordinary SQS and SOF-shuffle controls with the same fixed S/R scoring references",
    )
    parser_modeling.set_defaults(func=cmd_modeling)

    # CountCN command
    parser_countcn = subparsers.add_parser("countcn", help="Calculate coordination numbers")
    parser_countcn.add_argument(
        "--name",
        "-n",
        type=str,
        default="countcn",
        help="Name for the coordination number analysis (default: countcn)",
    )
    parser_countcn.add_argument(
        "--poscar",
        "-p",
        type=str,
        required=True,
        help="Path to POSCAR file",
    )
    parser_countcn.add_argument(
        "--outdir",
        "-o",
        type=str,
        default="output",
        help="Output directory (default: output)",
    )
    parser_countcn.add_argument(
        "--cutoff-mult",
        "-m",
        type=float,
        default=1.1,
        help="Multiplier for cutoff radius (default: 1.1)",
    )
    parser_countcn.add_argument(
        "--parallel",
        "-j",
        type=int,
        default=2,
        help="Number of parallel processes (default: 2)",
    )
    parser_countcn.add_argument(
        "--by-ase",
        "-a",
        action="store_true",
        help="Whether to use ASE for CN calculation (default: False)",
    )
    parser_countcn.add_argument(
        "--pbc",
        action="store_true",
        help="Enable periodic boundary conditions for CN counting",
    )
    parser_countcn.set_defaults(func=cmd_countcn)

    # Slice command
    parser_slice = subparsers.add_parser("slice", help="Slice a structure by Miller index")
    parser_slice.add_argument(
        "--name",
        "-n",
        type=str,
        default="slice",
        help="Name for the slicing analysis (default: slice)",
    )
    parser_slice.add_argument(
        "--poscar",
        "-p",
        type=str,
        required=True,
        help="Path to POSCAR file",
    )
    parser_slice.add_argument(
        "--outdir",
        "-o",
        type=str,
        default="output",
        help="Output directory (default: output)",
    )
    parser_slice.add_argument(
        "--miller-index",
        "-i",
        type=int,
        nargs=3,
        required=True,
        metavar=("H", "K", "L"),
        help="Miller index of the slice (e.g., 1 1 1)",
    )
    parser_slice.add_argument(
        "--gap",
        type=float,
        default=DEFAULT_LAYER_GAP,
        help="Minimum inter-layer gap in Angstrom for layer detection (default: 0.3)",
    )
    parser_slice.set_defaults(func=cmd_slice)

    # Slice to CountCN command
    parser_slice_to_countcn = subparsers.add_parser(
        "slice-to-countcn", help="Slice a structure and count CNs in each layer"
    )
    parser_slice_to_countcn.add_argument(
        "--name",
        "-n",
        type=str,
        default="slice-to-countcn",
        help="Name for the slice to CountCN analysis (default: slice-to-countcn)",
    )
    parser_slice_to_countcn.add_argument(
        "--poscar",
        "-p",
        type=str,
        required=True,
        help="Path to POSCAR file",
    )
    parser_slice_to_countcn.add_argument(
        "--outdir",
        "-o",
        type=str,
        default="output",
        help="Output directory (default: output)",
    )
    parser_slice_to_countcn.add_argument(
        "--miller-index",
        "-i",
        type=int,
        nargs=3,
        required=True,
        metavar=("H", "K", "L"),
        help="Miller index of the slice (e.g., 1 1 1)",
    )
    parser_slice_to_countcn.add_argument(
        "--pbc",
        action="store_true",
        help="Enable periodic boundary conditions for CN counting in layers",
    )
    parser_slice_to_countcn.add_argument(
        "--by-ase",
        "-a",
        action="store_true",
        help="Use ASE backend for CN counting (default: False)",
    )
    parser_slice_to_countcn.add_argument(
        "--gap",
        type=float,
        default=DEFAULT_LAYER_GAP,
        help="Minimum inter-layer gap in Angstrom for layer detection (default: 0.3)",
    )
    parser_slice_to_countcn.set_defaults(func=cmd_slice_to_countcn)

    # Surface command
    parser_surface = subparsers.add_parser(
        "surface",
        help="Generate surface slabs from bulk POSCAR",
    )
    parser_surface.add_argument(
        "poscar",
        type=str,
        help="Path to bulk POSCAR file",
    )
    parser_surface.add_argument(
        "--miller",
        "-m",
        type=int,
        nargs=3,
        default=(0, 0, 1),
        metavar=("H", "K", "L"),
        help="Miller indices (default: 0 0 1)",
    )
    parser_surface.add_argument(
        "--layers",
        "-l",
        type=int,
        default=3,
        help="Number of slab layers, outputs N and N+1 (default: 3)",
    )
    parser_surface.add_argument(
        "--vacuum",
        "-v",
        type=float,
        default=15.0,
        help="Total vacuum thickness in Angstrom (default: 15.0)",
    )
    parser_surface.add_argument(
        "--fix-layers",
        type=int,
        default=None,
        help="Manual override for fixed bottom layers (default: auto)",
    )
    parser_surface.add_argument(
        "--fix-z-only",
        action="store_true",
        help="Fix only z-direction instead of all (default: FFF)",
    )
    parser_surface.add_argument(
        "--outdir",
        "-o",
        type=str,
        default="output",
        help="Output directory (default: output)",
    )
    parser_surface.add_argument(
        "--name",
        "-n",
        type=str,
        default="surface",
        help="Name for output directory and files (default: surface)",
    )
    parser_surface.add_argument(
        "--precision",
        type=int,
        default=2,
        help="Deprecated and ignored; layers are identified by --gap",
    )
    parser_surface.add_argument(
        "--gap",
        type=float,
        default=DEFAULT_LAYER_GAP,
        help="Minimum inter-layer gap in Angstrom for layer detection (default: 0.3)",
    )
    parser_surface.set_defaults(func=cmd_surface)

    # Supercell command
    parser_supercell = subparsers.add_parser("supercell", help="Generate supercell")
    parser_supercell.add_argument(
        "--poscar",
        "-p",
        type=str,
        required=True,
        help="Path to POSCAR file",
    )
    parser_supercell.add_argument(
        "--factors",
        "-f",
        type=int,
        nargs=3,
        default=(3, 3, 3),
        metavar=("X", "Y", "Z"),
        help="Supercell factors (e.g., 3 3 3)",
    )
    parser_supercell.add_argument(
        "--outdir",
        "-o",
        type=str,
        default="output",
        help="Output directory (default: output)",
    )
    parser_supercell.add_argument(
        "--by-ase",
        "-a",
        action="store_true",
        help="Use ASE to make supercell (default: False)",
    )
    parser_supercell.set_defaults(func=cmd_supercell)

    # Compare command
    parser_compare = subparsers.add_parser("compare", help="Compare two POSCAR files")
    parser_compare.add_argument(
        "--poscar1",
        "-p1",
        type=str,
        required=True,
        help="Path to first POSCAR file",
    )
    parser_compare.add_argument(
        "--poscar2",
        "-p2",
        type=str,
        required=True,
        help="Path to second POSCAR file",
    )
    parser_compare.set_defaults(func=cmd_compare)

    # Merge command
    parser_merge = subparsers.add_parser("merge", help="Merge multiple POSCAR files")
    parser_merge.add_argument(
        "--poscars",
        "-p",
        type=str,
        nargs="+",
        required=True,
        help="Paths to POSCAR files to merge (at least 2)",
    )
    parser_merge.add_argument(
        "--outdir",
        "-o",
        type=str,
        default="output",
        help="Output directory (default: output)",
    )
    parser_merge.set_defaults(func=cmd_merge)

    # Separate command
    parser_separate = subparsers.add_parser("separate", help="Separate a POSCAR file by groups")
    parser_separate.add_argument(
        "--poscar",
        "-p",
        type=str,
        required=True,
        help="Path to POSCAR file",
    )
    parser_separate.add_argument(
        "--key", "-k", type=str, default="note", help="Key to group atoms (default: note)"
    )
    parser_separate.add_argument(
        "--outdir",
        "-o",
        type=str,
        default="output",
        help="Output directory (default: output)",
    )
    parser_separate.set_defaults(func=cmd_separate)

    # Import SOFs command
    parser_import = subparsers.add_parser(
        "import-to-model",
        help="Import SOFs from ThermoCalc/Pandat CSV/XLSX files",
    )
    parser_import.add_argument(
        "--csv", "-c", type=str, required=True, help="Path to CSV or XLSX file"
    )
    parser_import.add_argument(
        "--config",
        type=str,
        help="Path to config.toml (default: ./config.toml)",
    )
    parser_import.add_argument(
        "--phase",
        "-p",
        type=str,
        required=True,
        help="Phase name (fcc, bcc, hcp)",
    )
    parser_import.add_argument(
        "--temperatures",
        "-t",
        type=float,
        nargs="+",
        help="Temperatures to import (space-separated, e.g. 473 873 1273)",
    )
    parser_import.add_argument(
        "--temperature-policy",
        choices=["exact", "nearest"],
        default="exact",
        help="Temperature row selection (default: exact; nearest is an explicit fallback)",
    )
    parser_import.add_argument(
        "--source-row",
        type=int,
        help="Select one 1-based data row when the requested temperature occurs more than once",
    )
    parser_import.add_argument(
        "--sublattice-map",
        type=str,
        help="Override CALPHAD to Wyckoff mapping (e.g. '1:1a,2:3c')",
    )
    parser_import.add_argument(
        "--output",
        "-o",
        type=str,
        choices=["run", "save-config", "print"],
        default="run",
        help="Output mode: run modeling, save config, or print to stdout (default: run)",
    )
    parser_import.add_argument(
        "--name",
        "-n",
        type=str,
        default="modeling",
        help="Work name prefix (default: modeling)",
    )
    parser_import.add_argument(
        "--factors",
        type=int,
        nargs=3,
        default=(3, 3, 3),
        metavar=("X", "Y", "Z"),
        help="Supercell factors (default: 3 3 3)",
    )
    parser_import.add_argument(
        "--outdir", type=str, default="output", help="Output directory"
    )
    parser_import.add_argument(
        "--seeds", type=int, nargs="+",
        help="Seeds for shuffle or SOF-SQS-v2; unsupported by legacy v1",
    )
    parser_import.add_argument(
        "--batch-size",
        "-b",
        type=int,
        default=1,
        help="Batch size for modeling (default: 1)",
    )
    parser_import.add_argument(
        "--enable-sqs",
        "-q",
        action="store_true",
        help="Enable SQS generation",
    )
    parser_import.add_argument(
        "--sqs-engine", choices=("v1", "v2"),
        help=f"SQS engine (default: {DEFAULT_SQS_ENGINE}). Use v1 for legacy split outputs",
    )
    parser_import.add_argument(
        "--iterations",
        "-i",
        type=int,
        help="Search budget (defaults to 20000 for v2 or 1e7 for v1)",
    )
    parser_import.add_argument(
        "--nneigh", type=int, nargs="+",
        help="Cumulative directed-neighbor boundaries for SOF-SQS-v2",
    )
    parser_import.add_argument(
        "--compare-methods", action="store_true",
        help="Also generate ordinary SQS and SOF-shuffle controls for each imported state",
    )
    parser_import.set_defaults(func=cmd_import_to_model)

    # Thermo command
    parser_thermo = subparsers.add_parser(
        "thermo", help="Calculate Sconf and DeltaG from SOF data + TDB"
    )
    parser_thermo.add_argument(
        "--data", "-d", type=str, required=True, help="Path to data file (xlsx/csv)"
    )
    parser_thermo.add_argument(
        "--tdb", "-t", type=str, required=True, help="Path to TDB thermodynamic database"
    )
    parser_thermo.add_argument(
        "--name",
        "-n",
        type=str,
        default="thermo",
        help="Work name for output subdirectory (default: thermo)",
    )
    parser_thermo.add_argument(
        "--outdir",
        "-o",
        type=str,
        default="output",
        help="Output directory (default: output)",
    )
    parser_thermo.add_argument(
        "--phase", type=str,
        help="Explicit phase selection when TC/Pandat input contains multiple phases",
    )
    parser_thermo.set_defaults(func=cmd_thermo)

    parser_infer = subparsers.add_parser(
        "sof-infer",
        help="Infer sublattice occupancies with the basis or template method",
        description=(
            "Infer per-sublattice site-occupancy fractions from a POSCAR/CONTCAR. "
            "--method basis (default) assigns atoms to FCC 1a/3c by nearest basis "
            "site and needs --origin, --basis-offset, or --reference-poscar for "
            "absolute labels. --method template maps atoms one-to-one to an "
            "explicit SiteTemplate JSON and is the only method for non-cubic cells."
        ),
        epilog=(
            "Methods do not fall back to each other. Relative basis clusters are "
            "reported (with a warning) when no origin source is supplied; "
            "--require-origin rejects that case."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser_infer.add_argument("--input", required=True, help="POSCAR or CONTCAR path")
    parser_infer.add_argument("--method", choices=("basis", "template"),
                              help="Assignment algorithm (default: template if --template is given, else basis)")
    parser_infer.add_argument("--template", help="Site template JSON (required for --method template)")
    parser_infer.add_argument("--target", help="Optional group-to-element SOF JSON (template method only)")
    parser_infer.add_argument("--out", help="Output report JSON (default: <input>.sof-inference.json)")
    origin_group = parser_infer.add_mutually_exclusive_group()
    origin_group.add_argument("--origin", nargs=3, type=float, metavar=("X", "Y", "Z"),
                              help="Basis method: observed 1a origin in folded unit-cell fractional coordinates")
    origin_group.add_argument("--basis-offset", nargs=3, type=float, metavar=("X", "Y", "Z"),
                              help="Basis method: alias for --origin")
    parser_infer.add_argument("--reference-poscar",
                              help="Basis method: canonical unshifted POSCAR with the same atom order")
    parser_infer.add_argument("--origin-tolerance", type=float, default=0.5,
                              help="Basis method: center-to-reference tolerance in angstrom (default: 0.5)")
    parser_infer.add_argument("--reference-tolerance", type=float, default=1.0,
                              help="Basis method: max/99th-percentile paired residual tolerance in angstrom (default: 1.0)")
    parser_infer.add_argument("--require-origin", action="store_true",
                              help="Basis method: reject inputs without --origin/--basis-offset/--reference-poscar")
    parser_infer.add_argument("--distance-tolerance", type=float, default=0.35,
                              help="Maximum atom-to-site distance in angstrom (default: 0.35)")
    parser_infer.add_argument("--cell-tolerance", type=float, default=0.05,
                              help="Template method: maximum lattice-vector difference in angstrom (default: 0.05)")
    parser_infer.add_argument("--ambiguity-tolerance", type=float, default=0.01,
                              help="Ambiguity gap in angstrom (basis: two nearest sites, template: alternate mapping)")
    parser_infer.set_defaults(func=cmd_sof_infer)

    parser_sro = subparsers.add_parser(
        "sro",
        help="Calculate Warren-Cowley short-range order",
        description=(
            "Calculate alpha_ij = 1 - P(j|i)/c_j for cumulative nearest-neighbor shells. "
            "Negative alpha means enrichment and positive alpha means depletion relative to whole-cell concentration."
        ),
        epilog=(
            "--nneigh values are cumulative directed periodic-image neighbor counts per center, beginning at 0; "
            "they are not distances. Distances and distance-tie tolerance are in angstrom. With --template, shells "
            "come from the ideal expanded template lattice and sites, while mapped input species are projected "
            "onto those sites. Outputs one JSON and CSV per input in --outdir. Invalid shell boundaries, self "
            "images, or failed template mappings are written as diagnostics and exit 2."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser_sro.add_argument("--input", nargs="+", required=True, help="One or more POSCAR/CONTCAR files")
    parser_sro.add_argument("--outdir", default="sro-results", help="Output directory (default: sro-results)")
    parser_sro.add_argument("--nneigh", nargs="+", type=int, required=True, metavar="N",
                            help="Cumulative neighbor boundaries per center, e.g. 0 8 14")
    parser_sro.add_argument("--template", help="Optional M1a SiteTemplate JSON for group/site pair counts")
    parser_sro.add_argument("--distance-tolerance", type=float, default=0.35,
                            help="Template map distance tolerance in angstrom (default: 0.35)")
    parser_sro.add_argument("--cell-tolerance", type=float, default=0.05,
                            help="Template map lattice-vector tolerance in angstrom (default: 0.05)")
    parser_sro.add_argument("--ambiguity-tolerance", type=float, default=0.01,
                            help="Allowed per-atom cost gap for alternate template mapping, in angstrom")
    parser_sro.add_argument("--distance-tie-tolerance", type=float, default=1e-5,
                            help="Distances within this angstrom gap cannot be split across shell boundaries")
    parser_sro.set_defaults(func=cmd_sro)

    from src.config import __version__ as version_str
    from src.config import GITHUB_REPO

    args = parser.parse_args()

    if args.version:
        print(f"poscarkit v{version_str}")
        return 0

    if args.check_update:
        from src.utils.network import get_latest_version

        print(f"Current: v{version_str}")
        result = get_latest_version(GITHUB_REPO)
        if result:
            print(f"Latest:  v{result['version']} ({result['published_at']})")
            print(f"URL:     {result['url']}")
        else:
            print("Failed to check for updates.")
        return 0

    if not args.command:
        parser.print_help()
        return 0

    try:
        exit_code = args.func(args)
        return exit_code
    except KeyboardInterrupt:
        logging.info("Interrupted by user")
        return 130
    except Exception as e:
        logging.error(f"Error: {e}")
        return 1


if __name__ == "__main__":
    sys.exit(main())
