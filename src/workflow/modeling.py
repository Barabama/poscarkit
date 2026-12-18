# src/workflow/modeling.py

from dataclasses import replace
import hashlib
from importlib.metadata import PackageNotFoundError, version
import json
import logging
import re
from numbers import Integral
from pathlib import Path
from shutil import copyfileobj
from tempfile import TemporaryDirectory
import time
from typing import Any

import numpy as np

from src.modeling.base import SimplePoscar, Struct
from src.modeling.supercell import unitcell2file, supercell2file
from src.modeling.model import ModelStruct

DEFAULT_SQS_ENGINE = "v2"


def _publish_directory_exclusive(staging: Path, target: Path) -> None:
    published: list[Path] = []
    try:
        target.mkdir()
        for source in staging.iterdir():
            if not source.is_file():
                raise RuntimeError(f"Unexpected staged modeling output: {source}")
            destination = target / source.name
            with source.open("rb") as input_file, destination.open("xb") as output_file:
                published.append(destination)
                copyfileobj(input_file, output_file)
    except BaseException:
        for path in published:
            path.unlink(missing_ok=True)
        try:
            target.rmdir()
        except OSError:
            pass
        raise


def run_modeling(
    name: str,
    poscar: Path,
    outdir: Path,
    supercell_factors: tuple[int, int, int],
    structure_info: dict[str, Any] = {},
    shuffle_seeds: list[int | None] = [None],
    batch_size: int = 1,
    enable_sqs: bool = False,
    iterations: int | None = None,
    sqs_engine: str | None = None,
    template_path: Path | None = None,
    nneigh: list[int] | None = None,
    strict_total_counts: dict[str, int] | None = None,
    compare_methods: bool = False,
    phase_name: str | None = None,
) -> list[Path]:
    """
    Run modeling workflow, first generate supercell, then shuffle/sqs structures.

    Args:
        name: Name of the modeling
        poscar: Path to POSCAR file
        outdir: Output directory
        supercell_factors: Factors for supercell (nx, ny, nz)
        structure_info: Structure info
        shuffle_seeds: Seeds for shuffle and v2. Unspecified v2 seeds start at 0.
        batch_size: Batch size for modeling
        iterations: Backend iteration budget. v1 retains its 1e7 default; v2 uses 20000.
    Returns:
        List: List of output files
    """
    engine = DEFAULT_SQS_ENGINE if sqs_engine is None else sqs_engine
    if engine not in {"v1", "v2"}:
        raise ValueError(f"Unknown SQS engine {engine!r}. Choose 'v1' or 'v2'.")
    use_v2 = enable_sqs and engine == "v2"
    if not use_v2 and (template_path is not None or strict_total_counts is not None or nneigh is not None or compare_methods):
        raise ValueError("--template, --nneigh, --strict-total-counts, and --compare-methods require SOF-SQS-v2 with --enable-sqs")
    if sqs_engine == "v2" and not enable_sqs:
        raise ValueError("--sqs-engine v2 requires --enable-sqs")
    if enable_sqs and iterations is not None and (int(iterations) != iterations or iterations <= 0):
        raise ValueError("SQS iterations must be a positive integer")
    if enable_sqs and engine == "v1" and any(seed is not None for seed in shuffle_seeds):
        raise ValueError(
            "SOF-SQS-v1 uses sqsgenerator, which exposes no seed control; "
            "remove --seeds because v1 seed reproducibility is unsupported"
        )

    outdir = outdir / name
    if use_v2:
        return _run_sof_sqs_v2(
            name=name,
            poscar=poscar,
            outdir=outdir,
            factors=supercell_factors,
            structure_info=structure_info,
            template_path=template_path,
            nneigh=nneigh,
            seeds=shuffle_seeds,
            batch_size=batch_size,
            iterations=20_000 if iterations is None else int(iterations),
            strict_total_counts=strict_total_counts,
            compare_methods=compare_methods,
            phase_name=phase_name,
        )
    target_outdir = outdir
    if target_outdir.exists() or target_outdir.is_symlink():
        raise FileExistsError(
            f"Refusing to overwrite existing modeling output directory: {target_outdir}"
        )
    target_outdir.parent.mkdir(parents=True, exist_ok=True)
    temporary = TemporaryDirectory(
        prefix=f".{name}-modeling-", dir=target_outdir.parent
    )
    outdir = Path(temporary.name) / target_outdir.name
    outdir.mkdir()

    # Get unitcell
    if poscar.is_file():
        logging.info(f"Using poscar {poscar}")
    elif structure_info:
        logging.info(f"Using structure info {structure_info}")
        poscar = unitcell2file(structure_info=structure_info, outdir=outdir)
    else:
        raise ValueError("Either POSCAR file path or structure_info should be provided")

    # Save supercell template for reference
    supercell = supercell2file(poscar, outdir, supercell_factors)

    modeler = ModelStruct(
        name=name,
        poscar=poscar,
        factors=supercell_factors,
        struct_info=structure_info,
        batch_size=batch_size,
    )

    # Save SOF → integer conversion log
    if hasattr(modeler, "_sof_integer_log") and modeler._sof_integer_log:
        import csv
        log_path = outdir / f"{name}-sof-integers.csv"
        fieldnames = [
            "Site", "Element", "SOF", "Multiplicity", "Factor",
            "Raw", "Rounded", "Adjusted", "Delta",
        ]
        with open(log_path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
            w.writeheader()
            w.writerows(modeler._sof_integer_log)
        logging.info(f"SOF integer conversion log saved to {log_path}")

    # Choose model engine
    generator = (
        modeler.model_by_sqsgen(iterations=10_000_000 if iterations is None else int(iterations))
        if enable_sqs
        else modeler.model_by_shuffle(seeds=shuffle_seeds)
    )

    # Save structures
    filepaths = []
    for filename, struct in generator:
        struct.add_constraints()
        poscar = outdir.joinpath(filename)
        SimplePoscar.write_poscar(poscar=poscar, struct=struct, comment=str(filename))
        if structure_info and (re.search(r"-(?:shuffle|sqsgen)\d+$", filename.stem)
                               or (enable_sqs and len(modeler.site_integers) == 1)):
            from src.modeling.sof_infer import infer_sof, read_poscar_struct
            from src.modeling.sof_sqs import template_from_structure_info

            template, _ = template_from_structure_info(structure_info, supercell_factors)
            readback = infer_sof(read_poscar_struct(poscar), template)
            expected = {
                site: {element: count for element, count in counts.items() if count}
                for (site, _), counts in modeler.site_integers.items()
            }
            actual = {
                site: values["counts"]
                for site, values in readback.get("groups", {}).items()
            }
            if readback["status"] != "ok" or actual != expected:
                raise RuntimeError(
                    f"Written structure {poscar} failed independent site/occupancy readback: "
                    f"status={readback['status']}, expected={expected}, actual={actual}"
                )
            logging.info(
                "Independent POSCAR readback passed: path=%s atoms=%s counts=%s sha256=%s",
                poscar, len(readback["atom_mapping"]), actual,
                hashlib.sha256(poscar.read_bytes()).hexdigest(),
            )
        logging.info(f"Structure saved to {poscar}")
        filepaths.append(poscar)

    _publish_directory_exclusive(outdir, target_outdir)
    temporary.cleanup()
    published_paths = [target_outdir / path.name for path in filepaths]
    logging.info(f"Structures generation completed, files saved to {target_outdir}")
    return published_paths


def _run_sof_sqs_v2(
    *,
    name: str,
    poscar: Path,
    outdir: Path,
    factors: tuple[int, int, int],
    structure_info: dict[str, Any],
    template_path: Path | None,
    nneigh: list[int] | None,
    seeds: list[int | None],
    batch_size: int,
    iterations: int,
    strict_total_counts: dict[str, int] | None,
    compare_methods: bool,
    phase_name: str | None,
) -> list[Path]:
    try:
        import importlib.metadata
        from pymatgen.core import Lattice, Structure
        from pymatgen.io.vasp import Poscar
    except ImportError as exc:  # pragma: no cover - requires an incomplete installation
        raise RuntimeError(
            "SOF-SQS-v2 POSCAR output requires pymatgen. Install POSCARKIT with its dependencies (`pip install -e .`)."
        ) from exc

    from src.modeling.site_geometry import SiteTemplate
    from src.modeling.sof_sqs import (
        build_struct,
        generate_comparison,
        template_from_structure_info,
        validate_template_targets,
    )
    from src.modeling.sof_infer import infer_sof, read_poscar_struct

    if not structure_info:
        raise ValueError(
            "SOF-SQS-v2 requires --config and --phase for SOF targets. "
            "A POSCAR alone does not identify site groups or target occupancies."
        )
    expected_template, targets = template_from_structure_info(structure_info, factors)
    template = SiteTemplate.read_json(template_path) if template_path is not None else expected_template
    groups, elements, _ = validate_template_targets(template, targets, expected=expected_template)

    if poscar.is_file():
        template = _use_poscar_geometry(template, read_poscar_struct(poscar), template_path is not None)
    if nneigh is None:
        nneigh = _default_shell_boundaries(template, phase_name)

    if seeds and seeds != [None]:
        if any(seed is not None and (isinstance(seed, bool) or not isinstance(seed, Integral) or seed < 0) for seed in seeds):
            raise ValueError("SOF-SQS-v2 seeds must be nonnegative integers")
        actual_seeds = [index if seed is None else int(seed) for index, seed in enumerate(seeds)]
    else:
        if isinstance(batch_size, bool) or not isinstance(batch_size, Integral) or batch_size < 1:
            raise ValueError("SOF-SQS-v2 batch size must be a positive integer")
        actual_seeds = list(range(batch_size))
    if len(set(actual_seeds)) != len(actual_seeds):
        raise ValueError("SOF-SQS-v2 seeds must be unique; duplicate seeds would map to the same output filename")
    expected_outputs = [
        outdir / f"{name}-sqs-v2-seed{seed}.vasp" for seed in actual_seeds
    ]
    if compare_methods:
        expected_outputs.extend(outdir / f"{name}-sof-shuffle-seed{seed}.vasp" for seed in actual_seeds)
        expected_outputs.extend(
            outdir / f"{name}-normal-sqs-repeat{repeat}.vasp"
            for repeat in range(1, len(actual_seeds) + 1)
        )
    expected_outputs.extend((
        outdir / f"{name}-sqs-v2-template.json",
        outdir / f"{name}-sqs-v2-manifest.json",
    ))
    existing = [str(path) for path in expected_outputs if path.exists()]
    if existing:
        raise FileExistsError(
            "SOF-SQS-v2 refuses to overwrite existing outputs; choose a new --name or --outdir. "
            f"Existing files: {existing}"
        )

    start = time.perf_counter()
    comparison = generate_comparison(
        template,
        targets,
        boundaries=nneigh,
        iterations=iterations,
        seeds=actual_seeds,
        strict_total_counts=strict_total_counts,
        include_controls=compare_methods,
    )
    template_filename = f"{name}-sqs-v2-template.json"
    manifest_filename = f"{name}-sqs-v2-manifest.json"
    template_bytes = (json.dumps(template.to_dict(), indent=2, sort_keys=True, allow_nan=False) + "\n").encode()
    template_digest = hashlib.sha256(template_bytes).hexdigest()

    structures = comparison.pop("structures")
    manifest = {
        "schema": "poscarkit.sof-sqs-comparison/v2",
        "engine": "sof-sqs-v2",
        "name": name,
        "units": {"pair_error": "percentage_points", "elapsed_time": "seconds", "distance": "angstrom"},
        "template": {
            "path": template_filename,
            "sha256": template_digest,
            "schema": template.schema,
            "site_count": len(template.expand_sites()),
            "groups": groups,
            "elements": elements,
            "expanded_lattice_angstrom": template.expanded_lattice.tolist(),
            "origin_convention": template.origin_convention,
        },
        "settings": {
            "factors": list(factors),
            "iterations_per_v2_search": iterations,
            "seeds": actual_seeds,
            "comparison_controls_enabled": compare_methods,
            "shell_boundaries": list(nneigh),
            "default_ionic_constraints": "all free; no selective-dynamics flags are written",
            "pymatgen_version": _installed_version("pymatgen"),
            "spglib_version": _installed_version("spglib"),
            "numpy_version": np.__version__,
            "sqsgenerator_version": _installed_version("sqsgenerator") if compare_methods else None,
            "ordinary_sqs_budget_note": (
                "sqsgenerator receives the same iteration limit; its internal proposal and objective-evaluation counts are not exposed"
            ),
        },
        "target_sofs": targets,
        **comparison,
    }

    outdir.mkdir(parents=True, exist_ok=True)
    result_paths: list[Path] = []
    with TemporaryDirectory(prefix=".sqs-v2-", dir=outdir) as staging_dir:
        staging = Path(staging_dir)
        for item, run in zip(structures, comparison["runs"], strict=True):
            method = item["method"]
            repeat = item["repeat"]
            seed = item["seed"]
            if method == "sof-sqs-v2":
                filename = f"{name}-sqs-v2-seed{seed}.vasp"
            elif method == "sof-shuffle":
                filename = f"{name}-sof-shuffle-seed{seed}.vasp"
            else:
                filename = f"{name}-normal-sqs-repeat{repeat}.vasp"
            struct = build_struct(template, elements, item["occupation"])
            pmg_structure = Structure(
                Lattice(struct.cell), struct.symbols, [atom.coord for atom in struct],
                to_unit_cell=True,
            )
            output_path = staging / filename
            Poscar(pmg_structure, sort_structure=True).write_file(str(output_path), direct=True)
            mapped = infer_sof(read_poscar_struct(output_path), template)
            expected_counts = {
                group: {element: count for element, count in zip(elements, row, strict=True) if count}
                for group, row in zip(groups, run["counts_by_group"], strict=True)
            }
            actual_counts = {group: data["counts"] for group, data in mapped["groups"].items()}
            site_symbols = {(row["site_id"], tuple(row["translation"])): row["symbol"]
                            for row in mapped.get("atom_mapping", [])}
            expected_symbols = {(site.site_id, site.translation): symbol for site, symbol in
                                zip(template.expand_sites(), struct.symbols, strict=True)}
            if mapped["status"] != "ok" or actual_counts != expected_counts or site_symbols != expected_symbols:
                raise RuntimeError(f"Generated {filename} failed template and occupancy readback: {mapped['status']}")
            run.update(poscar=filename, poscar_sha256=hashlib.sha256(output_path.read_bytes()).hexdigest(),
                       readback_group_counts=actual_counts)
            result_paths.append(outdir / filename)

        (staging / template_filename).write_bytes(template_bytes)
        manifest["elapsed_s"] = time.perf_counter() - start
        (staging / manifest_filename).write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        # Publish the manifest last and exclusively create each output.
        published = []
        try:
            for path in [outdir / template_filename, *result_paths, outdir / manifest_filename]:
                with path.open("xb") as destination, (staging / path.name).open("rb") as source:
                    published.append(path)
                    copyfileobj(source, destination)
        except BaseException:
            for path in published:
                path.unlink()
            raise
    logging.info("SOF-SQS-v2 structures and comparison manifest saved to %s", outdir)
    return result_paths


def _installed_version(package: str) -> str | None:
    try:
        return version(package)
    except PackageNotFoundError:
        return None  # A bundled executable can omit distribution metadata.


def _use_poscar_geometry(template, struct: Struct, explicit_template: bool):
    """Associate the input's primitive positions with the configured site groups."""
    from src.modeling.sof_infer import infer_sof

    primitive_shift = np.asarray(template.factors) * np.asarray(template.origin)
    primitive_origin = tuple(float(value) for value in np.mod(primitive_shift, 1.0))
    lattice = template.lattice if explicit_template else tuple(map(tuple, struct.cell))
    primitive = replace(template, lattice=lattice, factors=(1, 1, 1), origin=primitive_origin)
    tolerance = {"cell_tolerance": 1e-6, "distance_tolerance": 1e-6} if explicit_template else {}
    mapping = infer_sof(struct, primitive, **tolerance)
    if mapping["status"] != "ok":
        raise ValueError(f"--poscar does not match the configured primitive site geometry ({mapping['status']}). "
                         + " ".join(mapping["warnings"]))
    if explicit_template:
        return template
    coords = {row["site_id"]: tuple(float(value) for value in np.mod(atom.coord, 1.0))
              for row, atom in zip(mapping["atom_mapping"], struct, strict=True)}
    return replace(template, lattice=lattice, sites=tuple(replace(site, fractional=coords[site.site_id]) for site in template.sites))


def _default_shell_boundaries(template, phase: str | None) -> list[int]:
    phase = (phase or "").lower()
    if phase in {"fcc", "l12", "fcc_l12", "fcc-l12"}:
        return [0, 12, 18, 42, 54]
    if phase in {"bcc", "b2", "bcc_b2", "bcc-b2"}:
        return [0, 8, 14]

    from src.modeling.sro import _periodic_neighbor_lists

    positions = np.asarray([site.fractional for site in template.expand_sites()])
    # Find a complete nearest-neighbor shell on templates without a preset.
    neighbor_lists = _periodic_neighbor_lists(template.expanded_lattice, positions, 16)
    widths = set()
    for edges in neighbor_lists:
        distances = np.asarray([edge[2] for edge in edges])
        width = int(np.sum(distances - distances[0] <= 1e-5))
        if width == len(edges):
            raise ValueError("Could not determine a complete first shell automatically. Pass --nneigh 0 N1 N2 ...")
        widths.add(width)
    if len(widths) != 1:
        raise ValueError("Site groups have different first-shell sizes. Pass --nneigh 0 N1 N2 ... or use --sqs-engine v1.")
    return [0, widths.pop()]
