"""Legacy command-line wrapper for the NumPy FCC 1a/3c basis method.

The implementation lives in :mod:`src.modeling.sof_basis`; this script keeps
the historical positional CLI so existing commands continue to work.  New
workflows should use ``poscarkit sof-infer --method basis`` instead.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys
import time

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.modeling.sof_basis import (  # noqa: E402
    BASIS_FCC,
    SUBL_NAMES,
    assign_sublattice,
    read_poscar,
    supercell_shape,
)


def sof_report(labels, sublattice, cluster_mode=False):
    """Print per-sublattice occupancy counts and site-occupancy fractions."""
    labels = np.asarray(labels)
    elements = sorted(set(labels))
    if cluster_mode:
        names = [f"cluster_{index}" for index in range(int(sublattice.max()) + 1)]
        label_of = lambda index: names[index]
    else:
        names = ["1a", "3c"]
        label_of = lambda index: SUBL_NAMES[index]
    group_of_atom = np.array([label_of(index) for index in sublattice])
    print(f"\n{'sublattice':>10} | {'N_total':>8} | " + "  ".join(f"{e:>8}" for e in elements))
    print("-" * 72)
    sof = {}
    for name in names:
        mask = group_of_atom == name
        row = [np.sum(mask & (labels == element)) for element in elements]
        total = sum(row)
        if total == 0:
            print(f"{name:>10} | {0:>8d} | " + "  ".join(f"{0:>8d}" for _ in elements))
            sof[name] = {element: float("nan") for element in elements}
            continue
        print(f"{name:>10} | {total:>8d} | " + "  ".join(f"{count:>8d}" for count in row))
        sof[name] = {element: count / total for element, count in zip(elements, row)}
    print("-" * 72)
    if cluster_mode:
        print("Site-occupancy fractions (row-normalised, RELATIVE cluster labels):")
        print("  cluster_0 is the cluster containing the first atom row; the labels")
        print("  are NOT absolute CALPHAD 1a/3c and change under atom reordering or")
        print("  cell translation. Re-run with --origin/--reference-poscar for 1a/3c.")
    else:
        print("Site-occupancy fractions (row-normalised):")
    for name in names:
        print(f"  {name:>4}: " + "  ".join(f"{element}={sof[name][element]:.4f}" for element in elements))
    return sof


def _build_parser():
    parser = argparse.ArgumentParser(
        description=(
            "Legacy wrapper for FCC 1a/3c site-occupancy fractions using a NumPy "
            "nearest-basis method. Absolute 1a labels require --reference-poscar, "
            "--origin, or --basis-offset. Prefer: poscarkit sof-infer --method basis."
        )
    )
    parser.add_argument(
        "path", nargs="?", default="temp_md/Random-973K.vasp",
        help="target POSCAR (default: temp_md/Random-973K.vasp)",
    )
    origin_group = parser.add_mutually_exclusive_group()
    origin_group.add_argument(
        "--origin", nargs=3, type=float, metavar=("X", "Y", "Z"),
        help="observed 1a origin in folded unit-cell fractional coordinates",
    )
    origin_group.add_argument(
        "--basis-offset", nargs=3, type=float, metavar=("X", "Y", "Z"),
        help="alias for --origin (translated FCC basis offset)",
    )
    parser.add_argument(
        "--reference-poscar",
        help="canonical unshifted POSCAR with the same atom ordering",
    )
    parser.add_argument(
        "--origin-tolerance", type=float, default=0.5,
        help="center-to-reference tolerance in Angstrom (default: 0.5)",
    )
    parser.add_argument(
        "--reference-tolerance", type=float, default=1.0,
        help="maximum/99th-percentile paired residual tolerance in Angstrom "
             "(default: 1.0)",
    )
    parser.add_argument(
        "--require-origin", action="store_true",
        help="reject structures without reference_poscar/origin/basis_offset "
             "(no fallback; requires explicit absolute labels)",
    )
    parser.add_argument(
        "--allow-ambiguous-labels", action="store_true",
        help="deprecated compatibility flag; unanchored labels remain relative",
    )
    parser.add_argument("--distance-tolerance", type=float, default=0.35)
    parser.add_argument("--ambiguity-tolerance", type=float, default=0.01)
    return parser


def main(argv=None):
    args = _build_parser().parse_args(argv)
    started = time.time()
    diagnostics = []
    try:
        labels, lat, _cart, frac = read_poscar(args.path, diagnostics=diagnostics)
        shape = supercell_shape(len(labels), per_cell=4)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    has_explicit_origin = (
        args.reference_poscar is not None
        or args.origin is not None
        or args.basis_offset is not None
    )
    try:
        sublattice, mind = assign_sublattice(
            frac,
            lat,
            shape,
            reference_poscar=args.reference_poscar,
            origin=args.origin,
            basis_offset=args.basis_offset,
            origin_tolerance=args.origin_tolerance,
            reference_tolerance=args.reference_tolerance,
            distance_tolerance=args.distance_tolerance,
            ambiguity_tolerance=args.ambiguity_tolerance,
            require_origin=args.require_origin,
            diagnostics=diagnostics,
        )
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    for message in dict.fromkeys(diagnostics):
        print(f"Warning: {message}", file=sys.stderr)
    elapsed = time.time() - started
    print(f"file: {args.path}")
    print(f"atoms: {len(labels):,}   supercell: {shape}x{shape}x{shape}   "
          f"elapsed: {elapsed:.2f} s")
    print(f"thermal displacement from ideal sites: mean={mind.mean():.4f} A  "
          f"max={mind.max():.4f} A  p99={np.percentile(mind, 99):.4f} A")
    print(f"atoms > 0.5 A from ideal site: {int((mind > 0.5).sum())}  "
          f"(assignment boundary ~1.26 A)")
    sof_report(labels, sublattice, cluster_mode=not has_explicit_origin)
    return 0


if __name__ == "__main__":
    sys.exit(main())
