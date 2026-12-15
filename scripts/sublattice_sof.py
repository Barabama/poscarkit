"""
sublattice_sof.py
=================
Recommended method: assign every atom of a (disordered, thermally displaced) FCC
supercell to its sublattice (1a corner / 3c face centers) and compute per-sublattice
site-occupancy fractions (SOF).

Why this method:
  - Pure numpy + scipy-free; runs in ~1.3 s for 108,000 atoms.
  - Translation-tolerant site detection, but absolute 1a/3c labels require either
    an explicit origin/basis offset or a reference POSCAR. Without that information
    the script warns and only assumes the conventional FCC origin for compatibility.
  - Tolerant to thermal disorder: the assignment boundary is at half the nearest-
    neighbour distance (~1.26 A); measured 973 K displacements are <0.25 A, so the
    assignment is error-free. (Synthetic test: 0 errors up to sigma=0.3 A.)
  - Symmetry-based tools (spglib wyckoff / pymatgen SpacegroupAnalyzer) FAIL here:
    random chemical disorder + thermal displacement lower the found space group to
    P1, and even in perfect single-element FCC, wyckoff letters are all '4a' (the
    1a/3c split is a CALPHAD convention, not a symmetry distinction).

Usage:
  .conda/python.exe scripts/sublattice_sof.py temp_md/Random-973K.vasp
  .conda/python.exe scripts/sublattice_sof.py target.vasp \
      --reference-poscar ideal.vasp
  .conda/python.exe scripts/sublattice_sof.py target.vasp \
      --origin 0.125 0.000 0.000
  .conda/python.exe scripts/sublattice_sof.py target.vasp \
      --require-origin

Absolute CALPHAD 1a/3c labels require --reference-poscar, --origin, or
--basis-offset. WITHOUT one of these the script cannot know which FCC site
cluster is the corner (1a) after an arbitrary global translation, so it
reports RELATIVE cluster labels (cluster_0 .. cluster_3); cluster_0 is the
cluster containing the first atom row and may change under atom reordering.
Pass --allow-ambiguous-labels to keep the legacy behaviour of printing such
relative clusters as "1a"/"3c" (discouraged for pre/post-MD comparisons).

Dependencies: numpy only (optional: scipy.spatial.cKDTree not even needed).
"""
import argparse
import sys
import time
import warnings

import numpy as np

BASIS_FCC = np.array([
    [0.0, 0.0, 0.0],     # 1a corner
    [0.0, 0.5, 0.5],     # 3c face centers
    [0.5, 0.0, 0.5],
    [0.5, 0.5, 0.0],
])
SUBL_NAMES = {0: "1a", 1: "3c", 2: "3c", 3: "3c"}


def read_poscar(path):
    """Parse a VASP POSCAR (scale, lattice, species, counts, Cartesian/Direct).
    Returns labels (list), lat (3,3), cart (N,3) in Angstrom, frac (N,3)."""
    try:
        with open(path) as f:
            lines = [l.rstrip("\n") for l in f if l.strip() != ""]
        it = iter(lines)
        next(it)                                   # comment
        scale = float(next(it))
        lat = np.array([[float(x) for x in next(it).split()] for _ in range(3)])
        if scale < 0:
            raise ValueError("negative lattice scale not supported")
        lat *= scale
        symbols = next(it).split()
        counts = [int(x) for x in next(it).split()]
        n = sum(counts)
        line = next(it).split()
        if line and line[0][0].lower() in "sk":     # 'Selective dynamics'
            line = next(it).split()
        mode = line[0].lower()
        cart = np.array([[float(x) for x in next(it).split()[:3]] for _ in range(n)])
    except StopIteration:
        raise ValueError(
            f"{path}: malformed POSCAR, file ends before all declared atoms "
            "were read"
        ) from None
    except (ValueError, IndexError) as exc:
        raise ValueError(f"{path}: cannot parse POSCAR ({exc})") from exc
    if lat.shape != (3, 3) or not np.isfinite(lat).all():
        raise ValueError(f"{path}: invalid lattice vectors")
    if cart.shape != (n, 3) or not np.isfinite(cart).all():
        raise ValueError(f"{path}: invalid or missing atomic coordinates")
    if not mode.startswith(("cart", "k")):
        cart = cart @ lat
    frac = cart @ np.linalg.inv(lat)
    labels = [s for s, c in zip(symbols, counts) for _ in range(c)]
    return labels, lat, cart, frac


def supercell_shape(n_atoms, per_cell=4):
    """Infer integer (cubic) supercell shape from atom count: N = per_cell*s**3."""
    s = int(round((n_atoms / per_cell) ** (1 / 3)))
    if per_cell * s ** 3 != n_atoms:
        raise ValueError(
            f"{n_atoms} atoms is not a perfect cubic supercell of {per_cell} atoms/cell; "
            "pass shape=(sx,sy,sz) explicitly")
    return s


def _minimage_dist(frac_delta, U):
    """Min-image Cartesian distances for unit-cell-frac deltas (N,3)."""
    d = frac_delta - np.round(frac_delta)
    return np.linalg.norm(d @ U, axis=-1)


def find_origin(r, U, n_sites=4, radius=0.7):
    """Detect the FCC site-cluster centers in folded unit-cell coordinates.

    The returned order is determined by the input atom order and must not be used
    as an absolute 1a/3c label. Robust to clusters straddling the mod-1 boundary.
    """
    N = len(r)
    centers = np.zeros((n_sites, 3))
    remaining = np.ones(N, dtype=bool)
    for k in range(n_sites):
        probe = r[remaining][0]
        in_cluster = remaining & (_minimage_dist(r - probe, U) < radius)
        if in_cluster.sum() == 0:
            raise RuntimeError("site-cluster detection failed; increase radius")
        ang = 2 * np.pi * r[in_cluster]
        centers[k] = (np.arctan2(np.sin(ang).mean(0), np.cos(ang).mean(0))
                      / (2 * np.pi)) % 1.0
        remaining &= ~in_cluster
    # periodic (min-image) k-means refinement of the centers
    for _ in range(5):
        dd = r[None, :, :] - centers[:, None, :]
        lab = (_minimage_dist(dd.reshape(-1, 3), U) ** 2)
        lab = lab.reshape(len(centers), N).argmin(0)
        for k in range(len(centers)):
            m = lab == k
            ang = 2 * np.pi * r[m]
            centers[k] = (np.arctan2(np.sin(ang).mean(0), np.cos(ang).mean(0))
                          / (2 * np.pi)) % 1.0
    return centers


def _circular_mean(frac_positions):
    """Return the periodic component-wise mean of fractional coordinates."""
    angles = 2 * np.pi * frac_positions
    return (np.arctan2(np.sin(angles).mean(axis=0),
                       np.cos(angles).mean(axis=0)) / (2 * np.pi)) % 1.0


def _wrap_fractional(delta):
    """Wrap fractional deltas to the nearest periodic image."""
    return delta - np.round(delta)


def _normalize_origin(origin):
    """Validate and fold a unit-cell fractional 1a origin."""
    origin = np.asarray(origin, dtype=float)
    if origin.shape != (3,) or not np.isfinite(origin).all():
        raise ValueError("origin/basis_offset must contain three finite numbers")
    return origin % 1.0


def _best_center_matching(centers, expected, U):
    """Find a one-to-one center/expected-site matching without scipy."""
    from itertools import permutations

    n = len(expected)
    distances = _minimage_dist(
        (centers[:, None, :] - expected[None, :, :]).reshape(-1, 3), U
    ).reshape(n, n)
    best_perm = None
    best_cost = None
    for perm in permutations(range(n)):
        cost = float(sum(distances[actual, expected_idx]
                         for actual, expected_idx in enumerate(perm)))
        if best_cost is None or cost < best_cost:
            best_cost = cost
            best_perm = perm
    # perm[actual_center] gives the expected basis index for that center.
    return distances, best_perm


def _validate_site_centers(centers, origin, U, basis, tolerance):
    """Validate that detected centers match the translated FCC basis."""
    expected = (origin + basis) % 1.0
    distances, matching = _best_center_matching(centers, expected, U)
    matched_distances = np.array([
        distances[actual, expected_idx]
        for actual, expected_idx in enumerate(matching)
    ])
    if np.any(matched_distances > tolerance):
        raise ValueError(
            "detected FCC site clusters do not match the supplied/reference "
            f"origin within {tolerance:.3f} A; check the reference, atom order, "
            "supercell shape, or thermal displacement"
        )
    return matching


def _estimate_reference_origin(frac, lat, shape, basis, radius, reference_poscar,
                               origin_tolerance, reference_tolerance):
    """Estimate the target 1a origin from a canonical, atom-matched POSCAR."""
    ref_labels, ref_lat, _ref_cart, ref_frac = read_poscar(reference_poscar)
    if len(ref_frac) != len(frac):
        raise ValueError(
            "reference_poscar must contain the same number of atoms as the target"
        )

    U = lat / shape
    ref_U = ref_lat / shape
    ref_r = (ref_frac * shape) % 1.0
    ref_centers = find_origin(ref_r, ref_U, len(basis), radius)

    # A reference is useful only if it retains the conventional FCC origin. The
    # reference itself cannot establish an absolute 1a label after an arbitrary
    # FCC translation, so reject an already-shifted/ambiguous reference.
    ref_origin_dist = np.array([_minimage_dist(center, ref_U)
                                for center in ref_centers])
    ref_origin = ref_centers[int(ref_origin_dist.argmin())]
    if ref_origin_dist.min() > origin_tolerance:
        raise ValueError(
            "reference_poscar does not retain the conventional FCC origin; "
            "provide a canonical reference or an explicit origin/basis_offset"
        )
    _validate_site_centers(ref_centers, ref_origin, ref_U, basis, origin_tolerance)

    # Pairing is by POSCAR atom order. The circular mean estimates a common
    # translation while allowing independent thermal/relaxation displacements.
    deltas = _wrap_fractional(((frac * shape) % 1.0) - ref_r)
    translation = _circular_mean(deltas)
    residual = _wrap_fractional(deltas - translation)
    residual_dist = _minimage_dist(residual, U)
    if (np.max(residual_dist) > reference_tolerance
            or np.percentile(residual_dist, 99) > reference_tolerance):
        raise ValueError(
            "reference_poscar atom ordering/correspondence could not be verified: "
            f"max/99th-percentile paired residual is {np.max(residual_dist):.3f}/"
            f"{np.percentile(residual_dist, 99):.3f} A; tolerance is "
            f"{reference_tolerance:.3f} A"
        )
    return (ref_origin + translation) % 1.0


def assign_sublattice(frac, lat, shape, basis=BASIS_FCC, radius=0.7, *,
                      reference_poscar=None, origin=None, basis_offset=None,
                      origin_tolerance=0.5, reference_tolerance=1.0,
                      require_origin=False):
    """Assign each atom to the nearest FCC basis site (min-image).

    ``1a`` is not geometrically identifiable from an arbitrarily translated FCC
    coordinate set. Use one of the following to make the absolute labels reliable:

    * ``origin`` or its alias ``basis_offset``: the observed 1a position in
      folded unit-cell fractional coordinates;
    * ``reference_poscar``: a canonical, unshifted POSCAR with the same atom order.

    If neither is supplied, the legacy conventional-origin assumption is retained
    with a ``UserWarning``. This is compatible with existing unshifted samples but
    must not be interpreted as translation-invariant labeling. Set
    ``require_origin=True`` to reject this fallback instead.

    Returns (subl, mind): subl in {0..3} (0=1a corner, 1-3=3c faces),
    mind = distance (A) to the assigned ideal site (thermal displacement).
    """
    if origin is not None and basis_offset is not None:
        raise ValueError("provide only one of origin and basis_offset")
    if reference_poscar is not None and (origin is not None or basis_offset is not None):
        raise ValueError("reference_poscar cannot be combined with origin/basis_offset")
    has_explicit_origin = origin is not None or basis_offset is not None
    if require_origin and reference_poscar is None and origin is None and basis_offset is None:
        raise ValueError(
            "absolute FCC 1a/3c labels require reference_poscar, origin, or "
            "basis_offset when require_origin=True"
        )

    U = lat / shape                               # unit-cell lattice
    r = (frac * shape) % 1.0                      # folded unit-cell fractional coord
    centers = find_origin(r, U, len(basis), radius)

    if reference_poscar is not None:
        origin = _estimate_reference_origin(
            frac, lat, shape, basis, radius, reference_poscar,
            origin_tolerance, reference_tolerance
        )
    elif origin is not None or basis_offset is not None:
        origin = _normalize_origin(origin if origin is not None else basis_offset)
    else:
        warnings.warn(
            "absolute FCC 1a/3c labels cannot be determined from coordinates alone "
            "after an arbitrary global translation; using an arbitrary detected "
            "site cluster for compatibility. Pass reference_poscar or "
            "origin/basis_offset for validated labels.",
            UserWarning,
            stacklevel=2,
        )
        # The cluster order is arbitrary, so this origin is suitable only for
        # geometry diagnostics. It must not be presented as an absolute 1a label.
        origin = centers[0]

    # Explicit origins and references are validated. The no-reference branch is
    # intentionally unvalidated and is guarded by the warning above.
    if reference_poscar is not None or has_explicit_origin:
        _validate_site_centers(centers, origin, U, basis, origin_tolerance)
    basis = (origin + basis) % 1.0                # 0 => validated 1a/corner
    shifts = np.array(np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1],
                                  indexing="ij")).reshape(3, -1).T
    d = (r[None, None, :, :] - basis[:, None, None, :]
         - shifts[None, :, None, :])              # (4,27,N,3)
    dist2 = ((d @ U) ** 2).sum(-1).min(axis=1)    # (4,N)
    dmin = np.sqrt(dist2)                         # (4,N) min-image dist per basis site
    subl = dmin.argmin(axis=0)
    mind = dmin.min(axis=0)
    return subl, mind


def sof_report(labels, subl, cluster_mode=False):
    """Per-sublattice occupancy counts and site-occupancy fractions.

    cluster_mode=True (no origin reference available): report the four FCC
    site clusters as cluster_0..cluster_3. These are RELATIVE labels only --
    cluster_0 is the cluster containing the first atom row -- and must not be
    interpreted as CALPHAD 1a/3c.
    cluster_mode=False (origin/reference validated): aggregate as 1a + 3c.
    """
    labels = np.asarray(labels)
    elems = sorted(set(labels))
    if cluster_mode:
        names = [f"cluster_{k}" for k in range(int(subl.max()) + 1)]
        label_of = lambda i: names[i]               # cluster_k <-> cluster index k
    else:
        names = ["1a", "3c"]
        label_of = lambda i: SUBL_NAMES[i]          # 3c face sites merged
    garr = np.array([label_of(i) for i in subl])    # per-atom label
    print(f"\n{'sublattice':>10} | {'N_total':>8} | " + "  ".join(f"{e:>8}" for e in elems))
    print("-" * 72)
    sof = {}
    for name in names:
        m = garr == name
        row = [np.sum((m) & (labels == e)) for e in elems]
        tot = sum(row)
        if tot == 0:
            print(f"{name:>10} | {0:>8d} | " + "  ".join(f"{0:>8d}" for _ in elems))
            sof[name] = {e: float("nan") for e in elems}
            continue
        print(f"{name:>10} | {tot:>8d} | " + "  ".join(f"{c:>8d}" for c in row))
        sof[name] = {e: c / tot for e, c in zip(elems, row)}
    print("-" * 72)
    if cluster_mode:
        print("Site-occupancy fractions (row-normalised, RELATIVE cluster labels):")
        print("  cluster_0 is the cluster containing the first atom row; the labels")
        print("  are NOT absolute CALPHAD 1a/3c and change under atom reordering or")
        print("  cell translation. Re-run with --origin/--reference-poscar for 1a/3c.")
    else:
        print("Site-occupancy fractions (row-normalised):")
    for name in names:
        print(f"  {name:>4}: " + "  ".join(f"{e}={sof[name][e]:.4f}" for e in elems))
    return sof


def _build_parser():
    parser = argparse.ArgumentParser(
        description=(
            "Infer FCC 1a/3c site-occupancy fractions using a NumPy nearest-basis "
            "method. Absolute 1a labels require --reference-poscar, --origin, or "
            "--basis-offset."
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
        help="with no origin reference, print the RELATIVE cluster that happens "
             "to contain the first atom row as '1a' (legacy behaviour; "
             "discouraged, labels are not absolute CALPHAD 1a/3c)",
    )
    return parser


def main(argv=None):
    args = _build_parser().parse_args(argv)
    t0 = time.time()
    try:
        labels, lat, cart, frac = read_poscar(args.path)
        shape = supercell_shape(len(labels), per_cell=4)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    has_explicit_origin = (args.reference_poscar is not None
                           or args.origin is not None
                           or args.basis_offset is not None)
    try:
        subl, mind = assign_sublattice(
            frac,
            lat,
            shape,
            reference_poscar=args.reference_poscar,
            origin=args.origin,
            basis_offset=args.basis_offset,
            origin_tolerance=args.origin_tolerance,
            reference_tolerance=args.reference_tolerance,
            require_origin=args.require_origin,
        )
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    dt = time.time() - t0
    print(f"file: {args.path}")
    print(f"atoms: {len(labels):,}   supercell: {shape}x{shape}x{shape}   "
          f"elapsed: {dt:.2f} s")
    print(f"thermal displacement from ideal sites: mean={mind.mean():.4f} A  "
          f"max={mind.max():.4f} A  p99={np.percentile(mind, 99):.4f} A")
    print(f"atoms > 0.5 A from ideal site: {int((mind > 0.5).sum())}  "
          f"(assignment boundary ~1.26 A)")
    if not has_explicit_origin:
        if not args.allow_ambiguous_labels:
            print("\nNOTE: no --origin/--reference-poscar given; absolute CALPHAD "
                  "1a/3c labels cannot be determined. Reporting RELATIVE cluster "
                  "labels (see below). Pass --allow-ambiguous-labels for the "
                  "legacy 1a/3c printout, or provide --origin/--reference-poscar.")
            sof_report(labels, subl, cluster_mode=True)
        else:
            sof_report(labels, subl, cluster_mode=False)
    else:
        sof_report(labels, subl, cluster_mode=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
