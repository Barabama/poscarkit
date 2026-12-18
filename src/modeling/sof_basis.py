"""NumPy nearest-basis assignment of FCC atoms to 1a/3c sublattices.

This is the package implementation behind ``poscarkit sof-infer --method
basis`` and the compatibility wrapper ``scripts/sublattice_sof.py``.  It has
no dependency on pymatgen, ASE, scipy, or spglib.
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path
import re
import warnings

import numpy as np


BASIS_FCC = np.array([
    [0.0, 0.0, 0.0],     # 1a corner
    [0.0, 0.5, 0.5],     # 3c face centers
    [0.5, 0.0, 0.5],
    [0.5, 0.5, 0.0],
])
SUBL_NAMES = {0: "1a", 1: "3c", 2: "3c", 3: "3c"}
_TAIL_NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]+)?")


def _validate_poscar_tail(tail, n_atoms):
    """Validate velocities and return whether a blank line introduced ion velocities."""
    while tail and not tail[-1].strip():
        tail.pop()
    if not tail:
        return False
    lines = iter(tail)

    def vectors(count, block):
        for index in range(count):
            fields = next(lines, "").split()
            if (len(fields) != 3 or not all(_TAIL_NUMBER.fullmatch(value) for value in fields)
                    or not np.isfinite(np.asarray(fields, dtype=float)).all()):
                raise ValueError(f"invalid {block} row {index + 1} of {count}: expected three finite decimal numbers")

    header = next(lines).strip().lower()
    if " ".join(header.split()) == "lattice velocities and vectors":
        if next(lines, "").strip() not in {"0", "1"}:
            raise ValueError("expected lattice velocity initialization state 0 or 1")
        vectors(6, "lattice velocity/vector")
        header = next(lines, None)
        if header is None:
            return False
        header = header.strip().lower()
    if header not in {"", "cartesian", "c", "k", "kpoints", "direct", "d"}:
        raise ValueError("extra coordinate or unsupported POSCAR tail after declared atoms")
    vectors(n_atoms, "ion velocity")
    if any(line.strip() for line in lines):
        raise ValueError("extra coordinate or unsupported data after ion velocity block")
    return header == ""


def read_poscar_data(path, *, diagnostics=None):
    """Read a named POSCAR coordinate block in file order, including flags."""
    try:
        iterator = iter(Path(path).read_text(encoding="utf-8-sig").splitlines())
        next(iterator)
        scale = np.array(next(iterator).split(), dtype=float)
        lat = np.array([next(iterator).split() for _ in range(3)], dtype=float)
        if lat.shape != (3, 3) or not np.isfinite(lat).all() or not np.linalg.det(lat):
            raise ValueError("invalid lattice vectors")
        if scale.size == 1 and scale[0] < 0:
            scale = np.cbrt(-scale / abs(np.linalg.det(lat)))
        if scale.size not in (1, 3) or not np.isfinite(scale).all() or np.any(scale <= 0):
            raise ValueError("expected one nonzero scale or three positive scales")
        lat *= scale
        symbols = next(iterator).split()
        if not symbols or any(not symbol[0].isalpha() for symbol in symbols):
            raise ValueError("no trusted element names; use a named POSCAR")
        counts = [int(value) for value in next(iterator).partition("!")[0].split()]
        n_atoms = sum(counts)
        if len(counts) != len(symbols) or min(counts) < 0 or not n_atoms:
            raise ValueError("invalid species counts")
        mode = next(iterator).strip().lower()
        selective = mode.startswith("s")
        if selective:
            mode = next(iterator).strip().lower()
        if not mode.startswith(("d", "c", "k")):
            raise ValueError("expected Direct or Cartesian coordinates")
        coords, flags = [], []
        for index in range(n_atoms):
            fields = next(iterator).split()
            coords.append(fields[:3])
            constraints = [value.upper() for value in fields[3:6]] if selective else []
            if selective and (len(constraints) != 3 or set(constraints) - {"T", "F"}):
                raise ValueError(f"invalid Selective Dynamics flags at atom {index}")
            flags.append(constraints)
        implicit_velocities = _validate_poscar_tail(list(iterator), n_atoms)
        coords = np.asarray(coords, dtype=float)
    except StopIteration:
        raise ValueError(
            f"{path}: malformed POSCAR, file ends before all declared atoms "
            "were read"
        ) from None
    except (ValueError, IndexError) as exc:
        raise ValueError(f"{path}: cannot parse POSCAR ({exc})") from exc
    if lat.shape != (3, 3) or not np.isfinite(lat).all():
        raise ValueError(f"{path}: invalid lattice vectors")
    if coords.shape != (n_atoms, 3) or not np.isfinite(coords).all():
        raise ValueError(f"{path}: invalid or missing atomic coordinates")
    if mode.startswith("d"):
        frac, cart = coords, coords @ lat
    else:
        cart = coords * scale
        frac = cart @ np.linalg.inv(lat)
    labels = [symbol for symbol, count in zip(symbols, counts) for _ in range(count)]
    if implicit_velocities:
        message = (f"{path}: interpreted {n_atoms} numeric triples after a blank line as ion velocities. "
                   "These rows were excluded from atom coordinates.")
        if diagnostics is None:
            warnings.warn(message, UserWarning, stacklevel=2)
        else:
            diagnostics.append(message)
    return labels, lat, cart, frac, flags


def read_poscar(path, *, diagnostics=None):
    """Return labels, lattice, Cartesian angstroms and fractional coordinates."""
    return read_poscar_data(path, diagnostics=diagnostics)[:4]


def supercell_shape(n_atoms, per_cell=4):
    """Infer an integer cubic FCC supercell shape from the atom count."""
    shape = int(round((n_atoms / per_cell) ** (1 / 3)))
    if per_cell * shape ** 3 != n_atoms:
        raise ValueError(
            f"{n_atoms} atoms is not a perfect cubic supercell of {per_cell} "
            "atoms/cell; the basis method supports only cubic FCC supercells. "
            "Use --method template with an explicit SiteTemplate for non-cubic cells."
        )
    return shape


def validate_cubic_cell(lat, shape, tolerance=1e-6):
    """Reject cells that are not a cubic FCC supercell of ``shape``."""
    unit_cell = np.asarray(lat, dtype=float) / shape
    if unit_cell.shape != (3, 3) or not np.isfinite(unit_cell).all() or not np.linalg.det(unit_cell):
        raise ValueError("invalid cubic lattice")
    lengths = np.linalg.norm(unit_cell, axis=1)
    scale = max(float(lengths.max()), 1e-12)
    off_diagonal = unit_cell - np.diag(np.diag(unit_cell))
    if (
        np.max(np.abs(off_diagonal)) > tolerance * scale
        or np.max(np.abs(lengths - lengths[0])) > tolerance * scale
    ):
        raise ValueError(
            "the basis method supports only cubic FCC supercells with equal "
            "orthogonal cell vectors; this cell is non-cubic. Use --method "
            "template with an explicit SiteTemplate for non-cubic cells."
        )


def _minimage_dist(frac_delta, unit_cell):
    """Minimum-image Cartesian distances for unit-cell fractional deltas."""
    delta = frac_delta - np.round(frac_delta)
    return np.linalg.norm(delta @ unit_cell, axis=-1)


def find_origin(frac, unit_cell, n_sites=4, radius=0.7):
    """Detect FCC site-cluster centers in folded unit-cell coordinates.

    The returned order is determined by the input atom order and must not be
    used as an absolute 1a/3c label.
    """
    n_atoms = len(frac)
    centers = np.zeros((n_sites, 3))
    remaining = np.ones(n_atoms, dtype=bool)
    for index in range(n_sites):
        if not remaining.any():
            raise ValueError("too few distinct FCC site clusters")
        probe = frac[remaining][0]
        in_cluster = remaining & (_minimage_dist(frac - probe, unit_cell) < radius)
        if in_cluster.sum() == 0:
            raise RuntimeError("site-cluster detection failed; increase radius")
        angles = 2 * np.pi * frac[in_cluster]
        centers[index] = (
            np.arctan2(np.sin(angles).mean(0), np.cos(angles).mean(0))
            / (2 * np.pi)
        ) % 1.0
        remaining &= ~in_cluster
    for _ in range(5):
        deltas = frac[None, :, :] - centers[:, None, :]
        labels = (_minimage_dist(deltas.reshape(-1, 3), unit_cell) ** 2)
        labels = labels.reshape(len(centers), n_atoms).argmin(0)
        for index in range(len(centers)):
            mask = labels == index
            if not mask.any():
                raise ValueError("empty FCC site cluster")
            angles = 2 * np.pi * frac[mask]
            centers[index] = (
                np.arctan2(np.sin(angles).mean(0), np.cos(angles).mean(0))
                / (2 * np.pi)
            ) % 1.0
    return centers


def _circular_mean(frac_positions):
    """Return the periodic component-wise mean of fractional coordinates."""
    angles = 2 * np.pi * frac_positions
    return (
        np.arctan2(np.sin(angles).mean(axis=0), np.cos(angles).mean(axis=0))
        / (2 * np.pi)
    ) % 1.0


def _wrap_fractional(delta):
    """Wrap fractional deltas to the nearest periodic image."""
    return delta - np.round(delta)


def _normalize_origin(origin):
    """Validate and fold a unit-cell fractional 1a origin."""
    origin = np.asarray(origin, dtype=float)
    if origin.shape != (3,) or not np.isfinite(origin).all():
        raise ValueError("origin/basis_offset must contain three finite numbers")
    return origin % 1.0


def _best_center_matching(centers, expected, unit_cell):
    """Find a one-to-one center/expected-site matching without scipy."""
    from itertools import permutations

    count = len(expected)
    distances = _minimage_dist(
        (centers[:, None, :] - expected[None, :, :]).reshape(-1, 3), unit_cell
    ).reshape(count, count)
    best_perm = None
    best_cost = None
    for perm in permutations(range(count)):
        cost = float(sum(
            distances[actual, expected_index]
            for actual, expected_index in enumerate(perm)
        ))
        if best_cost is None or cost < best_cost:
            best_cost = cost
            best_perm = perm
    return distances, best_perm


def _validate_site_centers(centers, origin, unit_cell, basis, tolerance):
    """Validate that detected centers match the translated FCC basis."""
    expected = (origin + basis) % 1.0
    distances, matching = _best_center_matching(centers, expected, unit_cell)
    matched_distances = np.array([
        distances[actual, expected_index]
        for actual, expected_index in enumerate(matching)
    ])
    if np.any(matched_distances > tolerance):
        raise ValueError(
            "detected FCC site clusters do not match the supplied/reference "
            f"origin within {tolerance:.3f} A; check the reference, atom order, "
            "supercell shape, or thermal displacement"
        )
    return matching


def _match_sites(frac, shape, unit_cell, origin, basis, distance_tolerance, ambiguity_tolerance):
    """Index each periodic site by its conventional cell and basis number."""
    positions = (frac % 1.0) * shape - origin
    distances = np.column_stack([
        _minimage_dist(positions - site, unit_cell) for site in basis
    ])
    nearest = distances.argmin(axis=1)
    best, second = np.partition(distances, 1, axis=1)[:, :2].T
    if np.any(second - best <= max(ambiguity_tolerance, 1e-12)):
        raise ValueError("ambiguous nearest FCC sites")
    if np.any(best > distance_tolerance):
        raise ValueError(f"maximum FCC site distance {best.max():.6g} A exceeds {distance_tolerance} A")
    cells = np.rint(positions - basis[nearest]).astype(int) % shape
    site_ids = np.ravel_multi_index((*cells.T, nearest), (shape, shape, shape, len(basis)))
    if np.any(np.bincount(site_ids, minlength=len(frac)) != 1):
        raise ValueError("duplicate periodic FCC site occupation and vacant site")
    return nearest, best, site_ids


def _estimate_reference_origin(
    frac,
    lat,
    shape,
    basis,
    radius,
    reference_poscar,
    origin_tolerance,
    reference_tolerance,
    distance_tolerance,
    ambiguity_tolerance,
    diagnostics,
):
    """Estimate the target 1a origin from a canonical, atom-matched POSCAR."""
    _ref_labels, ref_lat, _ref_cart, ref_frac = read_poscar(reference_poscar, diagnostics=diagnostics)
    if len(ref_frac) != len(frac):
        raise ValueError(
            "reference_poscar must contain the same number of atoms as the target"
        )

    validate_cubic_cell(ref_lat, shape)
    ref_unit_cell = ref_lat / shape
    ref_folded = (ref_frac * shape) % 1.0
    ref_centers = find_origin(ref_folded, ref_unit_cell, len(basis), radius)

    ref_origin_dist = np.array([
        _minimage_dist(center, ref_unit_cell) for center in ref_centers
    ])
    ref_origin = ref_centers[int(ref_origin_dist.argmin())]
    if ref_origin_dist.min() > origin_tolerance:
        raise ValueError(
            "reference_poscar does not retain the conventional FCC origin; "
            "provide a canonical reference or an explicit origin/basis_offset"
        )
    _validate_site_centers(
        ref_centers, ref_origin, ref_unit_cell, basis, origin_tolerance
    )

    _match_sites(ref_frac, shape, ref_unit_cell, ref_origin, basis, distance_tolerance, ambiguity_tolerance)
    deltas = _wrap_fractional(frac - ref_frac)
    translation = _circular_mean(deltas)
    residual = _wrap_fractional(deltas - translation)
    residual_dist = _minimage_dist(residual, lat)
    if (
        np.max(residual_dist) > reference_tolerance
        or np.percentile(residual_dist, 99) > reference_tolerance
    ):
        raise ValueError(
            "reference_poscar atom ordering/correspondence could not be verified: "
            f"max/99th-percentile paired residual is {np.max(residual_dist):.3f}/"
            f"{np.percentile(residual_dist, 99):.3f} A; tolerance is "
            f"{reference_tolerance:.3f} A"
        )
    return (ref_origin + translation * shape) % 1.0


def _assign_sites(
    frac,
    lat,
    shape,
    basis=BASIS_FCC,
    radius=0.7,
    *,
    reference_poscar=None,
    origin=None,
    basis_offset=None,
    origin_tolerance=0.5,
    reference_tolerance=1.0,
    distance_tolerance=0.35,
    ambiguity_tolerance=0.01,
    require_origin=False,
    diagnostics=None,
):
    """Assign each atom to the nearest FCC basis site (minimum image).

    ``1a`` is not geometrically identifiable from an arbitrarily translated FCC
    coordinate set.  Use one of the following to make absolute labels reliable:

    * ``origin`` or its alias ``basis_offset``: the observed 1a position in
      folded unit-cell fractional coordinates;
    * ``reference_poscar``: a canonical, unshifted POSCAR with the same atom
      order.

    Without either source the indices are relative. Return basis indices,
    distances in angstrom, periodic site IDs and the resolved anchor.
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

    frac = np.asarray(frac, dtype=float)
    lat = np.asarray(lat, dtype=float)
    basis = np.asarray(basis, dtype=float)
    if shape <= 0 or frac.shape != (len(basis) * shape ** 3, 3) or not np.isfinite(frac).all():
        raise ValueError("expected a complete cubic supercell with finite coordinates")
    tolerances = [origin_tolerance, reference_tolerance, distance_tolerance, ambiguity_tolerance]
    if not np.isfinite(tolerances).all() or min(tolerances) < 0 or distance_tolerance == 0:
        raise ValueError("expected finite nonnegative tolerances and positive distance tolerance")
    validate_cubic_cell(lat, shape)
    unit_cell = lat / shape
    folded = (frac * shape) % 1.0

    if reference_poscar is not None:
        origin = _estimate_reference_origin(
            frac,
            lat,
            shape,
            basis,
            radius,
            reference_poscar,
            origin_tolerance,
            reference_tolerance,
            distance_tolerance,
            ambiguity_tolerance,
            diagnostics,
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
        origin = find_origin(folded, unit_cell, len(basis), radius)[0]

    nearest, best, site_ids = _match_sites(
        frac, shape, unit_cell, origin, basis, distance_tolerance, ambiguity_tolerance
    )
    if reference_poscar is not None or has_explicit_origin:
        centers = np.array([_circular_mean(folded[nearest == index]) for index in range(len(basis))])
        _validate_site_centers(centers, origin, unit_cell, basis, origin_tolerance)
    return nearest, best, site_ids, origin


def assign_sublattice(frac, lat, shape, basis=BASIS_FCC, radius=0.7, **kwargs):
    """Return basis indices and distances. Indices are relative without an origin source."""
    return _assign_sites(frac, lat, shape, basis, radius, **kwargs)[:2]


def infer_basis_report(
    labels,
    lat,
    frac,
    shape,
    *,
    origin=None,
    basis_offset=None,
    reference_poscar=None,
    origin_tolerance=0.5,
    reference_tolerance=1.0,
    distance_tolerance=0.35,
    ambiguity_tolerance=0.01,
    require_origin=False,
    input_path=None,
    diagnostics=None,
):
    """Return a JSON-ready basis-method SOF report.

    Without an explicit origin or reference POSCAR the report contains relative
    ``cluster_0..cluster_3`` labels.  Absolute ``1a``/``3c`` labels require one
    of those sources or ``require_origin=True`` to reject the call.
    """
    labels = np.asarray(labels)
    if len(labels) != len(frac):
        raise ValueError("species and coordinate counts differ")
    absolute = (
        reference_poscar is not None
        or origin is not None
        or basis_offset is not None
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        sublattice, nearest_distance, site_ids, resolved_origin = _assign_sites(
            frac,
            lat,
            shape,
            reference_poscar=reference_poscar,
            origin=origin,
            basis_offset=basis_offset,
            origin_tolerance=origin_tolerance,
            reference_tolerance=reference_tolerance,
            distance_tolerance=distance_tolerance,
            ambiguity_tolerance=ambiguity_tolerance,
            require_origin=require_origin,
            diagnostics=diagnostics,
        )

    if absolute:
        names = ["1a", "3c"]
        group_of = lambda index: SUBL_NAMES[int(index)]
    else:
        names = [f"cluster_{index}" for index in range(len(BASIS_FCC))]
        group_of = lambda index: names[int(index)]

    groups = {}
    for name in names:
        mask = np.array([group_of(index) == name for index in sublattice])
        counts = Counter(labels[mask].tolist())
        total = int(mask.sum())
        symbols = sorted(counts)
        groups[name] = {
            "site_count": total,
            "counts": {symbol: counts[symbol] for symbol in symbols},
            "fractions": (
                {symbol: counts[symbol] / total for symbol in symbols}
                if total else {}
            ),
        }

    if absolute:
        origin_source = (
            "reference_poscar" if reference_poscar is not None
            else "explicit_origin"
        )
    else:
        origin_source = "none_relative_clusters"

    return {
        "schema": "poscarkit.sof-inference/v1",
        "status": "ok",
        "method": "basis",
        "input": str(input_path) if input_path is not None else None,
        "input_atom_count": int(len(labels)),
        "supercell_shape": [int(shape), int(shape), int(shape)],
        "lattice_angstrom": np.asarray(lat, dtype=float).tolist(),
        "labels_absolute": bool(absolute),
        "origin_source": origin_source,
        "origin": resolved_origin.tolist() if absolute else None,
        "reference_poscar": str(reference_poscar) if reference_poscar is not None else None,
        "distance_tolerance_angstrom": distance_tolerance,
        "ambiguity_tolerance_angstrom": ambiguity_tolerance,
        "groups": groups,
        "thermal_displacement_angstrom": {
            "mean": float(np.mean(nearest_distance)),
            "max": float(np.max(nearest_distance)),
            "p99": float(np.percentile(nearest_distance, 99)),
        },
        "atoms_over_0_5_angstrom": int((nearest_distance > 0.5).sum()),
        "atom_mapping": [
            {
                "atom_index": index,
                "site_id": int(site_ids[index]),
                "symbol": str(labels[index]),
                "group": group_of(sublattice[index]),
                "distance_angstrom": float(nearest_distance[index]),
            }
            for index in range(len(labels))
        ],
        "warnings": [str(item.message) for item in caught],
    }
