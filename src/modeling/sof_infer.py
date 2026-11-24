"""Infer sublattice occupancies from a structure and a SiteTemplate."""

from __future__ import annotations

from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from ase.geometry import find_mic
from scipy.optimize import linear_sum_assignment
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

from src.modeling.base import Atom, Struct
from src.modeling.site_geometry import SiteTemplate


def read_poscar_struct(path: str | Path) -> Struct:
    """Read POSCAR/CONTCAR without de-duplication, preserving input atom order."""
    try:
        from pymatgen.io.vasp import Poscar
    except ImportError as exc:  # pragma: no cover - requires an incomplete installation
        raise RuntimeError(
            "SOF inference file input requires pymatgen. Install POSCARKIT with its dependencies (`pip install -e .`)."
        ) from exc

    poscar = Poscar.from_file(
        str(path), check_for_potcar=False, read_velocities=False
    )
    if not poscar.true_names:
        raise ValueError(
            "input has no trusted element names (VASP4 or guessed species); provide a POSCAR/CONTCAR with explicit element names"
        )
    structure = poscar.structure
    selective = poscar.selective_dynamics
    atoms = []
    for index, site in enumerate(structure):
        flags = []
        if selective is not None:
            flags = ["T" if value else "F" for value in selective[index]]
        atoms.append(Atom(
            index=index,
            symbol=site.specie.symbol,
            coord=np.asarray(site.frac_coords, dtype=float),
            constr=flags,
            note="",
            meta=None,
        ))
    return Struct(
        cell=np.asarray(structure.lattice.matrix, dtype=float),
        is_direct=True,
        atom_list=atoms,
    )


def infer_sof(
    struct: Struct,
    template: SiteTemplate,
    *,
    target: dict[str, dict[str, float]] | None = None,
    distance_tolerance: float = 0.35,
    cell_tolerance: float = 0.05,
    ambiguity_tolerance: float = 0.01,
) -> dict[str, Any]:
    """Map atoms one-to-one to expanded template sites and report group SOFs.

    Distances and tolerances are in angstrom. Target differences are
    ``inferred_fraction - target_fraction``.
    """
    if not np.isfinite([distance_tolerance, cell_tolerance, ambiguity_tolerance]).all():
        raise ValueError("All tolerances must be finite numbers in angstrom")
    if distance_tolerance <= 0 or cell_tolerance < 0 or ambiguity_tolerance < 0:
        raise ValueError("Use a positive distance tolerance and nonnegative cell and ambiguity tolerances")
    if target is not None:
        template_groups = {site.group for site in template.sites}
        for group, values in target.items():
            if group not in template_groups or not isinstance(values, dict) or not values:
                raise ValueError(f"target entry {group!r} must name a template group and contain element fractions")
            fractions = [float(value) for value in values.values()]
            if (not np.all(np.isfinite(fractions)) or any(value < 0 or value > 1 for value in fractions)
                    or not np.isclose(sum(fractions), 1.0, atol=1e-6)):
                raise ValueError(f"target fractions for group {group!r} must be finite, between 0 and 1, and sum to 1")
    expected_cell = template.expanded_lattice
    actual_cell = np.asarray(struct.cell, dtype=float)
    cell_vector_errors = np.linalg.norm(actual_cell - expected_cell, axis=1)
    report: dict[str, Any] = {
        "schema": "poscarkit.sof-inference/v1",
        "status": "ok",
        "units": {"distance": "angstrom", "fraction": "dimensionless"},
        "tolerances": {
            "distance_angstrom": distance_tolerance,
            "cell_vector_angstrom": cell_tolerance,
            "ambiguity_angstrom": ambiguity_tolerance,
        },
        "template": template.to_dict(),
        "input_atom_count": len(struct),
        "template_site_count": len(template.expand_sites()),
        "cell_vector_errors_angstrom": [float(x) for x in cell_vector_errors],
        "matched_distance_angstrom": None,
        "groups": {},
        "unmatched_atoms": [],
        "unmatched_sites": [],
        "ambiguous_atoms": [],
        "warnings": [],
    }

    if np.max(cell_vector_errors, initial=0.0) > cell_tolerance:
        report["status"] = "invalid_cell"
        report["warnings"].append(
            "Input lattice differs from the template expanded lattice beyond cell tolerance; check template, factors, or origin/cell convention."
        )
        return report

    sites = template.expand_sites()
    if len(struct) != len(sites):
        report["status"] = "site_count_mismatch"
        report["warnings"].append(f"Input has {len(struct)} atoms but template expands to {len(sites)} sites.")
        report["unmatched_atoms"] = list(range(len(struct)))
        report["unmatched_sites"] = [site.site_id for site in sites]
        return report

    if struct.is_direct:
        atom_frac = np.asarray([atom.coord for atom in struct], dtype=float)
    else:
        atom_frac = np.asarray([atom.coord for atom in struct], dtype=float) @ np.linalg.inv(actual_cell)
    site_frac = np.asarray([site.fractional for site in sites], dtype=float)
    # ASE's MIC routine accounts for the actual cell metric, including skew cells.
    deltas = atom_frac[:, None, :] - site_frac[None, :, :]
    cart = deltas.reshape(-1, 3) @ actual_cell
    _, distances = find_mic(cart, cell=actual_cell, pbc=True)
    distances = np.asarray(distances).reshape(len(struct), len(sites))

    # Coincident atoms cannot be assigned to distinct crystallographic sites,
    # even if a deliberately large site tolerance would permit that assignment.
    duplicate_pairs = []
    atom_cart = atom_frac @ actual_cell
    for first in range(len(struct)):
        if first + 1 == len(struct):
            continue
        pair_vectors = atom_cart[first + 1:] - atom_cart[first]
        _, pair_distances = find_mic(pair_vectors, cell=actual_cell, pbc=True)
        for offset in np.flatnonzero(np.asarray(pair_distances) <= 1e-6):
            duplicate_pairs.append({
                "atom_indices": [first, first + 1 + int(offset)],
                "distance_angstrom": float(pair_distances[offset]),
            })
    if duplicate_pairs:
        report["status"] = "duplicate_coordinates"
        report["duplicate_atom_pairs"] = duplicate_pairs
        report["warnings"].append("Periodic duplicate atom coordinates are present; no unique SOF was reported.")
        return report

    for atom_index, row in enumerate(distances):
        nearest_distance = float(np.min(row))
        if nearest_distance > distance_tolerance:
            report["unmatched_atoms"].append({"atom_index": atom_index, "nearest_distance_angstrom": nearest_distance})

    for site_index, column in enumerate(distances.T):
        ordered = np.sort(column)
        if ordered[0] > distance_tolerance:
            report["unmatched_sites"].append({"site_index": site_index, "site_id": sites[site_index].site_id,
                                              "nearest_distance_angstrom": float(ordered[0])})

    if report["unmatched_atoms"] or report["unmatched_sites"]:
        report["status"] = "unmatched_sites"
        report["warnings"].append("Some atoms or template sites exceed the distance tolerance; no unique SOF was reported.")
        return report
    allowed_costs = np.where(distances <= distance_tolerance, distances, np.inf)
    try:
        atom_rows, site_cols = linear_sum_assignment(allowed_costs)
    except ValueError:
        report["status"] = "unmatched_sites"
        partial = maximum_bipartite_matching(csr_matrix(np.isfinite(allowed_costs)), perm_type="column")
        report["unmatched_atoms"] = [int(i) for i in np.flatnonzero(partial < 0)]
        used_sites = set(int(i) for i in partial if i >= 0)
        report["unmatched_sites"] = [
            {"site_index": i, "site_id": sites[i].site_id}
            for i in range(len(sites)) if i not in used_sites
        ]
        report["warnings"].append("No one-to-one mapping satisfies the distance tolerance; no unique SOF was reported.")
        return report
    assigned = np.full(len(struct), -1, dtype=int)
    assigned[atom_rows] = site_cols
    assigned_distances = distances[atom_rows, site_cols]
    if np.max(assigned_distances, initial=0.0) > distance_tolerance:
        report["status"] = "unmatched_sites"
        report["warnings"].append("No one-to-one mapping satisfies the distance tolerance; no unique SOF was reported.")
        return report

    best_cost = float(np.sum(assigned_distances))
    for atom_index, selected_site in enumerate(assigned):
        candidates = np.flatnonzero(np.isfinite(allowed_costs[atom_index]))
        if len(candidates) <= 1:
            continue
        alternative_costs = allowed_costs.copy()
        alternative_costs[atom_index, selected_site] = np.inf
        try:
            alt_rows, alt_cols = linear_sum_assignment(alternative_costs)
        except ValueError:
            continue
        alt_assignment = np.full(len(struct), -1, dtype=int)
        alt_assignment[alt_rows] = alt_cols
        alt_cost = float(np.sum(distances[alt_rows, alt_cols]))
        cost_gap = max(0.0, alt_cost - best_cost) / len(struct)
        if cost_gap <= ambiguity_tolerance:
            differing_atoms = np.flatnonzero(alt_assignment != assigned)
            report["ambiguous_atoms"] = [
                {
                    "atom_index": int(index),
                    "selected_site_id": sites[int(assigned[index])].site_id,
                    "selected_translation": list(sites[int(assigned[index])].translation),
                    "alternative_site_id": sites[int(alt_assignment[index])].site_id,
                    "alternative_translation": list(sites[int(alt_assignment[index])].translation),
                }
                for index in differing_atoms
            ]
            report["ambiguity"] = {
                "best_total_distance_angstrom": best_cost,
                "alternative_total_distance_angstrom": alt_cost,
                "difference_per_atom_angstrom": cost_gap,
                "tolerance_per_atom_angstrom": ambiguity_tolerance,
            }
            report["status"] = "ambiguous_mapping"
            report["warnings"].append(
                "Two complete mappings satisfy the distance and ambiguity tolerances. Check the template origin or the listed atom-site candidates."
            )
            return report

    by_group: dict[str, Counter[str]] = defaultdict(Counter)
    group_sizes: Counter[str] = Counter()
    atom_mapping = []
    for atom_index, site_index in enumerate(assigned):
        site = sites[int(site_index)]
        atom = struct[atom_index]
        by_group[site.group][atom.symbol] += 1
        group_sizes[site.group] += 1
        atom_mapping.append({
            "atom_index": atom_index,
            "symbol": atom.symbol,
            "site_id": site.site_id,
            "group": site.group,
            "translation": list(site.translation),
            "tdb_sublattice": site.tdb_sublattice,
            "distance_angstrom": float(distances[atom_index, site_index]),
        })

    for group, counts in by_group.items():
        total = group_sizes[group]
        symbols = sorted(counts)
        group_report: dict[str, Any] = {
            "site_count": total,
            "counts": {symbol: counts[symbol] for symbol in symbols},
            "fractions": {symbol: counts[symbol] / total for symbol in symbols},
        }
        if target is not None and group in target:
            expected = target[group]
            elements = sorted(set(expected) | set(counts))
            group_report["target_difference"] = {
                element: counts[element] / total - float(expected.get(element, 0.0))
                for element in elements
            }
        report["groups"][group] = group_report

    report["matched_distance_angstrom"] = {
        "min": float(np.min(assigned_distances)),
        "mean": float(np.mean(assigned_distances)),
        "max": float(np.max(assigned_distances)),
        "rms": float(np.sqrt(np.mean(assigned_distances ** 2))),
    }
    report["atom_mapping"] = atom_mapping
    return report
