"""Periodic pair statistics and Warren-Cowley short-range order."""

from __future__ import annotations

from collections import Counter, defaultdict
from typing import Any

import numpy as np
from ase.neighborlist import primitive_neighbor_list
from src.modeling.base import Struct
from src.modeling.sof_infer import infer_sof
from src.modeling.site_geometry import SiteTemplate


def _validate_boundaries(nneigh: list[int] | tuple[int, ...]) -> tuple[int, ...]:
    values = tuple(nneigh)
    if len(values) < 2 or values[0] != 0:
        raise ValueError("--nneigh requires at least two cumulative boundaries and must start with 0")
    if any(isinstance(value, bool) or not isinstance(value, (int, np.integer)) for value in values):
        raise ValueError("--nneigh boundaries must be integers")
    if any(right <= left for left, right in zip(values, values[1:])):
        raise ValueError("--nneigh boundaries must be strictly increasing")
    return tuple(int(value) for value in values)


def _periodic_neighbor_lists(
    cell: np.ndarray,
    fractional_positions: np.ndarray,
    neighbors_per_center: int,
) -> list[list[tuple[int, tuple[int, int, int], float]]]:
    """Enumerate periodic image edges until every center has one extra neighbor."""
    cell = np.asarray(cell, dtype=float)
    frac = np.mod(np.asarray(fractional_positions, dtype=float), 1.0)
    if len(frac) == 0:
        raise ValueError("Cannot calculate periodic neighbors for an empty structure")
    if not np.all(np.isfinite(cell)) or abs(float(np.linalg.det(cell))) < 1e-10:
        raise ValueError("Structure cell must be finite and non-singular")
    cutoff = max(0.1, float(np.min(np.linalg.norm(cell, axis=1))) * 0.55)
    for _ in range(24):
        centers, neighbors, translations, distances = primitive_neighbor_list(
            "ijSd", [True, True, True], cell, frac, cutoff,
            self_interaction=True, use_scaled_positions=True,
        )
        edges_by_center: list[list[tuple[int, tuple[int, int, int], float]]] = [
            [] for _ in range(len(frac))
        ]
        for center, neighbor, shift, distance in zip(centers, neighbors, translations, distances):
            shift_tuple = tuple(int(value) for value in shift)
            if int(center) == int(neighbor) and shift_tuple == (0, 0, 0):
                continue
            edges_by_center[int(center)].append((int(neighbor), shift_tuple, float(distance)))
        if min(map(len, edges_by_center)) >= neighbors_per_center:
            for edges in edges_by_center:
                edges.sort(key=lambda edge: (edge[2], edge[0], edge[1]))
            return edges_by_center
        cutoff *= 1.6
    counts = [len(edges) for edges in edges_by_center]
    raise ValueError(
        f"Could not obtain {neighbors_per_center} neighbors per center after expanding the periodic cutoff; "
        f"current minimum capacity is {min(counts)}"
    )


def calculate_sro(
    struct: Struct,
    nneigh: list[int] | tuple[int, ...],
    *,
    template: SiteTemplate | None = None,
    distance_tolerance: float = 0.35,
    cell_tolerance: float = 0.05,
    ambiguity_tolerance: float = 0.01,
    distance_tie_tolerance: float = 1e-5,
) -> dict[str, Any]:
    """Calculate cumulative-shell Warren-Cowley alpha and directed pair counts.

    The alpha reference is the whole-cell elemental concentration. Pair edges
    include distinct periodic images and are directed from each center atom.
    """
    try:
        boundaries = _validate_boundaries(nneigh)
    except ValueError as exc:
        return {
            "schema": "poscarkit.sro/v1", "status": "invalid_shell_boundaries",
            "warnings": [str(exc)],
        }
    if len(struct) == 0:
        return {"schema": "poscarkit.sro/v1", "status": "empty_structure", "warnings": ["Cannot calculate SRO for an empty structure"]}
    if not np.isfinite([distance_tie_tolerance]).all() or distance_tie_tolerance < 0:
        raise ValueError("distance tie tolerance must be a finite nonnegative number in angstrom")
    mapping = None
    shell_geometry_source = (
        "template_ideal_expanded_lattice_and_sites" if template is not None
        else "input_structure_actual_geometry"
    )
    if struct.is_direct:
        input_fractional = np.asarray([atom.coord for atom in struct], dtype=float)
    else:
        input_fractional = np.asarray([atom.coord for atom in struct], dtype=float) @ np.linalg.inv(struct.cell)
    symbols = [atom.symbol for atom in struct]
    site_metadata = None
    neighbor_cell = np.asarray(struct.cell, dtype=float)
    neighbor_positions = np.mod(input_fractional, 1.0)
    if template is not None:
        mapping = infer_sof(
            struct, template, distance_tolerance=distance_tolerance,
            cell_tolerance=cell_tolerance, ambiguity_tolerance=ambiguity_tolerance,
        )
        if mapping["status"] != "ok":
            return {
                "schema": "poscarkit.sro/v1", "status": "template_mapping_failed",
                "shell_geometry_source": shell_geometry_source,
                "cumulative_neighbor_boundaries": list(boundaries),
                "mapping": mapping, "warnings": [
                    f"Template mapping failed with status {mapping['status']}; SRO was not calculated."
                ],
            }
        # Transfer each input atom's species to its stable template site, then
        # build all shells on the ideal expanded template graph.
        expanded_sites = template.expand_sites()
        site_index = {
            (site.site_id, site.translation): index
            for index, site in enumerate(expanded_sites)
        }
        symbols = [""] * len(expanded_sites)
        site_metadata = [None] * len(expanded_sites)
        for atom, record in zip(struct, mapping["atom_mapping"]):
            index = site_index[(record["site_id"], tuple(record["translation"]))]
            symbols[index] = atom.symbol
            site_metadata[index] = {
                "site_id": record["site_id"], "translation": record["translation"],
                "group": record["group"], "tdb_sublattice": record["tdb_sublattice"],
                "input_atom_index": record["atom_index"],
            }
        neighbor_cell = template.expanded_lattice
        neighbor_positions = np.asarray([site.fractional for site in expanded_sites], dtype=float)

    elements = sorted(set(symbols))
    concentrations = {element: symbols.count(element) / len(symbols) for element in elements}
    try:
        neighbor_lists = _periodic_neighbor_lists(neighbor_cell, neighbor_positions, boundaries[-1] + 1)
    except ValueError as exc:
        return {
            "schema": "poscarkit.sro/v1", "status": "invalid_neighbor_capacity",
            "shell_geometry_source": shell_geometry_source,
            "cumulative_neighbor_boundaries": list(boundaries), "warnings": [str(exc)],
        }
    for center, edges in enumerate(neighbor_lists):
        neighbor, _, distance = edges[0]
        if center != neighbor and distance <= 1e-8:
            return {
                "schema": "poscarkit.sro/v1", "status": "overlapping_atoms",
                "shell_geometry_source": shell_geometry_source,
                "cumulative_neighbor_boundaries": list(boundaries),
                "warnings": [f"Atoms {center} and {neighbor} overlap under periodic boundaries"],
            }
    widths = [right - left for left, right in zip(boundaries, boundaries[1:])]
    shell_distances: list[list[float]] = [[] for _ in widths]
    pair_counts: dict[int, Counter[tuple[str, str]]] = defaultdict(Counter)
    group_pair_counts: dict[int, Counter[tuple[str | None, str, str | None, str]]] = defaultdict(Counter)
    translation_counts: dict[int, Counter[tuple[int, int, int, str, str]]] = defaultdict(Counter)
    directed_edges = []
    image_self_hits = []
    boundary_diagnostics = []

    atom_meta = None
    if mapping is not None:
        atom_meta = site_metadata

    for center, edges in enumerate(neighbor_lists):
        if len(edges) < boundaries[-1]:
            raise ValueError(f"Only {len(edges)} periodic neighbors found for atom {center}; requested {boundaries[-1]}")
        for boundary in boundaries[1:]:
            lower = edges[boundary - 1][2]
            upper = edges[boundary][2] if boundary < len(edges) else np.inf
            if abs(upper - lower) <= distance_tie_tolerance:
                boundary_diagnostics.append({
                    "center_atom": center, "boundary": boundary,
                    "lower_distance_angstrom": lower,
                    "upper_distance_angstrom": upper,
                })
        for shell_index, (start, stop) in enumerate(zip(boundaries, boundaries[1:])):
            for neighbor, translation, distance in edges[start:stop]:
                if center == neighbor and translation != (0, 0, 0):
                    image_self_hits.append({
                        "center_atom": center, "image_translation": list(translation),
                        "distance_angstrom": distance, "shell": shell_index + 1,
                    })
                shell_distances[shell_index].append(distance)
                center_symbol = symbols[center]
                neighbor_symbol = symbols[neighbor]
                pair_counts[shell_index + 1][(center_symbol, neighbor_symbol)] += 1
                center_group = atom_meta[center]["group"] if atom_meta is not None else None
                neighbor_group = atom_meta[neighbor]["group"] if atom_meta is not None else None
                group_pair_counts[shell_index + 1][(center_group, center_symbol, neighbor_group, neighbor_symbol)] += 1
                translation_counts[shell_index + 1][(*translation, center_symbol, neighbor_symbol)] += 1
                directed_edges.append({
                    "shell": shell_index + 1,
                    "cumulative_neighbor_range": [start + 1, stop],
                    "center_index": center,
                    "neighbor_index": neighbor,
                    "center_atom_index": atom_meta[center]["input_atom_index"] if atom_meta is not None else center,
                    "neighbor_atom_index": atom_meta[neighbor]["input_atom_index"] if atom_meta is not None else neighbor,
                    "center_site_id": atom_meta[center]["site_id"] if atom_meta is not None else None,
                    "center_site_translation": atom_meta[center]["translation"] if atom_meta is not None else None,
                    "center_group": center_group,
                    "center_element": center_symbol,
                    "neighbor_site_id": atom_meta[neighbor]["site_id"] if atom_meta is not None else None,
                    "neighbor_site_translation": atom_meta[neighbor]["translation"] if atom_meta is not None else None,
                    "neighbor_group": neighbor_group,
                    "neighbor_element": neighbor_symbol,
                    "image_translation": list(translation),
                    "distance_angstrom": distance,
                    "directed": True,
                })

    if image_self_hits:
        return {
            "schema": "poscarkit.sro/v1", "status": "invalid_self_image",
            "shell_geometry_source": shell_geometry_source,
            "cumulative_neighbor_boundaries": list(boundaries),
            "warnings": [
                "A requested shell contains a nonzero periodic image of the same atom. Increase the supercell or reduce --nneigh."
            ],
            "self_image_edges": image_self_hits,
        }
    if boundary_diagnostics:
        return {
            "schema": "poscarkit.sro/v1", "status": "ambiguous_shell_boundary",
            "shell_geometry_source": shell_geometry_source,
            "cumulative_neighbor_boundaries": list(boundaries),
            "warnings": [
                "A requested cumulative neighbor boundary splits sites at an effectively tied distance. Choose a boundary after the complete distance shell."
            ],
            "boundary_ties": boundary_diagnostics,
        }

    shell_reports = []
    pair_records = []
    group_records = []
    for shell_index, (start, stop) in enumerate(zip(boundaries, boundaries[1:])):
        shell_number = shell_index + 1
        width = stop - start
        alpha_matrix: dict[str, dict[str, float | None]] = {}
        for center_element in elements:
            center_count = symbols.count(center_element)
            row: dict[str, float | None] = {}
            for neighbor_element in elements:
                count = pair_counts[shell_number][(center_element, neighbor_element)]
                denominator = center_count * width
                probability = count / denominator if denominator else None
                concentration = concentrations[neighbor_element]
                alpha = 1.0 - probability / concentration if probability is not None and concentration > 0 else None
                row[neighbor_element] = alpha
                pair_records.append({
                    "shell": shell_number, "cumulative_neighbor_range": [start + 1, stop],
                    "center_element": center_element, "neighbor_element": neighbor_element,
                    "pair_count": count, "center_edges": denominator,
                    "conditional_probability": probability,
                    "bulk_concentration": concentration, "alpha": alpha,
                    "pair_count_reference": "directed periodic-image edges",
                })
            alpha_matrix[center_element] = row
        shell_reports.append({
            "shell": shell_number,
            "cumulative_neighbor_range": [start + 1, stop],
            "neighbors_per_center": width,
            "distance_angstrom": {
                "min": float(np.min(shell_distances[shell_index])),
                "mean": float(np.mean(shell_distances[shell_index])),
                "max": float(np.max(shell_distances[shell_index])),
            },
            "alpha": alpha_matrix,
        })
        for (center_group, center_element, neighbor_group, neighbor_element), count in sorted(
            group_pair_counts[shell_number].items(), key=lambda item: tuple(str(x) for x in item[0])
        ):
            group_records.append({
                "shell": shell_number,
                "center_group": center_group, "center_element": center_element,
                "neighbor_group": neighbor_group, "neighbor_element": neighbor_element,
                "pair_count": count, "directed": True,
            })

    return {
        "schema": "poscarkit.sro/v1", "status": "ok",
        "definition": "alpha_ij = 1 - P(j|i) / c_j",
        "interpretation": {
            "alpha_lt_zero": "neighbor enrichment relative to whole-cell concentration",
            "alpha_gt_zero": "neighbor depletion relative to whole-cell concentration",
            "alpha_null": "no centers or zero whole-cell neighbor concentration",
        },
        "reference": "whole-cell elemental concentration; separate from finite-cell S/R references",
        "shell_geometry_source": shell_geometry_source,
        "shell_geometry_details": (
            "Ideal expanded lattice and expanded template sites; input species are projected through the M1a mapping."
            if template is not None else
            "Input structure lattice and coordinates wrapped into the unit cell before periodic image enumeration."
        ),
        "elements": elements, "concentrations": concentrations,
        "atom_count": len(struct), "cumulative_neighbor_boundaries": list(boundaries),
        "boundary_units": "neighbors per center; boundaries count directed periodic-image edges",
        "image_translation_convention": "neighbor_fractional + image_translation @ lattice - center_fractional",
        "distance_tie_tolerance_angstrom": distance_tie_tolerance,
        "mapping": mapping,
        "shells": shell_reports,
        "pair_counts": pair_records,
        "directed_edges": directed_edges,
        "group_pair_counts": group_records if mapping is not None else None,
        "periodic_translation_pair_counts": [
            {"shell": shell, "image_translation": list(key[:3]), "center_element": key[3],
             "neighbor_element": key[4], "pair_count": count}
            for shell, counts in sorted(translation_counts.items())
            for key, count in sorted(counts.items())
        ],
        "warnings": [],
    }
