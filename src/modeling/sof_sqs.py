"""SOF-constrained SQS generation and common finite-cell scoring."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations, product
import hashlib
import json
import math
import time
from typing import Any

import numpy as np
from ase.data import chemical_symbols
from ase.geometry import find_mic
from scipy.optimize import linprog, linear_sum_assignment
from src.utils.elements import canonicalize_element

from src.modeling.base import Atom, Struct
from src.modeling.site_geometry import SiteTemplate
from src.modeling.sro import _periodic_neighbor_lists, _validate_boundaries


def template_from_structure_info(
    structure_info: dict[str, Any], factors: tuple[int, int, int]
) -> tuple[SiteTemplate, dict[str, dict[str, float]]]:
    """Build a stable geometric template and SOF targets from modeling config."""
    if "cell" not in structure_info:
        raise ValueError("v2 modeling requires a phase config with a 'cell' entry")
    lattice = np.asarray(structure_info["cell"], dtype=float)
    if lattice.size == 3:
        lattice = np.diag(lattice.reshape(3))
    if lattice.shape != (3, 3):
        raise ValueError("phase config 'cell' must contain three lengths or a 3x3 matrix")

    sites = []
    targets: dict[str, dict[str, float]] = {}
    for group, data in structure_info.items():
        if group == "cell":
            continue
        if not isinstance(data, dict) or "atoms" not in data:
            raise ValueError(f"phase config group {group!r} requires an 'atoms' entry")
        default_element, coordinates = data["atoms"]
        coordinates = np.asarray(coordinates, dtype=float)
        if coordinates.ndim != 2 or coordinates.shape[1] != 3 or len(coordinates) == 0:
            raise ValueError(f"phase config group {group!r} atoms must contain 3D coordinates")
        for index, coordinate in enumerate(coordinates):
            sites.append({
                "site_id": f"{group}-{index + 1}",
                "fractional": np.mod(coordinate, 1.0).tolist(),
                "group": str(group),
            })
        raw_sofs = data.get("sofs") or {str(default_element): 1.0}
        targets[str(group)] = {
            canonicalize_element(str(element)): float(fraction)
            for element, fraction in raw_sofs.items()
        }

    template = SiteTemplate.from_dict({
        "schema": "poscarkit.site-template/v1",
        "lattice": lattice.tolist(),
        "sites": sites,
        "factors": [int(value) for value in factors],
        "origin": [0.0, 0.0, 0.0],
        "origin_convention": "Origin inherited from the configured unit-cell fractional coordinates",
    })
    return template, targets


def validate_template_targets(
    template: SiteTemplate,
    targets: dict[str, dict[str, float]],
    *,
    expected: SiteTemplate | None = None,
) -> tuple[list[str], list[str], np.ndarray]:
    """Validate 1-2 site groups and return ordered groups/elements/site labels."""
    if expected is not None:
        if not np.allclose(template.lattice, expected.lattice, atol=1e-7, rtol=0):
            raise ValueError("--template lattice does not match the phase config cell")
        expected_rows = sorted((site.group, tuple(np.round(site.fractional, 10))) for site in expected.sites)
        actual_rows = sorted((site.group, tuple(np.round(site.fractional, 10))) for site in template.sites)
        if actual_rows != expected_rows:
            raise ValueError("--template site groups or primitive coordinates do not match the phase config")
        if tuple(template.factors) != tuple(expected.factors):
            raise ValueError("--template factors do not match --factors")
    groups = list(dict.fromkeys(site.group for site in template.sites))
    if len(groups) not in (1, 2):
        raise ValueError(f"SOF-SQS-v2 supports one or two site groups; template has {len(groups)}")
    if set(groups) != set(targets):
        raise ValueError(
            "SOF groups must match template groups; "
            f"template={groups}, SOF={sorted(targets)}"
        )
    coordinates = np.asarray([site.fractional for site in template.sites], dtype=float)
    if len(coordinates) > 1:
        delta = (coordinates[:, None, :] - coordinates[None, :, :]).reshape(-1, 3) @ np.asarray(template.lattice)
        _, distances = find_mic(delta, cell=np.asarray(template.lattice), pbc=True)
        distances = np.asarray(distances).reshape(len(coordinates), len(coordinates))
        np.fill_diagonal(distances, np.inf)
        first, second = np.unravel_index(np.argmin(distances), distances.shape)
        if distances[first, second] <= 1e-6:
            raise ValueError(
                f"template sites {template.sites[first].site_id!r} and {template.sites[second].site_id!r} "
                "occupy the same periodic position and cannot be mapped by geometry"
            )
    for group, fractions in targets.items():
        values = np.asarray(list(fractions.values()), dtype=float)
        if not fractions or not np.all(np.isfinite(values)) or np.any(values < 0):
            raise ValueError(f"SOFs for group {group!r} must be finite, nonnegative, and nonempty")
        if not np.isclose(values.sum(), 1.0, atol=1e-6):
            raise ValueError(f"SOFs for group {group!r} sum to {values.sum():.8g}, expected 1")
    elements = sorted({element for fractions in targets.values() for element, fraction in fractions.items() if fraction > 0})
    if not 2 <= len(elements) <= 7:
        raise ValueError(f"SOF-SQS-v2 supports 2-7 occupied elements; received {len(elements)}")
    group_indices = {group: index for index, group in enumerate(groups)}
    labels = np.asarray([group_indices[site.group] for site in template.expand_sites()], dtype=int)
    return groups, elements, labels


def _largest_remainder(raw: np.ndarray, total: int) -> np.ndarray:
    values = np.floor(raw).astype(int)
    residual = int(total - values.sum())
    order = sorted(range(len(raw)), key=lambda index: (-(raw[index] - values[index]), index))
    for index in order[:residual]:
        values[index] += 1
    return values


def _joint_rounding(raw, capacities, allowed):
    """Enumerate supported floor/ceil assignments (at most 35² for two groups)."""
    choices = []
    for row, capacity, support in zip(raw, capacities, allowed, strict=True):
        lower = np.floor(row).astype(int)
        residual = int(capacity - lower.sum())
        options = []
        for selected in combinations(np.flatnonzero(support & (row > lower)), residual):
            counts = lower.copy()
            counts[list(selected)] += 1
            options.append(counts)
        if not options:
            raise ValueError("No supported rounding meets the group capacity")
        choices.append(options)

    def objective(rows):
        deviation = np.asarray(rows) - raw
        loss = np.square(deviation).sum() + np.square(deviation.sum(axis=0)).sum()
        return float(loss), tuple(-value for row in rows for value in row)

    return np.asarray(min(product(*choices), key=objective))


def integerize_targets(
    groups: list[str],
    elements: list[str],
    group_labels: np.ndarray,
    targets: dict[str, dict[str, float]],
    strict_total_counts: dict[str, int] | None = None,
    factors: tuple[int, int, int] | None = None,
) -> dict[str, Any]:
    """Round supported occupancies jointly, using fixed-margin flow for strict totals."""
    group_count = len(groups)
    element_count = len(elements)
    capacities = np.bincount(group_labels, minlength=group_count)
    raw = np.zeros((group_count, element_count), dtype=float)
    allowed = np.zeros((group_count, element_count), dtype=bool)
    for group_index, group in enumerate(groups):
        for element_index, element in enumerate(elements):
            fraction = targets[group].get(element, 0.0)
            raw[group_index, element_index] = fraction * capacities[group_index]
            allowed[group_index, element_index] = fraction > 0

    raw_total = raw.sum(axis=0)
    if strict_total_counts is not None:
        extra = sorted(set(strict_total_counts) - set(elements))
        if extra:
            raise ValueError(f"strict total counts include elements not present in SOFs: {extra}")
        for element, count in strict_total_counts.items():
            if isinstance(count, (bool, np.bool_)) or not isinstance(count, (int, np.integer)):
                raise ValueError(f"strict total count for {element} must be an integer, received {count!r}")
        requested_total = np.asarray([strict_total_counts.get(element, 0) for element in elements], dtype=int)
    else:
        allocation = _joint_rounding(raw, capacities, allowed)
        requested_total = allocation.sum(axis=0)
    if np.any(requested_total < 0) or requested_total.sum() != capacities.sum():
        raise ValueError(
            f"strict total counts must be nonnegative and sum to {int(capacities.sum())}; "
            f"received {dict(zip(elements, requested_total.tolist(), strict=True))}"
        )
    if strict_total_counts is not None:
        allocation = _strict_allocation(groups, elements, raw, capacities, allowed, requested_total, factors)
    if not np.array_equal(allocation.sum(axis=1), capacities) or not np.array_equal(allocation.sum(axis=0), requested_total):
        raise RuntimeError("Integer SOF rounding did not preserve the requested margins")
    return {
        "counts": allocation,
        "capacities": capacities,
        "raw_group_counts": raw,
        "raw_total_counts": raw_total,
        "requested_total_counts": requested_total,
        "total_count_delta": requested_total - _largest_remainder(raw_total, int(capacities.sum())),
        "strict_total_counts": strict_total_counts is not None,
    }


def _strict_allocation(groups, elements, raw, capacities, allowed, requested_total, factors):
    group_count, element_count = raw.shape
    raw_total = raw.sum(axis=0)
    variables: list[tuple[int, int, int]] = []
    costs: list[float] = []
    for group_index in range(group_count):
        for element_index in range(element_count):
            if not allowed[group_index, element_index]:
                continue
            for ordinal in range(1, int(capacities[group_index]) + 1):
                variables.append((group_index, element_index, ordinal))
                costs.append(float((ordinal - raw[group_index, element_index]) ** 2 -
                                   (ordinal - 1 - raw[group_index, element_index]) ** 2))
    rows = group_count + element_count
    matrix = np.zeros((rows, len(variables)), dtype=float)
    for column, (group_index, element_index, _) in enumerate(variables):
        matrix[group_index, column] = 1.0
        matrix[group_count + element_index, column] = 1.0
    rhs = np.concatenate((capacities, requested_total)).astype(float)
    result = linprog(
        np.asarray(costs), A_eq=matrix, b_eq=rhs,
        bounds=(0.0, 1.0), method="highs",
    )
    if not result.success:
        rounded_raw = _largest_remainder(raw_total, int(capacities.sum()))
        feasibility = []
        for element_index, element in enumerate(elements):
            max_allowed = int(capacities[allowed[:, element_index]].sum())
            feasibility.append({
                "element": element,
                "requested": int(requested_total[element_index]),
                "raw_target": float(raw_total[element_index]),
                "balanced_integer_target": int(rounded_raw[element_index]),
                "requested_minus_balanced": int(requested_total[element_index] - rounded_raw[element_index]),
                "maximum_sites_allowed_by_SOFS": max_allowed,
                "excess_over_maximum": max(0, int(requested_total[element_index]) - max_allowed),
            })
        suggested_factors = tuple(2 * int(value) for value in factors) if factors is not None else None
        raise ValueError(
            "Requested integer SOF counts are infeasible under group capacities and allowed species. "
            f"Count residuals={json.dumps(feasibility, sort_keys=True)}; "
            f"group capacities={dict(zip(groups, capacities.tolist(), strict=True))}. "
            "Use a compatible --strict-total-counts composition or increase the supercell factors "
            f"(a useful first check is --factors {suggested_factors[0]} {suggested_factors[1]} {suggested_factors[2]})."
            if suggested_factors is not None else
            "Requested integer SOF counts are infeasible under group capacities and allowed species. "
            f"Count residuals={json.dumps(feasibility, sort_keys=True)}; "
            f"group capacities={dict(zip(groups, capacities.tolist(), strict=True))}. "
            "Use a compatible --strict-total-counts composition or increase the supercell factors."
        )
    allocation = np.zeros_like(raw, dtype=int)
    for value, (group_index, element_index, _) in zip(result.x, variables, strict=True):
        allocation[group_index, element_index] += int(round(value))
    return allocation


@dataclass
class PairGraph:
    boundaries: tuple[int, ...]
    centers: np.ndarray
    ends: np.ndarray
    shell_ids: np.ndarray
    translations: np.ndarray
    distances: np.ndarray


def build_pair_graph(template: SiteTemplate, boundaries: list[int] | tuple[int, ...], tie_tolerance: float = 1e-5) -> PairGraph:
    """Build the common periodic directed graph used by SRO and SQS scoring."""
    values = _validate_boundaries(boundaries)
    sites = template.expand_sites()
    cell = template.expanded_lattice
    positions = np.asarray([site.fractional for site in sites], dtype=float)
    neighbors = _periodic_neighbor_lists(cell, positions, values[-1] + 1)
    centers: list[int] = []
    ends: list[int] = []
    shells: list[int] = []
    translations: list[tuple[int, int, int]] = []
    distances: list[float] = []
    for center, edges in enumerate(neighbors):
        for boundary in values[1:]:
            if boundary < len(edges) and abs(edges[boundary][2] - edges[boundary - 1][2]) <= tie_tolerance:
                raise ValueError(
                    f"--nneigh boundary {boundary} splits equal-distance neighbors at site {center}; "
                    "choose a complete distance shell"
                )
        for rank, (end, translation, distance) in enumerate(edges[:values[-1]]):
            if center == end and translation != (0, 0, 0):
                raise ValueError(
                    f"requested --nneigh includes a nonzero periodic image of the same site "
                    f"(site {center}, image {translation}); enlarge the supercell or reduce shell boundaries"
                )
            shell = int(np.searchsorted(values[1:], rank, side="right"))
            centers.append(center)
            ends.append(end)
            shells.append(shell)
            translations.append(translation)
            distances.append(distance)
    return PairGraph(
        boundaries=values,
        centers=np.asarray(centers, dtype=int),
        ends=np.asarray(ends, dtype=int),
        shell_ids=np.asarray(shells, dtype=int),
        translations=np.asarray(translations, dtype=int),
        distances=np.asarray(distances, dtype=float),
    )


class PairStatistics:
    def __init__(
        self,
        graph: PairGraph,
        group_labels: np.ndarray,
        counts: np.ndarray,
        group_names: list[str],
    ):
        self.graph = graph
        self.group_labels = np.asarray(group_labels, dtype=int)
        self.counts = np.asarray(counts, dtype=int)
        self.groups, self.elements = self.counts.shape
        self.group_names = group_names
        self.shells = len(graph.boundaries) - 1
        self.element_counts = self.counts.sum(axis=0)
        self.edge_blocks = np.zeros((self.shells, self.groups, self.groups), dtype=int)
        np.add.at(
            self.edge_blocks,
            (graph.shell_ids, self.group_labels[graph.centers], self.group_labels[graph.ends]),
            1,
        )
        self.active_blocks = self.edge_blocks > 0
        self.reference_s = np.zeros((self.groups, self.groups, self.elements, self.elements), dtype=float)
        for first in range(self.groups):
            n_first = int(self.counts[first].sum())
            for second in range(self.groups):
                n_second = int(self.counts[second].sum())
                if first == second:
                    if n_first > 1:
                        self.reference_s[first, second] = (
                            np.outer(self.counts[first], self.counts[first]) - np.diag(self.counts[first])
                        ) / (n_first * (n_first - 1))
                else:
                    self.reference_s[first, second] = np.outer(
                        self.counts[first] / n_first, self.counts[second] / n_second
                    )
        total = int(self.element_counts.sum())
        self.reference_r = (
            np.outer(self.element_counts, self.element_counts) - np.diag(self.element_counts)
        ) / (total * (total - 1))
        self.code_blocks = (
            graph.shell_ids * self.groups * self.groups
            + self.group_labels[graph.centers] * self.groups
            + self.group_labels[graph.ends]
        )
        self.code_base = self.code_blocks * self.elements * self.elements

    def pair_probabilities(self, occupation: np.ndarray) -> np.ndarray:
        codes = self.code_base + occupation[self.graph.centers] * self.elements + occupation[self.graph.ends]
        histogram = np.bincount(
            codes, minlength=self.shells * self.groups * self.groups * self.elements * self.elements
        ).reshape(self.shells, self.groups, self.groups, self.elements, self.elements)
        return histogram / np.maximum(self.edge_blocks[..., None, None], 1)

    @staticmethod
    def _rms(values: np.ndarray) -> float | None:
        if values.size == 0:
            return None
        return float(np.sqrt(np.mean(values ** 2)) * 100.0)

    def loss(self, occupation: np.ndarray) -> float:
        pair = self.pair_probabilities(occupation)
        target = np.broadcast_to(self.reference_s, pair.shape)
        mask = np.broadcast_to(self.active_blocks[..., None, None], pair.shape)
        return float(np.mean((pair[mask] - target[mask]) ** 2))

    def report(self, occupation: np.ndarray) -> dict[str, Any]:
        pair = self.pair_probabilities(occupation)
        s_target = np.broadcast_to(self.reference_s, pair.shape)
        r_target = np.broadcast_to(self.reference_r, pair.shape)
        block_mask = np.broadcast_to(self.active_blocks[..., None, None], pair.shape)
        within_mask = np.zeros_like(self.active_blocks)
        cross_mask = np.zeros_like(self.active_blocks)
        for first in range(self.groups):
            for second in range(self.groups):
                if first == second:
                    within_mask[:, first, second] = self.active_blocks[:, first, second]
                else:
                    cross_mask[:, first, second] = self.active_blocks[:, first, second]
        within_full = np.broadcast_to(within_mask[..., None, None], pair.shape)
        cross_full = np.broadcast_to(cross_mask[..., None, None], pair.shape)

        shell_rows = []
        overall_s = []
        overall_r = []
        for shell in range(self.shells):
            weights = self.edge_blocks[shell]
            total_edges = int(weights.sum())
            if total_edges:
                measured = np.einsum("gh,ghij->ij", weights, pair[shell]) / total_edges
                target_s = np.einsum("gh,ghij->ij", weights, self.reference_s) / total_edges
                overall_s.append(measured - target_s)
                overall_r.append(measured - self.reference_r)
            else:
                measured = np.zeros((self.elements, self.elements))
                overall_s.append(np.zeros_like(measured))
                overall_r.append(np.zeros_like(measured))
            group_pairs = []
            for first in range(self.groups):
                for second in range(self.groups):
                    group_pairs.append({
                        "center_group": self.group_names[first],
                        "neighbor_group": self.group_names[second],
                        "directed_edges": int(weights[first, second]),
                        "pair_frequency": pair[shell, first, second].tolist(),
                        "reference_S": self.reference_s[first, second].tolist(),
                        "reference_R": self.reference_r.tolist(),
                    })
            shell_rows.append({
                "shell": shell + 1,
                "cumulative_neighbor_range": [self.graph.boundaries[shell] + 1, self.graph.boundaries[shell + 1]],
                "directed_edges": total_edges,
                "pair_frequency_overall": measured.tolist(),
                "group_pair_frequencies": group_pairs,
            })
        return {
            "pair_to_S_pp": self._rms(np.concatenate([row.reshape(-1) for row in overall_s])),
            "pair_to_R_pp": self._rms(np.concatenate([row.reshape(-1) for row in overall_r])),
            "group_pair_to_S_pp": self._rms((pair - s_target)[block_mask]),
            "group_pair_to_R_pp": self._rms((pair - r_target)[block_mask]),
            "within_group_pair_to_S_pp": self._rms((pair - s_target)[within_full]),
            "within_group_pair_to_R_pp": self._rms((pair - r_target)[within_full]),
            "cross_group_pair_to_S_pp": self._rms((pair - s_target)[cross_full]),
            "cross_group_pair_to_R_pp": self._rms((pair - r_target)[cross_full]),
            "pair_statistics": shell_rows,
        }


def _random_occupation(counts: np.ndarray, labels: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    occupation = np.empty(len(labels), dtype=int)
    for group, row in enumerate(counts):
        indices = np.flatnonzero(labels == group)
        species = np.repeat(np.arange(len(row)), row)
        occupation[indices] = rng.permutation(species)
    return occupation


def optimize_sof_sqs_v2(
    stats: PairStatistics,
    counts: np.ndarray,
    labels: np.ndarray,
    *,
    seed: int,
    iterations: int,
) -> tuple[np.ndarray, dict[str, Any]]:
    rng = np.random.default_rng(seed)
    state = _random_occupation(counts, labels, rng)
    initial = state.copy()
    current_loss = stats.loss(state)
    evaluations = 1
    best_loss = current_loss
    best = state.copy()
    movable = [
        np.flatnonzero(labels == group)
        for group, row in enumerate(counts)
        if np.count_nonzero(row) > 1
    ]
    proposals = 0
    start = time.perf_counter()
    if movable:
        temperatures = np.geomspace(3e-4, 1e-8, max(1, iterations))
        for temperature in temperatures:
            group_sites = movable[int(rng.integers(len(movable)))]
            first, second = rng.choice(group_sites, size=2, replace=False)
            proposals += 1
            if state[first] == state[second]:
                continue
            state[first], state[second] = state[second], state[first]
            candidate_loss = stats.loss(state)
            evaluations += 1
            if candidate_loss <= current_loss or rng.random() < math.exp((current_loss - candidate_loss) / temperature):
                current_loss = candidate_loss
                if candidate_loss < best_loss:
                    best_loss = candidate_loss
                    best = state.copy()
            else:
                state[first], state[second] = state[second], state[first]
    elapsed = time.perf_counter() - start
    if not movable:
        best = initial
    return best, {
        "proposal_count": proposals,
        "objective_evaluation_count": evaluations,
        "best_objective": float(best_loss),
        "elapsed_s": elapsed,
    }


def _normal_sqs_occupation(
    template: SiteTemplate,
    elements: list[str],
    total_counts: np.ndarray,
    *,
    iterations: int,
) -> tuple[np.ndarray, dict[str, Any]]:
    start = time.perf_counter()
    try:
        from sqsgenerator import StructureFormat, optimize, parse_config
        from sqsgenerator.core import SqsConfiguration
    except ImportError as exc:  # pragma: no cover - required package in base install
        raise RuntimeError("ordinary SQS generation requires the installed sqsgenerator backend") from exc

    config = {
        "iterations": int(iterations),
        "thread_config": 1,
        "sublattice_mode": "split",
        "structure": {
            "lattice": [list(row) for row in template.lattice],
            "coords": [
                np.mod(
                    np.asarray(site.fractional, dtype=float)
                    + np.asarray(template.factors, dtype=float) * np.asarray(template.origin, dtype=float),
                    1.0,
                ).tolist()
                for site in template.sites
            ],
            "species": [elements[0]] * len(template.sites),
            "supercell": list(template.factors),
        },
        "composition": [{"sites": elements[0], **{
            element: int(count) for element, count in zip(elements, total_counts, strict=True) if count
        }}],
    }
    parsed = parse_config(config)
    if not isinstance(parsed, SqsConfiguration):
        raise ValueError(f"sqsgenerator rejected ordinary SQS input: {parsed}")
    pack = optimize(parsed)
    if len(pack) < 1:
        raise RuntimeError("sqsgenerator returned no ordinary SQS configuration")
    best = pack.best().structure()
    record = json.loads(best.dump(StructureFormat.json_sqsgen))
    raw_species = record.get("species", record.get("symbols"))
    raw_coords = record.get("frac_coords", record.get("coords"))
    if raw_species is None or raw_coords is None:
        raise RuntimeError("sqsgenerator JSON output is missing species or fractional coordinates")
    species = [chemical_symbols[int(value)] if isinstance(value, (int, np.integer)) else str(value)
               for value in raw_species]
    coords = np.asarray(raw_coords, dtype=float)
    sites = template.expand_sites()
    expected_coords = np.asarray([site.fractional for site in sites], dtype=float)
    if len(coords) != len(sites) or len(species) != len(sites):
        raise RuntimeError("sqsgenerator ordinary SQS output has a different site count from the template")
    cart_delta = (coords[:, None, :] - expected_coords[None, :, :]).reshape(-1, 3) @ template.expanded_lattice
    _, distances = find_mic(cart_delta, cell=template.expanded_lattice, pbc=True)
    distances = np.asarray(distances).reshape(len(coords), len(sites))
    rows, columns = linear_sum_assignment(distances)
    if len(rows) != len(sites) or np.max(distances[rows, columns], initial=0.0) > 1e-5:
        raise RuntimeError("sqsgenerator ordinary SQS coordinates cannot be mapped to the common site template")
    occupation = np.empty(len(sites), dtype=int)
    element_index = {element: index for index, element in enumerate(elements)}
    for row, column in zip(rows, columns, strict=True):
        if species[row] not in element_index:
            raise RuntimeError(f"sqsgenerator returned unexpected species {species[row]!r}")
        occupation[column] = element_index[species[row]]
    return occupation, {
        "proposal_count": None,
        "objective_evaluation_count": None,
        "backend_iteration_limit": int(iterations),
        "elapsed_s": time.perf_counter() - start,
        "rng_seed_controlled": False,
    }


def _symmetry_permutations(template: SiteTemplate, labels: np.ndarray) -> list[np.ndarray]:
    """Return site permutations from space-group operations preserving site groups."""
    try:
        import spglib
    except ImportError as exc:  # pragma: no cover - requires an incomplete installation
        raise RuntimeError(
            "Geometry symmetry deduplication requires spglib. Install POSCARKIT with its dependencies (`pip install -e .`)."
        ) from exc
    sites = template.expand_sites()
    positions = np.asarray([site.fractional for site in sites], dtype=float)
    cell = template.expanded_lattice
    symmetry = spglib.get_symmetry(
        (cell, positions, labels + 1),
        symprec=1e-5,
        angle_tolerance=-1.0,
    )
    operations = [] if symmetry is None else list(zip(symmetry["rotations"], symmetry["translations"], strict=True))
    if not operations:
        operations = [(np.eye(3, dtype=int), np.zeros(3))]
    permutations: dict[tuple[int, ...], np.ndarray] = {}
    for rotation, translation in operations:
        transformed = positions @ np.asarray(rotation, dtype=int).T + np.asarray(translation, dtype=float)
        delta = (transformed[:, None, :] - positions[None, :, :]).reshape(-1, 3) @ cell
        _, distances = find_mic(delta, cell=cell, pbc=True)
        distances = np.asarray(distances).reshape(len(sites), len(sites))
        rows, columns = linear_sum_assignment(distances)
        if len(rows) != len(sites) or np.max(distances[rows, columns], initial=0.0) > 1e-5:
            continue
        permutation = np.empty(len(sites), dtype=int)
        permutation[rows] = columns
        if not np.array_equal(labels, labels[permutation]):
            continue
        permutations[tuple(permutation.tolist())] = permutation
    identity = np.arange(len(sites), dtype=int)
    permutations.setdefault(tuple(identity.tolist()), identity)
    return list(permutations.values())


def _occupancy_digest(occupation: np.ndarray, elements: list[str]) -> str:
    payload = "\n".join(elements[index] for index in occupation).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def generate_comparison(
    template: SiteTemplate,
    targets: dict[str, dict[str, float]],
    *,
    boundaries: list[int] | tuple[int, ...],
    iterations: int,
    seeds: list[int],
    strict_total_counts: dict[str, int] | None = None,
    include_controls: bool = False,
) -> dict[str, Any]:
    """Generate ordinary SQS, SOF-shuffle, and SOF-SQS-v2 runs and score them."""
    if iterations <= 0:
        raise ValueError("SQS iteration budget must be positive")
    if len(set(seeds)) != len(seeds):
        raise ValueError("SQS seeds must be unique so each requested structure has a distinct output file")
    groups, elements, labels = validate_template_targets(template, targets)
    integerized = integerize_targets(
        groups, elements, labels, targets, strict_total_counts, factors=template.factors
    )
    counts = integerized["counts"]
    graph = build_pair_graph(template, boundaries)
    stats = PairStatistics(graph, labels, counts, groups)
    symmetry_permutations = _symmetry_permutations(template, labels)
    runs = []
    structures = []
    for repeat, seed in enumerate(seeds, start=1):
        if seed < 0:
            raise ValueError("SQS seeds must be nonnegative integers")
        methods = []
        if include_controls:
            normal, normal_budget = _normal_sqs_occupation(
                template, elements, counts.sum(axis=0), iterations=iterations,
            )
            methods.append(("normal-sqs", repeat, None, normal, normal_budget))
            shuffle_rng = np.random.default_rng(seed)
            shuffle = _random_occupation(counts, labels, shuffle_rng)
            methods.append(("sof-shuffle", repeat, seed, shuffle, {
                "proposal_count": 0, "objective_evaluation_count": 1,
                "elapsed_s": 0.0, "rng_seed_controlled": True,
            }))
        optimized, optimizer_budget = optimize_sof_sqs_v2(
            stats, counts, labels, seed=seed, iterations=iterations,
        )
        methods.append(("sof-sqs-v2", repeat, seed, optimized, optimizer_budget))
        for method, method_repeat, method_seed, occupation, budget in methods:
            measured = np.zeros_like(counts)
            np.add.at(measured, (labels, occupation), 1)
            if not np.array_equal(measured.sum(axis=0), counts.sum(axis=0)):
                raise RuntimeError(f"{method} did not preserve the frozen whole-cell composition")
            if method in {"sof-shuffle", "sof-sqs-v2"} and not np.array_equal(measured, counts):
                raise RuntimeError(f"{method} did not preserve the frozen per-group integer counts")
            record = {
                "method": method,
                "repeat": method_repeat,
                "seed": method_seed,
                "counts_by_group": measured.tolist(),
                "overall_counts": measured.sum(axis=0).tolist(),
                "budget": budget,
                "configuration_sha256": _occupancy_digest(occupation, elements),
                "symmetry_class_sha256": None,
                **stats.report(occupation),
            }
            equivalent_occupancies = []
            for permutation in symmetry_permutations:
                transformed = np.empty_like(occupation)
                transformed[permutation] = occupation
                equivalent_occupancies.append(tuple(int(value) for value in transformed))
            canonical = min(equivalent_occupancies)
            record["symmetry_class_sha256"] = hashlib.sha256(
                "\n".join(elements[index] for index in canonical).encode("utf-8")
            ).hexdigest()
            runs.append(record)
            structures.append({
                "method": method, "repeat": method_repeat, "seed": method_seed,
                "occupation": occupation,
            })

    duplicate_groups: dict[str, list[str]] = defaultdict(list)
    for run in runs:
        duplicate_groups[run["symmetry_class_sha256"]].append(
            f"{run['method']}:repeat-{run['repeat']}"
        )
    duplicates = [members for members in duplicate_groups.values() if len(members) > 1]
    for run in runs:
        run["duplicate_members"] = duplicate_groups[run["symmetry_class_sha256"]]
        run["unique_within_method"] = len([
            key for key, members in duplicate_groups.items()
            if any(member.startswith(f"{run['method']}:") for member in members)
        ])
    return {
        "groups": groups,
        "elements": elements,
        "integerization": {
            "policy": ("fixed_total_minimum_group_squared_error_highs" if integerized["strict_total_counts"]
                       else "supported_floor_ceil_minimum_group_plus_total_squared_error"),
            "tie_break": ("HiGHS fixed variable order" if integerized["strict_total_counts"]
                          else "lexicographically largest counts in group then element order"),
            "group_count_errors": (counts - integerized["raw_group_counts"]).tolist(),
            "total_count_errors": dict(zip(elements, (counts.sum(axis=0) - integerized["raw_total_counts"]).tolist(), strict=True)),
            "strict_total_counts": integerized["strict_total_counts"],
            "group_capacities": dict(zip(groups, integerized["capacities"].tolist(), strict=True)),
            "raw_group_counts": integerized["raw_group_counts"].tolist(),
            "raw_total_counts": dict(zip(elements, integerized["raw_total_counts"].tolist(), strict=True)),
            "requested_total_counts": dict(zip(elements, integerized["requested_total_counts"].tolist(), strict=True)),
            "actual_total_counts": dict(zip(elements, counts.sum(axis=0).tolist(), strict=True)),
            "total_count_delta": dict(zip(elements, integerized["total_count_delta"].tolist(), strict=True)),
            "group_counts": {group: dict(zip(elements, row.tolist(), strict=True))
                             for group, row in zip(groups, counts, strict=True)},
        },
        "pair_graph": {
            "boundaries": list(graph.boundaries),
            "boundary_units": "cumulative directed neighbors per center",
            "directed_edge_count": int(len(graph.centers)),
            "directed_edges_by_shell_group": stats.edge_blocks.tolist(),
            "finite_cell_references": {
                "S": "same-group sampling without replacement; cross-group product of fixed SOF occupancies",
                "R": "whole-cell sampling without replacement from frozen target total counts",
            },
        },
        "runs": runs,
        "duplicates": {
            "scope": "report only within this template and source run; all candidates retained",
            "symprec_angstrom": 1e-5,
            "angle_tolerance": -1.0,
            "site_permutations": [permutation.tolist() for permutation in symmetry_permutations],
            "configuration_hash": "SHA-256 of species labels in stable template-site order",
            "symmetry_hash": "SHA-256 of the lexicographically smallest occupancy over group-preserving spglib operations",
            "symmetry_operations": len(symmetry_permutations),
            "duplicate_clusters": duplicates,
            "unique_configurations": len(duplicate_groups),
            "unique_exact_configurations": len({run["configuration_sha256"] for run in runs}),
            "total_configurations": len(runs),
        },
        "control_methods_included": include_controls,
        "structures": structures,
    }


def build_struct(template: SiteTemplate, elements: list[str], occupation: np.ndarray) -> Struct:
    """Create a stable-order in-memory structure from template-site occupations."""
    atoms = []
    for index, (site, species_index) in enumerate(zip(template.expand_sites(), occupation, strict=True)):
        atoms.append(Atom(
            index=index,
            symbol=elements[int(species_index)],
            coord=np.asarray(site.fractional, dtype=float),
            note=site.group,
            meta=f"{site.site_id}@{site.translation[0]},{site.translation[1]},{site.translation[2]}",
        ))
    return Struct(cell=template.expanded_lattice, is_direct=True, atom_list=atoms)
