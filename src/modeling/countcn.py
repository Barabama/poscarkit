# src/modeling/countcn.py

import os
import ctypes
import errno
import logging
import sys
from pathlib import Path
from collections import defaultdict
from dataclasses import dataclass
from itertools import product
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory

import numpy as np
from scipy.spatial import KDTree
from scipy.spatial.distance import pdist
from ase.neighborlist import NeighborList, natural_cutoffs

from src.modeling.base import Atom, Struct, SimplePoscar
from src.utils.progress import progress


def _rename_directory_exclusive(staging: Path, target: Path) -> None:
    if os.name == "nt":
        os.rename(staging, target)
        return
    if not sys.platform.startswith("linux"):
        raise OSError(
            errno.ENOTSUP,
            "Atomic no-replace directory publication is unsupported on this platform",
            str(target),
        )

    renameat2 = getattr(ctypes.CDLL(None, use_errno=True), "renameat2", None)
    if renameat2 is None:
        raise OSError(
            errno.ENOTSUP,
            "Atomic no-replace directory publication is unavailable",
            str(target),
        )
    renameat2.argtypes = [
        ctypes.c_int, ctypes.c_char_p, ctypes.c_int, ctypes.c_char_p, ctypes.c_uint
    ]
    renameat2.restype = ctypes.c_int
    result = renameat2(
        -100,
        os.fsencode(staging),
        -100,
        os.fsencode(target),
        1,
    )
    if result == 0:
        return
    error_number = ctypes.get_errno()
    if error_number in (errno.EEXIST, errno.ENOTEMPTY):
        raise FileExistsError(error_number, os.strerror(error_number), str(target))
    raise OSError(error_number, os.strerror(error_number), str(target))


@dataclass
class CNData:
    symbols: tuple[str, str]  # center, neighbor
    center: Atom
    neighbors: list[Atom]
    cn: int  # coordination number


class CNCounter:
    def __init__(self, name: str, poscar: Path):
        self._hatch_patterns = ["//", "\\\\", "||", "--", "++", "xx", "oo", "O)", "..", "**"]
        self.name = name
        self.poscar = poscar

    def detect_cutoff(self, sample_size: int = 3000, pbc: bool = False,
                      seed: int = 42) -> float:
        """
        Detect the cutoff distance for coordination number counting.

        Args:
            sample_size: Number of atoms to sample to avoid large memory usage
            pbc: Whether to apply periodic boundary conditions
            seed: Random seed for reproducible sampling
        Returns:
            float: Cutoff distance
        """
        rng = np.random.default_rng(seed)
        struct = self.struct
        coords = struct.get_coords(direct=False)
        # Sample for a large structure
        len_coords = len(coords)
        if pbc:
            # Always sample for PBC — full N^2 MIC distances are expensive
            n_sample = min(len_coords, max(sample_size, 500))
            if len_coords > n_sample:
                indices = rng.choice(len_coords, size=n_sample, replace=False)
                coords = coords[indices]
            distances = self._pdist_mic(coords, struct.cell)
        elif len_coords > sample_size:
            logging.info(f"Sampling atoms {sample_size}/{len_coords}")
            indices = rng.choice(len_coords, size=sample_size, replace=False)
            coords = coords[indices]
            distances = pdist(coords)
        else:
            distances = pdist(coords)

        distances = distances[distances > 0.1]

        if len(distances) == 0:
            raise ValueError("No distances found")

        # Sort distances to find the first nearest neighbors
        dists_sorted = np.sort(distances)

        # Use the nearest distance for small structure
        len_dists = len(dists_sorted)
        if len_dists < 100:
            return float(dists_sorted[0])

        # Use a more sophisticated approach for larger structurecutoff_mult 
        subset_size = min(len_dists // 20, 500)
        dists_subset = dists_sorted[:subset_size]

        # Calculate the gradient
        diffs = np.diff(dists_subset)

        # Look for the first significant change in gradient
        # This indicates the transition from 1st to further neighbors
        threshold = np.mean(diffs) + np.std(diffs)

        # Find the first where the gap is larger than the further
        index_cutoff = 0
        for i, diff in enumerate(diffs):
            if diff > threshold:
                index_cutoff = i
                break

        # If no significant change is found, use a statistical approach
        dist_cutoff = (
            np.percentile(dists_subset, 5) if index_cutoff == 0 else dists_subset[index_cutoff]
        )

        return float(dist_cutoff)

    def _pdist_mic(self, coords: np.ndarray, cell: np.ndarray) -> np.ndarray:
        """Compute minimum-image pairwise distances for a sampled coordinate set."""
        inv_cell = np.linalg.inv(cell)
        n = len(coords)
        dists = []
        reciprocal_norms = np.linalg.norm(inv_cell, axis=0)
        for i in range(n):
            for j in range(i + 1, n):
                fractional_delta = (coords[j] - coords[i]) @ inv_cell
                initial_shift = -np.rint(fractional_delta)
                initial_vector = (fractional_delta + initial_shift) @ cell
                best = float(np.linalg.norm(initial_vector))
                radii = best * reciprocal_norms + 1e-12
                ranges = [
                    range(
                        int(np.ceil(-fractional_delta[axis] - radii[axis])),
                        int(np.floor(-fractional_delta[axis] + radii[axis])) + 1,
                    )
                    for axis in range(3)
                ]
                shifts = np.asarray(list(product(*ranges)), dtype=float)
                vectors = (fractional_delta[None, :] + shifts) @ cell
                dists.append(float(np.linalg.norm(vectors, axis=1).min()))
        return np.asarray(dists, dtype=float) if dists else np.array([])

    def _replicate_atoms(
        self, coords: np.ndarray, cell: np.ndarray, cutoff: float
    ) -> tuple[np.ndarray, np.ndarray]:
        """Generate periodic images of atoms within cutoff distance.

        Returns:
            expanded_coords: (N_total, 3) array of original + image positions
            index_map: (N_total,) array mapping expanded index to original index
        """
        n_atoms = len(coords)
        # Compute how many replicas are needed in each direction
        reciprocal_norms = np.linalg.norm(np.linalg.inv(cell), axis=0)
        n_replicas = np.ceil(cutoff * reciprocal_norms).astype(int) + 1
        n_replicas = np.maximum(n_replicas, 1)

        all_coords = [coords]
        index_maps = [np.arange(n_atoms)]

        for ni, nj, nk in product(
            range(-n_replicas[0], n_replicas[0] + 1),
            range(-n_replicas[1], n_replicas[1] + 1),
            range(-n_replicas[2], n_replicas[2] + 1),
        ):
            if ni == 0 and nj == 0 and nk == 0:
                continue
            offset = ni * cell[0] + nj * cell[1] + nk * cell[2]
            all_coords.append(coords + offset)
            index_maps.append(np.arange(n_atoms))

        expanded = np.vstack(all_coords)
        index_map = np.concatenate(index_maps)
        return expanded, index_map

    def calculate_cn(
        self, cutoff: float, cutoff_mult: float = 1.05, pbc: bool = False
    ) -> tuple[list[CNData], dict[frozenset, int]]:
        """
        Calculate each atom's coordination number within a given cutoff distance.
        Use KDTree to improve performance and reduce memory usage.

        Args:
            cutoff: Cutoff distance for coordination number counting
            cutoff_mult: Multiplier for cutoff radius
        Returns:
            Tuple[List[CNData], Dict[frozenset, int]]: List of CNData and pair counts
        """

        struct = self.struct
        coords = struct.get_coords(direct=False)
        cell = struct.cell

        cndata_list: list[CNData] = []
        pair_counts: dict[frozenset, int] = defaultdict(int)

        # Apply cutoff multiplier
        cutoff = cutoff * cutoff_mult

        if pbc:
            coords = np.mod(coords @ np.linalg.inv(cell), 1.0) @ cell
            expanded_coords, index_map = self._replicate_atoms(coords, cell, cutoff)
            tree = KDTree(expanded_coords)
        else:
            tree = KDTree(coords)

        for i, coord in progress(enumerate(coords), len(coords), desc="Calculating CN"):
            indices = tree.query_ball_point(coord, cutoff)
            if not indices:
                continue

            atom_ct = struct[i]
            s_ct = atom_ct.symbol
            nn_map = defaultdict(list)

            if pbc:
                for j in indices:
                    if j == i:
                        continue
                    orig_j = int(index_map[j])
                    diff = expanded_coords[j] - coord
                    dist = np.linalg.norm(diff)
                    if dist <= 1e-8:
                        raise ValueError(f"Periodic overlap between atoms {i} and {orig_j}")
                    if dist > cutoff:
                        continue
                    atom_nb = struct[orig_j]
                    nn_map[atom_nb.symbol].append(Atom(
                        index=atom_nb.index, symbol=atom_nb.symbol,
                        coord=atom_ct.coord + diff, constr=atom_nb.constr,
                        note=atom_nb.note, meta=atom_nb.meta,
                    ))
            else:
                for j in indices:
                    if j == i:
                        continue
                    dist = np.linalg.norm(coords[j] - coord)
                    if dist < 0.1 or dist > cutoff:
                        continue
                    atom_nb = struct[j]
                    nn_map[atom_nb.symbol].append(atom_nb)

            for s_nb, nn_list in nn_map.items():
                cndata_list.append(
                    CNData(
                        symbols=(s_ct, s_nb),
                        center=atom_ct,
                        neighbors=nn_list,
                        cn=len(nn_list),
                    )
                )
                # Count pairs
                pair_counts[frozenset([s_ct, s_nb])] += 1
        pair_counts = dict(pair_counts)
        return cndata_list, pair_counts

    def calculate_cn_ase(
        self, cutoff_mult: float = 1.05
    ) -> tuple[list[CNData], dict[frozenset, int]]:
        """
        Calculate each atom's coordination number by ASE within a given cutoff multiplier.

        Args:
            cutoff_mult: Cutoff multiplier for coordination number counting
        Returns:
            Tuple[List[CNData], Dict[frozenset, int]]: List of CNData and pair counts
        """
        struct = self.struct
        atoms = SimplePoscar.struct2atoms(struct)
        radii = natural_cutoffs(atoms)
        cutoffs = [cutoff_mult * radius for radius in radii]
        nl = NeighborList(cutoffs, self_interaction=False, bothways=True, skin=0.0)
        nl.update(atoms)

        cndata_list: list[CNData] = []
        pair_counts = defaultdict(int)
        for i in progress(range(len(atoms)), len(atoms), desc="Calculating CN"):
            neighbors, offsets = nl.get_neighbors(i)
            if len(neighbors) == 0:
                continue

            atom_ct = struct[i]
            s_ct = atom_ct.symbol
            nn_map = defaultdict(list)

            for j, offset in zip(neighbors, offsets, strict=True):
                delta = atoms.positions[j] + np.asarray(offset) @ atoms.cell - atoms.positions[i]
                distance = float(np.linalg.norm(delta))
                actual_cutoff = cutoff_mult * (radii[i] + radii[j])
                if distance <= 1e-8:
                    raise ValueError(f"Periodic overlap between atoms {i} and {j}")
                if distance > actual_cutoff:
                    continue
                atom_nb = struct[j]
                neighbor_coord = atoms.positions[j] + np.asarray(offset) @ atoms.cell
                neighbor_atom = Atom(
                    index=atom_nb.index, symbol=atom_nb.symbol,
                    coord=neighbor_coord,
                    constr=atom_nb.constr, note=atom_nb.note, meta=atom_nb.meta,
                )
                s_nb = neighbor_atom.symbol
                nn_map[s_nb].append(neighbor_atom)

            for s_nb, nn_list in nn_map.items():
                cndata_list.append(
                    CNData(
                        symbols=(s_ct, s_nb),
                        center=atom_ct,
                        neighbors=nn_list,
                        cn=len(nn_list),
                    )
                )
                # Count pairs
                pair_counts[frozenset([s_ct, s_nb])] += 1
        pair_counts = dict(pair_counts)
        return cndata_list, pair_counts

    def generate_cn_structs(self) -> dict[tuple[str, str, int], Struct]:
        """
        Generate Struct for each (center, neighbor, coordination number).

        Returns:
            Dict[Tuple[str, str, int], Struct]: {cn_info: Struct}
        """
        struct = self.struct
        cndata_list = self.cndata_list

        # Collect cndata
        cn_structs = {}
        for cndata in progress(cndata_list, desc="Generating CN Structs"):
            s_ct, s_nb = cndata.symbols
            cn = cndata.cn
            substruct = struct.copy(atom_list=[cndata.center] + cndata.neighbors)
            cn_structs[(s_ct, s_nb, cn)] = substruct

        return cn_structs

    def generate_cn_cumulative_structs(self) -> dict[tuple[str, str, str], Struct]:
        """Generate cumulative Struct for each (center, neighbor) pair at each CN threshold.

        Each cumulative struct contains all center atoms with CN >= threshold
        for that (s_ct, s_nb) pair, plus their neighbors, using cndata_list directly.

        Returns:
            Dict[Tuple[str, str, str], Struct]: {(s_ct, s_nb, f"{cn}+"): Struct}
        """
        struct = self.struct
        grouped = defaultdict(list)
        for cd in self.cndata_list:
            grouped[cd.symbols].append(cd)

        cumulative_structs = {}
        for (s_ct, s_nb), group in grouped.items():
            cn_values = sorted(set(cd.cn for cd in group), reverse=True)
            for cn_threshold in cn_values:
                all_atoms = []
                for cd in group:
                    if cd.cn >= cn_threshold:
                        all_atoms.append(cd.center)
                        all_atoms.extend(cd.neighbors)
                cumulative_structs[(s_ct, s_nb, f"{cn_threshold}+")] = \
                    struct.copy(atom_list=all_atoms)
        return cumulative_structs

    def generate_poscar(self, cn_structs: dict[tuple[str, str, int], Struct], outdir: Path):
        """
        Generate POSCAR files for each (center, neighbor, coordination number).

        Args:
            cn_structs: Dict{cn_info: Struct}
            outdir: Output directory
        """
        name = self.name
        for (s_ct, s_nb, cn), substruct in cn_structs.items():
            output = outdir.joinpath(f"{name}-d1nn-{s_ct}-{s_nb}-{cn}.vasp")
            SimplePoscar.write_poscar(poscar=output, struct=substruct, comment=str(output.stem))

    def generate_poscar_by_cn(
        self, cn_structs: dict[tuple[str, str, int], Struct], outdir: Path
    ):
        """
        Generate POSCAR files by coordination number.

        Args:
            cn_structs: Dict{cn_info: Struct}
            outdir: Output directory
        """
        name = self.name
        cn_substruct_list = defaultdict(list)
        for (s_ct, s_nb, cn), struct in cn_structs.items():
            cn_substruct_list[cn].append(struct)

        for cn, struct_list in cn_substruct_list.items():
            if len(struct_list) <= 1:
                continue
            struct_all = struct_list[0].copy()
            for struct in struct_list[1:]:
                struct_all.extend(struct)
            if not struct_all:
                continue

            output = outdir.joinpath(f"{name}-d1nn-cn{cn}.vasp")
            SimplePoscar.write_poscar(
                poscar=output, struct=struct_all, comment=str(output.stem)
            )

    def save_dataframe(self, outdir: Path):
        """
        Save dataframe to CSV file.

        Args:
            outdir: Output directory
        """
        import pandas as pd

        cndata_list = self.cndata_list
        # group cndata
        cndata_dict = defaultdict(list)
        cndata_by_pair = defaultdict(list)
        for cndata in cndata_list:
            s_ct, s_nb = cndata.symbols
            cn = cndata.cn
            cndata_dict[(s_ct, s_nb, cn)].append(cndata)
            cndata_by_pair[(s_ct, s_nb)].append(cn)

        # Save to CSV
        data = defaultdict(list)
        for (s_ct, s_nb, cn), cndata_items in sorted(cndata_dict.items()):
            data["CN"].append(f"{s_ct}*-{cn}{s_nb}")
            data["Count"].append(len(cndata_items))
            data["Cumulative"].append(
                sum(1 for c in cndata_by_pair[(s_ct, s_nb)] if c >= cn)
            )

        output = outdir.joinpath(f"{self.name}-d1nn-cn-count.csv")
        df = pd.DataFrame(data)
        df.to_csv(output, index=False)
        logging.info(f"Dataframe saved to {output}")

    def plot_histogram_faceted(self, outdir: Path):
        """
        Plot histogram faceted.

        Args:
            outdir: Output directory
        """
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        name = self.name
        cndata_list = self.cndata_list
        pair_counts = self.pair_counts
        hatche_patterns = self._hatch_patterns
        symbols = sorted(
            list(set(d.symbols[0] for d in cndata_list) | set(d.symbols[1] for d in cndata_list))
        )
        nums = len(symbols)

        # Group data
        cn_stats = defaultdict(list)
        for cndata in cndata_list:
            cn_stats[cndata.symbols].append(cndata.cn)

        symbol2hatch = {
            s: hatche_patterns[i % len(hatche_patterns)] for i, s in enumerate(symbols)
        }

        # n * n
        fig, axes = plt.subplots(
            nums, nums, figsize=(nums * 6, nums * 6), sharex=True, sharey=True
        )
        if nums == 1:
            axes = np.array([[axes]])  # Make it 2D for consistent indexing

        for i, s_ct in enumerate(symbols):
            for j, s_nb in enumerate(symbols):
                ax = axes[i, j]
                key = (s_ct, s_nb)
                data = cn_stats.get(key, [])
                pairs = pair_counts.get(frozenset([s_ct, s_nb]), 0)

                if len(data) > 0:
                    ax.hist(
                        data,
                        bins=range(0, max(data) + 1),
                        alpha=0.7,
                        edgecolor="black",
                        hatch=symbol2hatch[s_nb],
                        align="left",
                    )
                    unique_cn = sorted(set(data))
                    cum_counts = [sum(1 for d in data if d >= cn_val) for cn_val in unique_cn]
                    ax2 = ax.twinx()
                    ax2.step(unique_cn, cum_counts, where="mid", color="red",
                             linewidth=1.5, alpha=0.8)
                    ax2.set_ylabel("Cumulative", color="red", fontsize=8)
                    ax2.tick_params(axis="y", labelcolor="red", labelsize=7)

                ax.text(
                    0.98,
                    0.98,
                    f"{s_ct}-{s_nb} pairs: {pairs}",
                    transform=ax.transAxes,
                    ha="right",
                    va="top",
                    bbox=dict(boxstyle="round", facecolor="white", alpha=0.8),
                )

                if i == 0:  # Set column titles
                    ax.set_title(f"Neighbor: {s_nb}")
                if j == 0:  # Set row titles
                    ax.set_ylabel(f"Center: {s_ct}")

                ax.set_xlim(0, 12)  # Max CN 12
                ax.grid(True, alpha=0.3)

        fig.suptitle("Coordination Number Distribution", fontsize=16)
        # Adjust layout to make space for suptitle
        plt.tight_layout(rect=[0, 0, 1, 0.98])  # Leave space at top for suptitle
        output = outdir.joinpath(f"{name}-cn-histogram-faceted.png")
        plt.savefig(output)
        plt.close()
        logging.info(f"Histogram faceted saved to {output}")

    def plot_histogram_stacked(self, outdir: Path):
        """
        Plot histogram stacked.

        Args:
            outdir: Output directory
        """
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        name = self.name
        cndata_list = self.cndata_list
        pair_counts = self.pair_counts
        hatch_patterns = self._hatch_patterns
        # Group data
        cn_stats = defaultdict(lambda: defaultdict(list))
        for cndata in cndata_list:
            s_ct, s_nb = cndata.symbols
            cn_stats[s_ct][s_nb].append(cndata.cn)

        # Plot stacked histogram for each center
        for s_ct, data_nb in cn_stats.items():
            s_nb_list = list(data_nb.keys())
            data = [data_nb[s_nb] for s_nb in s_nb_list]
            cn_max = max(max(d) for d in data) if data else 12
            pairs = [
                f"{s_ct}-{s_nb} pairs: {pair_counts.get(frozenset([s_ct, s_nb]), 0)}"
                for s_nb in s_nb_list
            ]

            hatches = [hatch_patterns[i % len(hatch_patterns)] for i in range(len(s_nb_list))]

            plt.figure(figsize=(10, 6))
            plt.hist(
                data,
                bins=range(0, cn_max + 1),
                label=pairs,
                alpha=0.7,
                edgecolor="black",
                hatch=hatches,
                stacked=True,
                align="left",
            )
            ax = plt.gca()
            ax2 = ax.twinx()
            for idx, (s_nb, values) in enumerate(data_nb.items()):
                if not values:
                    continue
                unique_cn = sorted(set(values))
                cum_counts = [sum(1 for v in values if v >= cn_val) for cn_val in unique_cn]
                ax2.step(unique_cn, cum_counts, where="mid", linestyle="--",
                         linewidth=1.5, alpha=0.7, color=f"C{idx}",
                         label=f"Cum. {s_nb}")
            ax2.set_ylabel("Cumulative", color="red")
            ax2.tick_params(axis="y", labelcolor="red")
            ax2.legend(loc="upper right", fontsize=7)
            plt.title(f"Coordination Number of Center {s_ct}")
            plt.xlabel("Coordination Number")
            plt.ylabel("Frequency")
            plt.legend(title="Neighbor")
            plt.grid(True, alpha=0.3)
            plt.xticks(range(0, cn_max + 1))

            output = outdir.joinpath(f"{name}-cn-histogram-{s_ct}.png")
            plt.savefig(output, dpi=300, bbox_inches="tight")
            plt.close()
            logging.info(f"Coordination Number of Center {s_ct} saved to {output}")

    def plot_heatmap(self, outdir: Path):
        """
        Plot heatmap.

        Args:
            outdir: Output directory
        """
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import pandas as pd
        import seaborn as sns

        name = self.name
        cndata_list = self.cndata_list
        # Group data
        cndata_dict = defaultdict(list)
        for cndata in cndata_list:
            cndata_dict[cndata.symbols].append(cndata)

        cn_avg = defaultdict(dict)
        for (s_ct, s_nb), cndata_list in cndata_dict.items():
            cn_avg[s_ct][s_nb] = np.mean([d.cn for d in cndata_list])

        df = pd.DataFrame(cn_avg).fillna(0)  # center 为行, neighbor 为列

        plt.figure(figsize=(8, 8))
        sns.heatmap(df, annot=True, fmt=".1f", cmap="YlGnBu", cbar_kws={"label": "Average CN"})
        plt.title("Average Coordination Number Heatmap")
        plt.xlabel("Neighbor Atom")
        plt.ylabel("Center Atom")
        plt.tight_layout()
        output = outdir.joinpath(f"{name}-cn-heatmap.png")
        plt.savefig(output, bbox_inches="tight")
        plt.close()
        logging.info(f"Coordination Number Heatmap saved to {output}")

    def countCN2files(
        self,
        outdir: Path | str,
        cutoff_mult: float = 1.1,
        parallel: int = 2,
        by_ase: bool = False,
        pbc: bool = False,
    ) -> Path:
        parent = Path(outdir) if isinstance(outdir, str) else outdir
        target = parent / f"{self.name}-cn-count"
        if os.path.lexists(target):
            raise FileExistsError(
                f"Refusing to overwrite existing countcn output: {target}"
            )
        parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(prefix=f".{self.name}-cn-count-", dir=parent) as temporary:
            staging = Path(temporary) / target.name
            self._countCN2files_into(
                staging, cutoff_mult=cutoff_mult, parallel=parallel,
                by_ase=by_ase, pbc=pbc,
            )
            _rename_directory_exclusive(staging, target)
        return target

    def _countCN2files_into(
        self,
        outdir: Path,
        cutoff_mult: float = 1.1,
        parallel: int = 2,
        by_ase: bool = False,
        pbc: bool = False,
    ) -> Path:
        """
        Calculate coordination number and save to files.

        Args:
            outdir: Output directory
            cutoff_mult: Multiplier for cutoff radius
            parallel: Number of parallel processes
            by_ase: Whether to use ASE for CN calculation
            pbc: Whether to apply periodic boundary conditions
        Returns:
            Path: Path to output directory
        """
        name = self.name
        poscar = self.poscar
        outdir = Path(outdir)
        outdir.mkdir(parents=True, exist_ok=False)

        # Read POSCAR
        self.struct = SimplePoscar.read_poscar(poscar)
        logging.debug(f"Struct: {self.struct}")

        # Search CN
        logging.info(f"Applying cutoff multiplier: {cutoff_mult}")
        if by_ase:
            logging.info("Searching CN by ase (PBC always on)")
            self.cndata_list, self.pair_counts = self.calculate_cn_ase(cutoff_mult)
        else:
            cutoff = self.detect_cutoff(pbc=pbc)
            logging.info(f"Detected cutoff: {cutoff:.2f}")
            if pbc:
                logging.info("PBC enabled — using periodic image replication")
            self.cndata_list, self.pair_counts = self.calculate_cn(
                cutoff, cutoff_mult, pbc=pbc
            )

        def write_single(args: tuple[tuple[str, str, int], Struct]):
            (s_ct, s_nb, cn), substruct = args
            output = outdir.joinpath(f"{name}-d1nn-{s_ct}-{s_nb}-{cn}.vasp")
            SimplePoscar.write_poscar(output, substruct, comment=output.stem)

        def write_by_cn(args: tuple[int, list[Struct]]):
            cn, structs = args
            if len(structs) <= 1:
                return
            merged = structs[0]
            for s in structs[1:]:
                merged = merged.copy()
                merged.extend(s)
            output = outdir.joinpath(f"{name}-d1nn-cn{cn}.vasp")
            SimplePoscar.write_poscar(output, merged, comment=output.stem)

        # Generate POSCAR
        cn_structs = self.generate_cn_structs()
        cn_groups = defaultdict(list)
        for k, s in cn_structs.items():
            cn_groups[k[2]].append(s)

        avail_parallel = min(parallel, (os.cpu_count() or 1))
        with ThreadPoolExecutor(max_workers=avail_parallel) as exe:
            list(exe.map(write_single, cn_structs.items()))
            list(exe.map(write_by_cn, cn_groups.items()))

        # Generate cumulative POSCAR
        cn_cumulative_structs = self.generate_cn_cumulative_structs()

        def write_cumulative(args: tuple[tuple[str, str, str], Struct]):
            (s_ct, s_nb, cn_str), substruct = args
            output = outdir.joinpath(f"{name}-d1nn-{s_ct}-{s_nb}-{cn_str}.vasp")
            SimplePoscar.write_poscar(output, substruct, comment=output.stem)

        with ThreadPoolExecutor(max_workers=avail_parallel) as exe2:
            list(exe2.map(write_cumulative, cn_cumulative_structs.items()))

        # Save to CSV
        self.save_dataframe(outdir=outdir)

        # Plot histogram
        self.plot_histogram_faceted(outdir=outdir)
        self.plot_histogram_stacked(outdir=outdir)
        self.plot_heatmap(outdir=outdir)

        return outdir
