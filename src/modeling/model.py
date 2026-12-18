# src/modeling/model.py

import re
import random
import logging
import multiprocessing
from collections import defaultdict
from pathlib import Path
from typing import Any, Generator

import numpy as np

from src.modeling.base import SimplePoscar, Struct
from src.modeling.supercell import make_supercell
from src.utils.elements import canonicalize_element
from src.utils.progress import progress


def _integer_fractions(
    fracts: dict[str, float], factors: tuple[int, int, int], multipl: int
) -> tuple[dict[str, int], list[dict]]:
    """
    Convert decimal fractions to integer fractions.

    Args:
        fracts: Dictionary {symbol: decimal fraction}
        factors: Factors for supercell (nx, ny, nz)
        multip: Multiplicity of sublattice in unitcell

    Returns:
        (result_dict, log_rows): result = {symbol: integer_count};
        log_rows = [{element, SOF, multiplicity, factor, raw, rounded, adjusted, delta}, ...]
    """
    if not fracts:
        raise ValueError("fracts must not be empty")
    factor = np.prod(factors)
    # Super_fracts is every fract * multi * factor
    super_fracts = {s: f * multipl * factor for s, f in fracts.items()}
    # Round the values to get integers
    fracts_rounded = {s: round(f) for s, f in super_fracts.items()}
    rounded_total = sum(fracts_rounded.values())
    target_total = multipl * factor

    # Build log rows (pre-adjustment)
    log_rows = []
    for s, f in super_fracts.items():
        log_rows.append({
            "Element": s,
            "SOF": fracts[s],
            "Multiplicity": multipl,
            "Factor": int(factor),
            "Raw": round(f, 6),
            "Rounded": fracts_rounded[s],
        })

    # Adjusting rounding errors
    if rounded_total != target_total:
        adjustment = target_total - rounded_total
        direction = 1 if adjustment > 0 else -1
        # Pick the largest residuals when filling sites and the smallest when
        # removing excess counts. Sorting by magnitude can correct the wrong way.
        candidates = sorted(
            super_fracts,
            key=lambda s: direction * (super_fracts[s] - fracts_rounded[s]),
            reverse=True,
        )
        for symbol in candidates[:abs(adjustment)]:
            fracts_rounded[symbol] += direction

    # Fill in adjusted values and delta
    for row in log_rows:
        row["Adjusted"] = fracts_rounded[row["Element"]]
        row["Delta"] = row["Adjusted"] - row["Rounded"]

    return fracts_rounded, log_rows


def _ask_normalize_fractions(site: str, fractions: dict[str, float]):
    """Ask user to normalize the fractions."""
    total = sum(fractions.values())
    if total == 0:
        raise ValueError(
            f"Sum of fractions for site {site} is zero. "
            f"Provide SOFs in config.toml or leave site unconfigured for 100% default element."
        )
    if abs(total - 1) > 1e-6:
        logging.warning(f"The Sum(fractions of site {site}) not close to 1.")
        logging.warning(f"Fractions: {fractions}")

        # Ask user to normalize the fractions
        # user_answer = input("Normalize the fractions? [Y/N]|Y\n>>> ")
        user_answer = "yes"
        if user_answer.lower().startswith("y"):
            fractions = {s: f / total for s, f in fractions.items()}
        else:
            raise ValueError(f"Sum(fractions of site {site}) not close to 1, stop!")
    return fractions


class ModelStruct:

    def __init__(
        self,
        name: str,
        poscar: Path,
        factors: tuple[int, int, int],
        struct_info: dict[str, Any],
        batch_size: int,
    ):
        """
        Args:
            name: Name of the model
            factors: Supercell factors (nx, ny, nz)
            struct: class Struct to be modeled
            struct_info: Dict including call and site fractions
                e.g. {
                    "cell": [2.7, 2.7, 2.7] for BCC or 3x3 matrix for HEX,
                    "1a": {
                        "atoms": ["Al", [[0, 0, 0], ... ]],
                        "sofs": {"Co": 0.5, "Ni": 0.5, ... },
                    },
                    "1b": {
                        "atoms": ["Ni", [[0.5, 0.5, 0.5], ... ]],
                        "sofs": {"Co": 0.5, "Ni": 0.5, ... },
                    },
                    ... for other sublattices
        }
        """
        self.name = name
        self.factors = factors
        self.poscar = poscar
        self.structure_info = struct_info
        self.batch_size = batch_size
        self.unitcell = SimplePoscar.read_poscar(poscar)
        self.site_integers = self._gen_site_integers()

    def _gen_site_integers(self):
        """
        Generate site integers.

        Returns:
            site_integers: Dict{(site, elem): {symbol: integer fraction}}
        """
        factors = self.factors
        structure_info = self.structure_info
        unitcell = self.unitcell

        site_integers = defaultdict(dict)
        self._sof_integer_log: list[dict] = []
        struct_info = structure_info.copy()
        if not struct_info:
            logging.warning("No structure info provided.")
            return site_integers

        grouped_atoms: dict[str, list[Any]] = defaultdict(list)
        symbol_count = {symbol: count for symbol, count in unitcell.symbol_count}
        for atom in unitcell:
            match = re.match(r"(\d+[a-z]+)-[A-Za-z]+", atom.note)
            if match:
                grouped_atoms[match.group(1)].append(atom)
        for site, data in struct_info.items():
            # Continue cell
            if site == "cell":
                continue
            # Get site fractions
            if "sofs" not in data:
                raise ValueError(f"SOFs_info not found in site {site}.")
            fractions: dict = data["sofs"]
            if not fractions:
                # Empty SOFs → keep the default element at 100%
                elem = data.get("atoms", ["", []])[0]
                logging.info(
                    f"Site {site}: empty SOFs, keeping 100% {elem}"
                )
                fractions = {elem: 1.0}
            else:
                fractions = _ask_normalize_fractions(site=site, fractions=fractions)

            # Canonicalize element symbols ('CO' -> 'Co') so generated
            # POSCARs always carry valid chemical symbols for ASE backends,
            # regardless of whether the SOFs came from an export file or a
            # hand-written config.
            fractions = {
                canonicalize_element(s): f for s, f in fractions.items()
            }

            # Get multiplicity from length of atoms
            if "atoms" not in data:
                raise ValueError(f"Atoms_info not found in site {site}.")
            elem, coords = data["atoms"]
            if elem not in symbol_count:
                raise ValueError(f"Element {elem} not found in struct {unitcell}.")
            if len(grouped_atoms.get(site, [])) != len(coords):
                raise ValueError(
                    f"Configured group {site!r} has {len(coords)} geometric sites, "
                    f"but the unit-cell POSCAR carries {len(grouped_atoms.get(site, []))} "
                    "atoms tagged for that site group."
                )
            result, log_rows = _integer_fractions(
                fracts=fractions,
                factors=factors,
                multipl=len(coords),
            )
            site_integers[(site, elem)] = result
            # Tag log rows with site and phase info
            for row in log_rows:
                row["Site"] = f"{site}-{elem}"
            self._sof_integer_log.extend(log_rows)
        logging.info(f"SOFs_info: {dict(site_integers)}")
        return site_integers

    def _allocate_atoms(
        self,
        supercell: Struct,
        site_integers: dict[tuple[str, str], dict[str, int]] = {},
        seed: int | None = None,
    ) -> dict[str, Struct]:
        """
        Allocate atoms according to site of intergers.

        Args:
            supercell: Supercell Struct
            site_integers: Dict {site: {symbol: intergers}
            seed: Random seed to shuffle for reproducibility

        Returns:
            dict: Dict {site: Allocated substruct}.
        """
        if seed is not None:
            random.seed(seed)
        site_substruct = {}
        for note, substruct in supercell.group_structs(key="note"):
            match = re.search(r"(\d+[a-z])-([A-Za-z]+)", note)
            if not match:
                raise ValueError(
                    f"Unknwon note {note} to recognize the sublattice in {substruct}."
                )
            site, elem = match.groups()
            site = (site, elem)

            # Shuffle atoms within the same sublattice
            # atom.index keeps the global supercell index — NOT reset to local
            sub_list = substruct.atom_list
            random.shuffle(sub_list)

            if not site_integers:
                symbols = [atom.symbol for atom in sub_list]
            elif site in site_integers:
                symbols = [s for s, f in site_integers[site].items() for i in range(f)]
            else:
                raise ValueError(f"Site {site} not found in site_integers {site_integers}.")

            # Assign symbols and meta
            slsl = len(str(len(sub_list)))
            for idx, (symbol, atom) in enumerate(zip(symbols, sub_list, strict=True), start=1):
                atom.symbol = symbol
                atom.meta = f"s{idx:0{slsl}d}"

            new_substruct = substruct.copy(atom_list=sub_list)
            site_substruct[site] = new_substruct

        return site_substruct

    def _model_batch(
        self, args: tuple[str, Struct, dict, int, int, int]
    ) -> list[tuple[Path, Struct]]:
        """
        Model a single batch in a separate process.

        Args:
            args: Tuple containing name, supercell, site_integers, seed, t, ssl

        Returns:
            List of tuples (filename, Struct)
        """
        name, supercell, site_integers, seed, t, ssl = args
        logging.info(f"Modeling {name} by shuffle, batch {t}")

        results = []
        shuffled = supercell.copy(clean=True)
        site_substruct = self._allocate_atoms(
            supercell=supercell, site_integers=site_integers, seed=seed
        )
        for (site, elem), substruct in site_substruct.items():
            # Get every site of substruct
            filename = Path(f"{name}-shuffle{t:0{ssl}d}-{site}.vasp")
            results.append((filename, substruct))
            shuffled.extend(substruct)

        # Get all sites of newstruct
        filename = Path(f"{name}-shuffle{t:0{ssl}d}.vasp")
        results.append((filename, shuffled))
        return results

    def model_by_shuffle(self, seeds: list[int | None] = [None]):
        """
        Model the structure by shuffling sublattices.

        Args:
            batch_size: Batch size
            seed: Random seed

        Yields:
            Tuple(filename, Struct)
        """
        name = self.name
        factors = self.factors
        unitcell = self.unitcell
        site_integers = self.site_integers
        supercell = make_supercell(unitcell, factors)
        batch_size = self.batch_size
        if len(seeds) < batch_size:
            seeds += [None] * (batch_size - len(seeds))
        ssl = len(str(len(seeds)))

        # Prepare arguments for each batch
        args_iter = (
            (name, supercell, site_integers, seed, t, ssl)
            for t, seed in progress(enumerate(seeds, start=1), total=len(seeds))
        )

        # Use multiprocessing to parallelize the modeling
        num_processes = min(batch_size, (multiprocessing.cpu_count() or 1))
        logging.info(f"Using {num_processes} processes for modeling")

        with multiprocessing.Pool(processes=num_processes) as pool:
            results = pool.map(self._model_batch, args_iter)

        # Yield the results
        for batch_results in results:
            for filename, struct in batch_results:
                yield filename, struct

    def _model_sqs_batch(
        self, args: tuple[str, Struct, dict, tuple[int, int, int], int, int, int]
    ) -> list[tuple[Path, Struct]]:
        """
        Model a single SQS batch in a separate process.

        Args:
            args: Tuple containing name, unitcell, site_integers, factors, iterations, seed, t, ssl

        Returns:
            List of tuples (filename, Struct)
        """
        from sqsgenerator import StructureFormat, parse_config, optimize
        from sqsgenerator.core import SqsConfiguration

        name, unitcell, site_integers, factors, iterations, seed, t, ssl = args
        logging.info(f"Modeling {name} by sqsgen, batch {t}")

        results = []
        sqsgen_list: list[Struct] = []
        for (site, elem), comps in site_integers.items():
            selected = [atom for atom in unitcell if atom.note == f"{site}-{elem}"]
            if not selected:
                raise ValueError(
                    f"Legacy SQS/v1 cannot identify prototype geometry for site group {site!r}; "
                    "provide POSCAR site notes generated from the configured geometry."
                )
            struct_site = unitcell.copy(atom_list=selected)
            json_info = {
                "iterations": int(iterations),
                "sublattice_mode": "split",
                "structure": {
                    "lattice": struct_site.cell.tolist(),
                    "coords": struct_site.get_coords().tolist(),
                    "species": struct_site.symbols,
                    "supercell": list(factors),
                },
                "composition": [{**comps, "sites": elem}],
            }
            sqscfg = parse_config(dict(json_info))
            if not isinstance(sqscfg, SqsConfiguration):
                raise ValueError(f"Error parsed sqscfg {sqscfg}.")

            logging.info(f"Sqs generating for site {site}...")
            pack = optimize(sqscfg)
            if len(pack) < 1:
                raise ValueError("Sqs result empty.")

            best = pack.best()
            sqs_struct = best.structure()
            subsqsgen = SimplePoscar.read_poscar(sqs_struct.dump(StructureFormat.poscar))
            filename = Path(f"{name}-sqsgen{t:0{ssl}d}-{site}.vasp")
            sqsgen_list.append(subsqsgen)
            results.append((filename, subsqsgen))

        if len(sqsgen_list) > 1:
            merged = sqsgen_list[0]
            for subsqsgen in sqsgen_list[1:]:
                merged.extend(subsqsgen)
            filename = Path(f"{name}-sqsgen{t:0{ssl}d}.vasp")
            results.append((filename, merged))

        return results

    def model_by_sqsgen(self, iterations: int = 1e7):
        """
        Model the structure by sqsgenerator.

        Args:
            iterations: Number of iterations for sqsgenerator
        Yields:
            Tuple(filename, Struct)

        """
        name = self.name
        factors = self.factors
        unitcell = self.unitcell
        batch_size = self.batch_size
        site_integers = self.site_integers

        if not site_integers:
            logging.error("SQS modeling requires site_integers from structure_info")
            return

        iterations = int(iterations)
        seeds = range(batch_size)
        ssl = len(str(len(seeds)))

        # Prepare arguments for each batch
        args_list = [
            (name, unitcell, site_integers, factors, iterations, seed, t, ssl)
            for t, seed in progress(enumerate(seeds, start=1), total=len(seeds))
        ]

        # Use multiprocessing to parallelize the modeling
        num_processes = min(multiprocessing.cpu_count(), batch_size)
        logging.info(f"Using {num_processes} processes for SQS modeling")

        with multiprocessing.Pool(processes=num_processes) as pool:
            results = pool.map(self._model_sqs_batch, args_list)

        # Yield the results
        for batch_results in results:
            for filename, struct in batch_results:
                yield filename, struct
