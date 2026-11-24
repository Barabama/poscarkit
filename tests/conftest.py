import subprocess
import sys
from itertools import product
from pathlib import Path

import numpy as np
import pytest
from pymatgen.io.vasp import Poscar


@pytest.fixture
def cli(tmp_path):
    """Run the real source command from an otherwise empty working directory."""
    main = Path(__file__).resolve().parents[1] / "main.py"

    def run(*args):
        return subprocess.run(
            [sys.executable, str(main), *map(str, args)], cwd=tmp_path,
            capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=90,
        )

    return run


@pytest.fixture
def read_l12():
    """Independently read a 2×2×2 L1₂ POSCAR on its ideal quarter-coordinate grid."""
    # Even indices are cell corners (1a); two odd indices are face centers (3c).
    expected = {"1a": set(), "3c": set()}
    for key in product(range(4), repeat=3):
        odd = sum(value % 2 for value in key)
        if odd in (0, 2):
            expected["1a" if odd == 0 else "3c"].add(key)

    def read(path, lattice_a):
        structure = Poscar.from_file(path).structure
        np.testing.assert_allclose(structure.lattice.matrix, np.eye(3) * (2 * lattice_a), atol=1e-8)
        quarter = structure.frac_coords * 4
        nearest = np.rint(quarter)
        np.testing.assert_allclose(quarter, nearest, rtol=0, atol=1e-7)
        indices = {tuple(key): i for i, key in enumerate(nearest.astype(int) % 4)}
        assert len(structure) == len(indices) == 32, "Missing or repeated lattice site"
        assert set(indices) == expected["1a"] | expected["3c"], "Wrong L1₂ site geometry"
        return structure, {group: {key: indices[key] for key in keys} for group, keys in expected.items()}

    return read
