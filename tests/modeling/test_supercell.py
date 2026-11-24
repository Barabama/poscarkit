"""A POSCAR produced by either public supercell backend must preserve the geometry."""

import numpy as np
import pytest
from pymatgen.core import Structure
from pymatgen.io.vasp import Poscar


@pytest.mark.parametrize(
    "backend_flag", [pytest.param((), id="default"), pytest.param(("--by-ase",), id="ase")]
)
def test_skew_cell_expands_along_its_basis_vectors(tmp_path, cli, backend_flag):
    mother = Structure(
        [[3, 0, 0], [1, 4, 0], [0.5, 0.5, 5]], ["Si"], [[0.2, 0.1, 0.3]]
    )
    Poscar(mother).write_file(tmp_path / "mother.vasp")
    result = cli("supercell", "--poscar", "mother.vasp", "--factors", 2, 3, 1,
                 "--outdir", "expanded", *backend_flag)
    assert result.returncode == 0, result.stderr
    (output,) = (tmp_path / "expanded").glob("*.vasp")
    expanded = Poscar.from_file(output).structure

    # Hand reference: each factor scales one entire lattice vector, not one
    # Cartesian coordinate. The input Si is at (0.85, 0.55, 1.5) Å.
    np.testing.assert_allclose(
        expanded.lattice.matrix, [[6, 0, 0], [3, 12, 0], [0.5, 0.5, 5]], atol=1e-8
    )
    assert expanded.composition.as_dict() == {"Si": 6}
    expected = [[0.85 + 3*i + j, 0.55 + 4*j, 1.5] for i in range(2) for j in range(3)]
    expected_frac = expanded.lattice.get_fractional_coords(expected)
    near = expanded.lattice.get_all_distances(expected_frac, expanded.frac_coords) < 1e-7
    np.testing.assert_array_equal(near.sum(axis=0), np.ones(6, dtype=int))
    np.testing.assert_array_equal(near.sum(axis=1), np.ones(6, dtype=int))
