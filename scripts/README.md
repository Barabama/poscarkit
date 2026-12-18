# Development scripts

These files are development-only: they are excluded from the wheel and sdist
(see `MANIFEST.in`) and no code under `src/` imports them. They are kept in the
repository for reproducibility of earlier analyses.

| Script | Purpose | Runtime dependency? | Status |
|---|---|---|---|
| `sublattice_sof.py` | Legacy positional CLI for the NumPy FCC 1a/3c basis method | No; thin wrapper around `src.modeling.sof_basis` | Keep for backward compatibility; new use: `poscarkit sof-infer --method basis` |
| `sro_warren_cowley.py` | Legacy positional CLI writing per-input TXT/CSV/heatmap files | No; thin wrapper around `src.modeling.sro.calculate_sro` | Keep for backward compatibility; new use: `poscarkit sro` |
| `analyze_001_occupancy.py` | Compare 1a/3c occupancy and (001) layer fractions before/after a cell transform | No; standalone analysis using NumPy | Keep; explicit `--poscar/--transformed/--outdir` arguments only |
| `sublattice_poc.py` | Early proof-of-concept for the basis method | No | Legacy validation script; not an entry point |

OVITO and `WarrenCowleyParameters` are not used by any packaged code or by
these scripts and are not listed in the base or dev dependencies.
