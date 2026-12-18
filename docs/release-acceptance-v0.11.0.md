# POSCARKIT v0.11.0 Release Acceptance Report

Date: 2026-12-19
Branch: `refactor/p1-architecture`
Base commit before this release commit: `5693f3d3555a325d9f79fe540a419163954c91dd` (`fix(p0): harden SOF origin handling and test baseline`)
Release commit / tag: the local tag `v0.11.0` points to the commit that contains this report (created locally, not pushed).
Previous official tag: `v0.10.8` (`839c02d`), which predates `src/modeling/sof_sqs.py` and cannot be the quaternary production base.

## 1. Version consistency

| Location | Value |
|---|---|
| `pyproject.toml` (`[project].version`) | `0.11.0` |
| Wheel metadata (`METADATA` Version) | `0.11.0` |
| Sdist metadata | `0.11.0` |
| `poscarkit --version` (wheel venv) | `poscarkit v0.11.0` |
| `poscarkit --version` (sdist venv) | `poscarkit v0.11.0` |
| `README.md` badge | `version-0.11.0-blue` |
| `CHANGELOG.md` | `## v0.11.0 (2026-12-19)` |
| Git tag | `v0.11.0` (local, annotated) |

`0.11.0` was chosen instead of reusing `0.10.8`: the worktree makes SOF-SQS-v2 the default engine (breaking change vs. v0.10.8, where `sof_sqs.py` is absent from the tag) and adds new CLI surfaces.

## 2. Dependency lock

- `requirements.lock.txt`: 48 exact runtime pins (closure of `pyproject.toml` runtime dependencies, including `numpy==2.3.5`, `pandas==2.3.3`, `matplotlib==3.10.8`, `openpyxl==3.1.5`, `scipy==1.16.3`, `tqdm==4.67.3`, `ase==3.26.0`, `seaborn==0.13.2`, `sqsgenerator==0.5.4`, `pymatgen==2026.10.24`, `pymatgen-core==2026.12.3`, `spglib==2.8.0`, `tomlkit==0.15.3` and transitive dependencies).
- `requirements-dev.lock.txt`: 56 exact pins (runtime pins + `pytest==9.2.0`, `Pillow==13.0.0`, `build==1.6.1`, `wheel==0.48.0`, `setuptools==84.2.1` and test build helpers).
- Generated 2026-12-19 from the audited Python 3.12.11 (CPython, Windows x64) source environment via `pip freeze` + `packaging` requirement closure of `pyproject.toml`.
- `pyproject.toml` keeps compatible ranges (`pymatgen>=2025.6.14`, `spglib>=2.5`, `tomlkit>=0.13.3`, `requires-python >=3.11`) while the lock files provide immutable pins for reproducible graduation / quaternary production runs.
- Platform caveat (recorded in the lock headers): pins are pure-Python or have `win_amd64`/`cp312` wheels; on Linux/macOS re-resolve only packages lacking a wheel for that platform.

## 3. Environment and dependency versions (tested)

Python 3.12.11 (CPython, Windows x64). Runtime: numpy 2.3.5, pandas 2.3.3, matplotlib 3.10.8, openpyxl 3.1.5, scipy 1.16.3, tqdm 4.67.3, ase 3.26.0, seaborn 0.13.2, sqsgenerator 0.5.4, pymatgen 2026.10.24 (pymatgen-core 2026.12.3), spglib 2.8.0, tomlkit 0.15.3. Dev/test: pytest 9.2.0, Pillow 13.0.0, build 1.6.1, wheel 0.48.0, setuptools 84.2.1. `pip check` in both clean venvs: `No broken requirements found.` (exit 0).

## 4. Pre-release code review (P1-10)

Scope: full worktree diff against `main` (40 modified files, +2288/-693) and untracked candidates, across `src/`, `scripts/`, `tests/`, `pyproject.toml`, `README.md`, `.github/workflows/release.yml`.

| Check | Result |
|---|---|
| Absolute paths / personal info | No personal absolute paths (`D:/`, `C:\Users`, `Tencent Files`) or secrets in `src/`, `scripts/`, `tests/`; only pre-existing maintainer contact strings in `src/config/__init__.py` and the GUI. Local-only docs/scripts containing personal/server notes remain untracked and are not committed. |
| Debug output | No `traceback.print_exc()` added in CLI; legacy `src/cli/poscarkit_interact.py` untouched. Handled CLI errors print one `Error: ...` line. |
| Input / output overwrite | POSCAR (`SimplePoscar.write_poscar`), SOF-SQS-v2 outputs, modeling output dir, countcn output, SRO outputs (staged + no-replace publish), thermo CSV (`mode="x"`), import-to-model outputs (`mode="x"`) and sof-infer output all refuse to overwrite existing targets. `merge_poscars` rejects mismatched cells. |
| Abnormal exit codes | CLI returns 0 on success, 1 on handled exception/input error, 2 on diagnostic `status != "ok"` (sof-infer, sro), 130 on KeyboardInterrupt. No tracebacks for handled errors. |
| Silent fallbacks | `sof-infer` requires an explicit method implementation: basis labels without origin emit relative `cluster_0..3` plus warning or fail with `--require-origin`; template mapping ambiguities/distance failures/duplicate sites produce diagnostic report + exit 2; import-to-model default temperature policy is exact, `nearest` must be requested; TDB piecewise temperature ranges rejected explicitly instead of misparsed; POSCAR reader no longer silently deduplicates sites; legacy SQS/v1 rejects `--seeds` and requires site-tagged geometry. |
| Duplicate implementations | `scripts/sublattice_sof.py` reduced to a dev-only wrapper; `poscarkit sro` is the single supported SRO entry point; `scripts/` excluded from wheel/sdist via `MANIFEST.in` and verified by `scripts/check_distributions.py`. |
| SOF origin semantics | Basis method assigns by periodic minimum-image distance to FCC basis sites; absolute `1a`/`3c` labels require `--origin`, `--basis-offset`, or `--reference-poscar`; other combinations rejected; template method uses explicit template origin and atom order. |
| SQS integerization | `sof_sqs.py` floors/ceils within group capacities and minimizes group + total squared error with deterministic lexicographic tie-break; `--strict-total-counts` uses HiGHS; margins/infeasibility checked. Pymatgen/spglib/numpy versions recorded in manifest. |
| Seed reproducibility | SOF-SQS-v2 uses `np.random.default_rng(seed)` for Metropolis swaps; seeds validated unique non-negative integers; normal sqsgenerator control run explicitly marked as not seed-controlled. Replay confirmed identical POSCAR/template hashes across two independent runs (Section 6). |
| State / hash records | Manifest records schema, template sha256, settings, target SOFs, integerization details, per-run configuration/symmetry hashes, POSCAR sha256 and readback group counts; `elapsed_s` is the only non-deterministic manifest field. |
| High-risk fix applied | `import-to-model` provenance off-by-one: `source_row` is now the 1-based data row (`== source_data_row`), `source_row_index` is 0-based, `source_file_line` is the physical file line for CSV/text and `null` for XLSX; `thermo` CSV `source_row` aligned to 1-based data row. Tests and README updated. |

Minor documented items (not release blockers): manifest `elapsed_s` and per-run `budget.elapsed_s` vary between runs; legacy modeling readback expects a single element key per site; `countcn` atomic no-replace rename uses `renameat2` on Linux and `os.rename` on Windows (ENOTSUP on other platforms); CSV headers containing commas must be quoted (standard csv/pandas convention, as emitted by pandas).

## 5. Build and isolated-environment validation

Build command (from repo root using audited `.venv`):
`python -m build --outdir <temp>/poscarkit_release_0110/dist`
`python scripts/check_distributions.py <dist>` -> both archives `OK` (wheel/sdist contain required runtime modules; no `scripts/`, `tests/`, `docs/`).

Artifacts:

| Artifact | Size (bytes) | SHA-256 |
|---|---|---|
| `poscarkit-0.11.0-py3-none-any.whl` | 147198 | `3e473602105e410be7d10af9ab4b9ba3259e34e1ab90a6af13d136a5b5866eee` |
| `poscarkit-0.11.0.tar.gz` | 143318 | `bde4f1b5b128cae0de5f3209e83534e455538a6e1211659c4171f2b326b78362` |

Isolated validation (fresh venvs under a temp directory outside the repo; deps from `requirements-dev.lock.txt`, then `pip install --no-deps` of the wheel or sdist):

- Wheel venv: `pip check` exit 0; `poscarkit.exe --version` -> `poscarkit v0.11.0`; imported `src.cli.poscarkit` resolves to venv `site-packages`, not the repo.
- Sdist venv: `pip install --no-deps --no-build-isolation poscarkit-0.11.0.tar.gz` exit 0; `pip check` exit 0; `poscarkit --version` -> `poscarkit v0.11.0`.
- Full pytest against the wheel installed in the clean venv, run from a temp copy of `tests/`, `scripts/`, `main.py`, `pyproject.toml` outside the repo (so `src` resolves to site-packages): **249 passed, 1 skipped, 3 warnings, 30 subtests, 274.43 s** (skip is optional OVITO cross-check at `tests/modeling/test_sro_cli.py:467`; warnings are pymatgen `BadPoscarWarning` in `tests/modeling/test_supercell.py` and the documented trailing-velocity interpretation warning from `src/modeling/surface.py:106`).
- Reference run in editable `.venv` after the provenance fixes: 249 passed, 1 skipped, 3 warnings, 30 subtests, 251.89 s.
- No historical test numbers were used; all results above are from this round (2026-12-19).

CLI smoke in the clean wheel venv (cwd outside repo):

| Command | Exit | Observed |
|---|---|---|
| `poscarkit --version` | 0 | `poscarkit v0.11.0` |
| `poscarkit sof-infer --method basis --origin 0 0 0 ... --out infer.json` | 0 | `status: ok`, 1a Al 8 / 3c Ti 24 on 32-atom L1₂ POSCAR |
| `poscarkit sof-infer --method template ...` (sdist venv, on generated SOF-SQS-v2 POSCAR + template) | 0 | `status: ok`, 1a Al 8 / 3c Ti 24 |
| `poscarkit sro --input l12_poscar.vasp --nneigh 0 12 18 --outdir sro` | 0 | writes `.sro.json` and `.sro.csv` |
| `poscarkit modeling --config config.toml --phase FCC --name smoke --factors 2 2 2 --enable-sqs --seeds 1 --iterations 200 --outdir out` | 0 | writes `smoke-sqs-v2-seed1.vasp`, template, manifest |
| `poscarkit import-to-model --csv tc.csv --config config.toml --phase fcc -t 1000 --name imp --factors 2 2 2 --seeds 7 --outdir imp_out` | 0 | writes `imp_1000K/` with provenance (`source_row: 1`, `source_data_row: 1`, `source_row_index: 0`, `source_file_line: 2`) |

## 6. 128-atom Nb–Ti SOF-SQS-v2 replay

Run from the wheel-installed `poscarkit` executable in the clean wheel venv, cwd outside the repo.

Inputs (offline, no cluster/DFT/MACE):

- `config.toml` (sha256 `83dac981b04cdd2d2ca33f6dd2230c882242636b735bf7266bcf1152e50d5686`): FCC cubic cell `3.774 Å`, groups `1a` (Nb 0.75 / Ti 0.25) and `3c` (Nb 0.375 / Ti 0.625).
- `nb_ti_tc.csv` (sha256 `e7edc8f28b19573ce31b52b93fb0ecae41b515d6837ebd723febab0dd8ab9fe3`): T = 1473 K row with matching X/Y columns (recorded for provenance; the `modeling` command reads `config.toml` directly).

Command (executed twice into separate output directories `run1/` and `run2/`):
`poscarkit modeling --config config.toml --phase FCC --name nbti128 --factors 2 4 4 --enable-sqs --seeds 20261219 --iterations 20000 --outdir <run>`

Both runs exited 0. Settings recorded in manifest: factors `[2, 4, 4]`, iterations `20000`, seed `20261219`, shell boundaries `[0, 12, 18, 42, 54]`, comparison controls disabled, pymatgen 2026.10.24 / spglib 2.8.0 / numpy 2.3.5.

- Expanded template: 128 sites (groups `1a` 32 sites, `3c` 96 sites), lattice diag `(7.548, 15.096, 15.096) Å`, origin convention "Origin inherited from the configured unit-cell fractional coordinates".
- Target SOFs: `1a` Nb 0.75 / Ti 0.25; `3c` Nb 0.375 / Ti 0.625.
- Integerized counts (policy `supported_floor_ceil_minimum_group_plus_total_squared_error`, zero group/total errors): `1a` Nb 24 / Ti 8 (32 placeholders); `3c` Nb 36 / Ti 60 (96 placeholders); totals Nb 60 / Ti 68 (128 atoms).
- Readback occupancy: `{"1a": {"Nb": 24, "Ti": 8}, "3c": {"Nb": 36, "Ti": 60}}` equals expected.
- Configuration sha256 `7b6f9231ab9cd4528fd2f660768fe42fa86103c33e8c3f357bc3e1d7b2e76547`; symmetry-class sha256 `700de2a2727a8b842dba6b9a88bcd85792c6b9f7450a93cce9e9dad20515b248`; best objective `2.1369740934599795e-06`; 8591 objective evaluations over 20000 proposals.

| Output | run1 | run2 | Deterministic |
|---|---|---|---|
| `nbti128-sqs-v2-template.json` (911 B) | sha256 `0761650e816bfb167ca63faa2683d24d0ed755dd3661aa39951515370f536cf2` | identical | yes |
| `nbti128-sqs-v2-seed20261219.vasp` (9199 B, 136 lines, species Ti/Nb counts 68/60) | sha256 `9d48ba7a51d603154661813109894b2984cd87a0a9e82b5b2e701116ea530c55` | identical | yes |
| `nbti128-sqs-v2-manifest.json` | 893285 B, sha256 `4289af9fdd374d3a1b8515bf450b558d6c615a14ede6ea778c73ce525e741add` | 893286 B, sha256 `92bc2838c97fd36889a22b4423a49a34f12fbf080f0230665d8ea2cd5a75ad60` | differs only in `elapsed_s` / `runs[].budget.elapsed_s` |
| Manifest with `elapsed_s` fields removed (canonical JSON sort_keys) | sha256 `8edf3a429d49f00be6d65e5242db7b7804aeec5efd436c45c51c0e727183cc9a` | identical | yes |

Conclusion: the released v0.11.0 artifact runs SOF-SQS-v2 from a clean non-editable install and reproduces identical structures for a 128-atom Nb–Ti configuration with a fixed seed. This proves v0.11.0 is a viable base for the quaternary Nb–Ta–Ti–Zr production, but does **not** authorize or perform the 969-point formal structure production run, DFT/MACE/elastic calculations, or any quaternary TDB change; those require a separate go-ahead.

## 7. Known limitations and release blockers

Local-only work completed on Windows x64 / Python 3.12.11. The following cannot be executed on this machine and remain CI/external release blockers before any public tag push / PyPI upload:

1. GitHub Actions CI matrix Python 3.11 and 3.12 × Ubuntu and Windows (`.github/workflows/release.yml`) has not run in this environment; no git remote is configured locally. Exact remaining action: push commit + tag to the repository and confirm the `test` matrix green.
2. Nuitka-built Windows/Linux executables (`POSCARKIT.exe` / Linux binary) and their smoke tests in the release workflow have not been built/run locally. Exact remaining action: run the `build-exe` jobs on the CI matrix and smoke-test both executables.
3. Dependency lock was resolved from a Windows x64 / Python 3.12.11 environment; Linux/macOS pins for compiled transitive packages (if any lack wheels) may need re-resolution on those platforms. Python 3.11 was not freshly tested locally.
4. No PyPI upload, no remote push, and no quaternary TDB modification were performed (per task constraints).
5. Optional OVITO/SRO cross-check test remains skipped by design (extra not installed).
6. Documented minor items in Section 4 remain as-is (manifest `elapsed_s`, legacy modeling readback single-element key assumption, countcn platform-dependent atomic rename, CSV quoting convention).
