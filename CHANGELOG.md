# Changelog

## v0.11.0 (2026-12-19)

Released locally as tag v0.11.0 (grounded in the P1 architecture refactor); acceptance evidence in docs/release-acceptance-v0.11.0.md. This release
makes SOF-SQS-v2 the default SQS engine and adds explicit SOF inference and
Warren-Cowley SRO entry points.

### Added

- `poscarkit sof-infer --method basis|template`: explicit methods with no
  silent fallback. The basis method reads cubic FCC POSCAR/CONTCAR in NumPy
  and requires `--origin`, `--basis-offset`, or `--reference-poscar` for
  absolute `1a`/`3c` labels; the template method maps atoms onto a versioned
  `SiteTemplate` JSON with an explicit origin. Diagnostics are reported in
  JSON and exit status 2.
- `poscarkit sro --input ... --nneigh ...`: single user entry point for
  Warren-Cowley short-range order, cumulative shells, pair counts, and
  template-fixed shell geometry. Outputs are staged and published without
  overwriting existing files.
- `import-to-model` provenance records requested/actual temperature,
  `--temperature-policy exact|nearest`, and `--source-row` for duplicate
  temperatures. Row fields are consistent: `source_row == source_data_row`
  (1-based data row after the header), `source_row_index` is 0-based, and
  `source_file_line` is the physical line for CSV/text or `null` for XLSX.
- `thermo` accepts `--phase`, rejects multi-phase inputs, uses distinct
  temperatures for derivatives, and writes `source_row` as a 1-based data row.

### Changed

- SOF-SQS-v2 is the default SQS engine; legacy v1 (`sqsgenerator`) remains
  selectable with `--sqs-engine v1` and rejects `--seeds` because it has no
  seed control. v2 uses joint floor/ceil integerization and fixed-seed
  reproducible Metropolis optimization; `--strict-total-counts` uses HiGHS.
- POSCAR reading/validation is strict (scale, cell, counts, coordinates,
  selective dynamics, velocity-block rules) and no longer silently removes
  duplicate sites in `SimplePoscar`/SOF/SRO paths; SRO rejects periodic
  overlaps. All POSCAR/SRO/modeling outputs refuse to overwrite existing
  files or directories.
- TDB parsing rejects piecewise temperature ranges explicitly instead of
  silently misparsing them.
- `scripts/` is development-only and excluded from wheel/sdist via
  `MANIFEST.in`; `scripts/check_distributions.py` checks built archives.

### Fixed

- `import-to-model` provenance `source_row` no longer duplicates the physical
  file line; XLSX `source_file_line` is `null` instead of a fabricated line.
- CLI no longer prints tracebacks for handled errors; exit codes are 0/1/2
  consistently (130 on KeyboardInterrupt).
