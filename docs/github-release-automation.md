# GitHub CI and Release Automation

## Pull requests and `main`

`.github/workflows/ci.yml` runs for pull requests targeting `main` and for pushes
to `main`. It tests Python 3.11 and 3.12 on Ubuntu and Python 3.12 on Windows,
installs `.[dev]`, runs `python -m pytest`, checks dependencies with `pip check`, and
smoke-tests `poscarkit --version` and `poscarkit help`. The build job creates a
wheel and source distribution, checks their contents, installs the wheel in a
clean virtual environment, and uploads the distributions as a short-lived
workflow artifact.

## Tag releases

Pushing an annotated tag such as `v0.11.0` starts
`.github/workflows/release.yml`. The workflow runs the same test matrix and
build checks before generating `SHA256SUMS`. It compares the `v*` tag with
`[project].version` in `pyproject.toml`. Only after all checks pass does the
release job use its job-level `contents: write` permission to create or update
the release for that exact tag and upload the wheel, source distribution, and
checksum file.

The local baseline is commit `a504b90` with annotated tag `v0.11.0`. That tag
has not been pushed by this task, and this task has not created its GitHub
Release.

## Manual runs

Use **Run workflow** and provide the required `ref` input with a tag or branch.
The default is build validation only. Set `create_release` to `true` only when
`ref` is an existing `v*` tag whose version matches `pyproject.toml`. A manual
run never selects `main` implicitly and cannot create a release for a branch.

The repository workflow needs the default `GITHUB_TOKEN` with read access for
checkout and artifact jobs. The release job needs the repository setting
**Workflow permissions** to allow read and write actions, because its
job-level permission is `contents: write`. No secrets are committed, and this
automation does not publish to PyPI or configure PyPI Trusted Publishing.
