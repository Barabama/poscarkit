"""Check the built archives before uploading release artifacts."""

import sys
import tarfile
import zipfile
from pathlib import Path


REQUIRED = {
    "src/cli/poscarkit.py",
    "src/modeling/sof_basis.py",
    "src/modeling/sof_infer.py",
    "src/modeling/site_geometry.py",
    "src/modeling/sro.py",
}


def check_distributions(directory):
    for pattern in ("*.whl", "*.tar.gz"):
        archives = list(directory.glob(pattern))
        if not archives:
            raise SystemExit(f"Missing distribution {pattern}")
        for archive in archives:
            if archive.suffix == ".whl":
                with zipfile.ZipFile(archive) as wheel:
                    names = set(wheel.namelist())
                missing = REQUIRED - names
            else:
                with tarfile.open(archive) as source:
                    names = {name.partition("/")[2] for name in source.getnames()}
                missing = (REQUIRED | {"MANIFEST.in"}) - names
            excluded = {name for name in names if name.startswith(("scripts/", "tests/", "docs/"))}
            if missing or excluded:
                raise SystemExit(f"{archive.name}: missing {sorted(missing)}, excluded files {sorted(excluded)}")
            print(f"{archive.name} OK")


if __name__ == "__main__":
    check_distributions(Path(sys.argv[1]))
