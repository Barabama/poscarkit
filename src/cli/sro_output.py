import os
from pathlib import Path


def check_sro_outputs(paths: list[Path]) -> None:
    conflicts = [path for path in paths if os.path.lexists(path)]
    if conflicts:
        raise FileExistsError(
            "Refusing to overwrite existing SRO outputs: "
            + ", ".join(map(str, conflicts))
        )


def publish_sro_outputs(sources: list[Path], output_dir: Path) -> None:
    """Link complete staged files without replacement; roll back this batch on error."""
    published = []
    try:
        for source in sources:
            destination = output_dir / source.name
            try:
                os.link(source, destination)
            except FileExistsError as exc:
                raise FileExistsError(
                    f"Refusing to overwrite existing SRO outputs: {destination}"
                ) from exc
            published.append((source, destination))
    except BaseException:
        for source, destination in published:
            try:
                if os.path.samestat(source.stat(), destination.lstat()):
                    destination.unlink()
            except FileNotFoundError:
                pass
        raise
