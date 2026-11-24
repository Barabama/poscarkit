"""Update SOF values while retaining the input TOML file's other settings."""

from pathlib import Path
import tomllib


def write_sofs(source: Path, destination: Path, phase: str, sofs_by_site: dict) -> None:
    import tomlkit
    from tomlkit.items import InlineTable

    original = source.read_text(encoding="utf-8")
    expected = tomllib.loads(original)
    phase_keys = [key for key, value in expected.items()
                  if key.upper() == phase.upper() and isinstance(value, dict)]
    changes = []
    for site, fractions in sofs_by_site.items():
        # The reader merges phase keys case-insensitively. Replace all existing
        # declarations for this site so old species cannot re-enter that merge.
        owners = [key for key in phase_keys if "sofs" in expected[key].get(site, {})]
        if not owners:
            owners = [next((key for key in phase_keys if site in expected[key]),
                           phase_keys[0] if phase_keys else phase.upper())]
        for owner in owners:
            entry = expected.setdefault(owner, {}).setdefault(site, {})
            values = {element: float(value) for element, value in fractions.items()}
            if entry.get("sofs") != values:
                entry["sofs"] = values
                changes.append((owner, site, values))

    updated = original
    if changes:
        # A dotted key can need inline table syntax to retain its parent path.
        for force_inline in (False, True):
            document = tomlkit.parse(original)
            for owner, site, values in changes:
                entry = document.setdefault(owner, tomlkit.table()).setdefault(site, tomlkit.table())
                replacement = values
                if force_inline or isinstance(entry.get("sofs"), InlineTable):
                    replacement = tomlkit.inline_table()
                    replacement.update(values)
                entry["sofs"] = replacement
            updated = document.as_string()
            try:
                if tomllib.loads(updated) == expected:
                    break
            except tomllib.TOMLDecodeError:
                pass
        else:
            raise ValueError(f"Could not save SOFs for {phase} in {source}. Check the phase TOML table definitions.")

    if changes or source != destination:
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(updated, encoding="utf-8")
