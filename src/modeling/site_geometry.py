"""Shared crystallographic site templates for SOF inference and later workflows."""

from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path
from typing import Any

import numpy as np


@dataclass(frozen=True)
class TemplateSite:
    """One stable site in the primitive cell."""

    site_id: str
    fractional: tuple[float, float, float]
    group: str
    tdb_sublattice: int | str | None = None


@dataclass(frozen=True)
class ExpandedSite:
    """One expanded site, retaining the primitive site and cell translation."""

    site_id: str
    group: str
    translation: tuple[int, int, int]
    fractional: tuple[float, float, float]
    tdb_sublattice: int | str | None = None


@dataclass(frozen=True)
class SiteTemplate:
    """Primitive geometry and explicit mapping metadata for a periodic cell.

    ``origin`` is a fractional offset in the *expanded* cell. It is required
    because crystallographic origins cannot in general be inferred from atom
    row order. ``lattice`` stores primitive lattice vectors as rows.
    """

    lattice: tuple[tuple[float, float, float], ...]
    sites: tuple[TemplateSite, ...]
    factors: tuple[int, int, int]
    origin: tuple[float, float, float]
    origin_convention: str
    schema: str = "poscarkit.site-template/v1"

    def __post_init__(self) -> None:
        cell = np.asarray(self.lattice, dtype=float)
        if cell.shape != (3, 3) or not np.all(np.isfinite(cell)):
            raise ValueError("template lattice must be a finite 3x3 matrix in angstrom")
        if abs(float(np.linalg.det(cell))) < 1e-10:
            raise ValueError("template lattice is singular")
        if len(self.factors) != 3 or any(int(x) != x or x <= 0 for x in self.factors):
            raise ValueError("factors must contain three positive integers")
        if len(self.origin) != 3 or not np.all(np.isfinite(self.origin)):
            raise ValueError("origin must contain three finite expanded-cell fractional coordinates")
        if not self.origin_convention.strip():
            raise ValueError("origin_convention is required; state the chosen crystallographic origin")
        if not self.sites:
            raise ValueError("template must define at least one primitive site")
        ids = [site.site_id for site in self.sites]
        if any(not item for item in ids) or len(set(ids)) != len(ids):
            raise ValueError("template site_id values must be nonempty and unique")
        for site in self.sites:
            if len(site.fractional) != 3 or not np.all(np.isfinite(site.fractional)):
                raise ValueError(f"site {site.site_id!r} fractional coordinate must have three finite values")
            if not site.group:
                raise ValueError(f"site {site.site_id!r} requires a group")

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "SiteTemplate":
        if data.get("schema") != "poscarkit.site-template/v1":
            raise ValueError("template schema must be 'poscarkit.site-template/v1'")
        raw_factors = data["factors"]
        if (not isinstance(raw_factors, (list, tuple)) or len(raw_factors) != 3
                or any(isinstance(x, bool) or not isinstance(x, int) for x in raw_factors)):
            raise ValueError("factors must be three JSON integers")
        if "origin" not in data:
            raise ValueError("template is missing required 'origin' (expanded-cell fractional coordinates)")
        origin_convention = data.get("origin_convention")
        if not isinstance(origin_convention, str) or not origin_convention.strip():
            raise ValueError("origin_convention is required; state the chosen crystallographic origin")
        sites = tuple(
            TemplateSite(
                site_id=str(item["site_id"]),
                fractional=tuple(float(x) for x in item["fractional"]),
                group=str(item["group"]),
                tdb_sublattice=item.get("tdb_sublattice"),
            )
            for item in data["sites"]
        )
        return cls(
            lattice=tuple(tuple(float(x) for x in row) for row in data["lattice"]),
            sites=sites,
            factors=tuple(raw_factors),
            origin=tuple(float(x) for x in data["origin"]),
            origin_convention=origin_convention,
            schema=str(data["schema"]),
        )

    @classmethod
    def read_json(cls, path: str | Path) -> "SiteTemplate":
        with Path(path).open(encoding="utf-8") as stream:
            data = json.load(stream)
        if not isinstance(data, dict):
            raise ValueError("template JSON root must be an object")
        return cls.from_dict(data)

    @property
    def expanded_lattice(self) -> np.ndarray:
        return np.diag(self.factors) @ np.asarray(self.lattice, dtype=float)

    def expand_sites(self) -> tuple[ExpandedSite, ...]:
        """Return deterministic expanded sites in template/group order."""
        expanded: list[ExpandedSite] = []
        factors = np.asarray(self.factors, dtype=float)
        origin = np.asarray(self.origin, dtype=float)
        for site in self.sites:
            basis = np.asarray(site.fractional, dtype=float)
            for i in range(self.factors[0]):
                for j in range(self.factors[1]):
                    for k in range(self.factors[2]):
                        translation = (i, j, k)
                        frac = np.mod((basis + translation) / factors + origin, 1.0)
                        expanded.append(ExpandedSite(
                            site_id=site.site_id,
                            group=site.group,
                            translation=translation,
                            fractional=tuple(float(x) for x in frac),
                            tdb_sublattice=site.tdb_sublattice,
                        ))
        return tuple(expanded)

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": self.schema,
            "lattice": [list(row) for row in self.lattice],
            "sites": [
                {
                    "site_id": site.site_id,
                    "fractional": list(site.fractional),
                    "group": site.group,
                    **({"tdb_sublattice": site.tdb_sublattice} if site.tdb_sublattice is not None else {}),
                }
                for site in self.sites
            ],
            "factors": list(self.factors),
            "origin": list(self.origin),
            "origin_convention": self.origin_convention,
        }
