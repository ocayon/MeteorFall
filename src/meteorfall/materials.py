"""Default physical properties of meteorite classes, from ``data/materials.json``.

A fall's ``case.json`` may give only its meteorite class (e.g. "L5 ordinary
chondrite"). The catalogue then supplies the values the case does not give:
the bulk density of the stones, the intrinsic ablation coefficient and the
strengths. Every value in the catalogue carries its source; see
docs/materials.md.
"""

from dataclasses import dataclass
from functools import lru_cache
import json
import math
from pathlib import Path
import re

CATALOGUE_PATH = Path(__file__).resolve().parents[2] / "data" / "materials.json"


@dataclass(frozen=True)
class MaterialClass:
    """Catalogue entry of one meteorite class.

    Ranges are (low, high); an open end is ``math.inf`` (e.g. irons: main strength at least 20 MPa).

    Attributes:
        name (str): Class key in the catalogue, e.g. "H" or "CM".
        family (str): Family, e.g. "ordinary chondrite".
        bulk_density_kg_m3 (tuple[float, float] | None): Mean and standard deviation [kg/m^3].
        strength_first_pa (tuple[float, float] | None): Range of the first-fragmentation pressure [Pa].
        strength_main_pa (tuple[float, float] | None): Range of the main-fragmentation pressure [Pa].
        intrinsic_ablation_s2_m2 (tuple[float, float] | None): Range of the intrinsic ablation coefficient [s^2/m^2].
        apparent_ablation_s2_m2 (float | None): Apparent (fireball-type) ablation coefficient [s^2/m^2].
        sources (dict[str, str]): Source of each group of values.
        fallback (MaterialClass | None): Class of the same family used for missing values (the catalogue's
            ``family_fallback``: a modelling choice, not a measurement).
    """

    name: str
    family: str
    bulk_density_kg_m3: tuple[float, float] | None
    strength_first_pa: tuple[float, float] | None
    strength_main_pa: tuple[float, float] | None
    intrinsic_ablation_s2_m2: tuple[float, float] | None
    apparent_ablation_s2_m2: float | None
    sources: dict[str, str]
    fallback: "MaterialClass | None" = None

    @property
    def density(self) -> float | None:
        """Mean bulk density of this class [kg/m^3], if known."""
        return None if self.bulk_density_kg_m3 is None else float(self.bulk_density_kg_m3[0])

    @property
    def ablation_coefficient(self) -> float | None:
        """Geometric mean of the intrinsic ablation range of this class [s^2/m^2], if known."""
        return _geometric_mean(self.intrinsic_ablation_s2_m2)

    @property
    def main_strength_pa(self) -> float | None:
        """Geometric mean of the main-fragmentation pressure range of this class [Pa], if known.

        The model's single strength stands for the main breakup; the weak first phase (tens of kPa) sheds
        little mass and is not used as a default.
        """
        return _geometric_mean(self.strength_main_pa)

    def default(self, key: str) -> tuple[float, str] | None:
        """Default for a model property, with its origin; None if neither the class nor its fallback gives one.

        Args:
            key (str): "bulk_density_kg_m3", "ablation_coefficient" or "strength_pa".

        Returns:
            tuple[float, str] | None: Value and where it comes from.
        """
        own = {"bulk_density_kg_m3": self.density, "ablation_coefficient": self.ablation_coefficient,
               "strength_pa": self.main_strength_pa}[key]  # fmt: skip
        if own is not None:
            return own, f"{self.name} class (data/materials.json)"
        if key == "ablation_coefficient" and self.apparent_ablation_s2_m2 is not None:
            # no intrinsic value (e.g. irons, which hardly fragment): the apparent one is the best estimate
            return float(self.apparent_ablation_s2_m2), f"{self.name} class, apparent value (data/materials.json)"
        if self.fallback is not None:
            found = self.fallback.default(key)
            if found is not None:
                return found[0], f"assumed from the {self.fallback.name} class (family fallback, data/materials.json)"
        return None


def _geometric_mean(r: tuple[float, float] | None) -> float | None:
    if r is None:
        return None
    if not math.isfinite(r[1]):
        return r[0]  # open range: its lower bound
    return math.sqrt(r[0] * r[1])


def _pair(value) -> tuple[float, float] | None:
    if value is None:
        return None
    if isinstance(value, (int, float)):
        return (float(value), float(value))
    low = 0.0 if value[0] is None else float(value[0])
    high = math.inf if value[1] is None else float(value[1])
    return (low, high)


@lru_cache(maxsize=4)
def load_catalogue(path: Path) -> dict:
    """The raw catalogue (``classes``, ``aliases``, ``family_fallback``, ``sources``); empty if the file is missing."""
    if not Path(path).exists():
        return {"classes": {}, "aliases": {}}
    return json.loads(Path(path).read_text(encoding="utf-8"))


def _key(text: str, catalogue: dict) -> str | None:
    """Catalogue key of a class description such as "H4 ordinary chondrite", "L5-6" or "CM2"."""
    classes, aliases = catalogue.get("classes", {}), catalogue.get("aliases", {})
    if text in aliases:
        return aliases[text]
    lookup = {k.lower(): v for k, v in aliases.items()} | {k.lower(): k for k in classes}
    text = text.strip()
    candidates = [text, text.split()[0].rstrip(",") if text.split() else text]
    for c in list(candidates):
        candidates.append(re.sub(r"[\d\-/.]+$", "", c))  # drop the petrologic type: H4 -> H, L5-6 -> L
    for c in candidates:
        if c.lower() in lookup:
            return lookup[c.lower()]
    return None


def _entry(key: str, catalogue: dict, with_fallback: bool = True) -> MaterialClass:
    entry = catalogue["classes"][key]
    fallback = None
    target = catalogue.get("family_fallback", {}).get(entry.get("family", ""))
    if with_fallback and target and target != key and target in catalogue["classes"]:
        fallback = _entry(target, catalogue, with_fallback=False)
    return MaterialClass(
        name=key,
        family=entry.get("family", ""),
        bulk_density_kg_m3=_pair(entry.get("bulk_density_kg_m3")),
        strength_first_pa=_pair(entry.get("strength_first_pa")),
        strength_main_pa=_pair(entry.get("strength_main_pa")),
        intrinsic_ablation_s2_m2=_pair(entry.get("intrinsic_ablation_s2_m2")),
        apparent_ablation_s2_m2=entry.get("apparent_ablation_s2_m2"),
        sources={k: v for k, v in entry.items() if k.endswith("_source")},
        fallback=fallback,
    )


def material_class(description: str | None, path: Path | None = None) -> MaterialClass | None:
    """Look up a meteorite class in the catalogue.

    Args:
        description (str | None): Class as written in case.json, e.g. "L5 ordinary chondrite".
        path (Path | None): Catalogue file (default: data/materials.json).

    Returns:
        MaterialClass | None: The entry, or None if the class is not given or not catalogued.
    """
    if not description:
        return None
    catalogue = load_catalogue(path or CATALOGUE_PATH)
    key = _key(description, catalogue)
    return None if key is None else _entry(key, catalogue)
