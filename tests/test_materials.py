"""Meteorite-class catalogue and the defaults it supplies to a case."""

import json
import math

import pytest

from meteorfall.case import GENERIC_DEFAULTS, Case
import meteorfall.materials as materials_module
from meteorfall.materials import load_catalogue, material_class


@pytest.fixture
def catalogue(tmp_path):
    path = tmp_path / "materials.json"
    path.write_text(json.dumps({
        "classes": {
            "L": {"family": "ordinary chondrite", "bulk_density_kg_m3": [3350, 60],
                  "strength_first_pa": [4e4, 1.2e5], "strength_main_pa": [9e5, 5e6], "intrinsic_ablation_s2_m2": [3e-9, 7e-9], "density_source": "test"},
            "CM": {"family": "carbonaceous chondrite", "bulk_density_kg_m3": [2250, 80]},
        },
        "aliases": {"L5-6": "L", "CM2": "CM"},
    }))  # fmt: skip
    load_catalogue.cache_clear()
    yield path
    load_catalogue.cache_clear()


@pytest.mark.parametrize("text", ["L", "L5", "L5-6", "L6 ordinary chondrite", "l5 ordinary chondrite"])
def test_class_names_resolve_to_the_class(catalogue, text):
    assert material_class(text, catalogue).name == "L"


def test_values_and_unknown_classes(catalogue):
    entry = material_class("L5", catalogue)
    assert entry.density == 3350
    assert entry.ablation_coefficient == pytest.approx(math.sqrt(3e-9 * 7e-9))
    assert entry.main_strength_pa == pytest.approx(math.sqrt(9e5 * 5e6))
    assert entry.sources == {"density_source": "test"}
    assert material_class("CM2", catalogue).ablation_coefficient is None
    assert material_class("unobtainium", catalogue) is None
    assert material_class(None, catalogue) is None


def test_case_fills_missing_stone_properties(monkeypatch, catalogue):
    import meteorfall.materials as materials

    monkeypatch.setattr(materials, "CATALOGUE_PATH", catalogue)
    release = {"epoch_utc": "2020-02-28T09:30:00", "lat_deg": 45.8, "lon_deg": 15.1, "height_m": 15800.0,
               "speed_m_s": 3000.0, "radiant_azimuth_deg": 155.8, "radiant_elevation_deg": 47.4,
               "stones": {"mass_range_kg": [0.001, 1.0]}}  # fmt: skip
    case = Case("x", {"material": {"class": "L5 ordinary chondrite"}, "dark_flight_release": release})
    stones = case.stone_model
    assert stones.bulk_density_kg_m3 == 3350
    assert stones.ablation_coefficient == pytest.approx(math.sqrt(3e-9 * 7e-9))
    used = {k: (v, origin) for k, v, origin in case.defaults_used()}
    assert used["bulk_density_kg_m3"][1].startswith("L class")

    case = Case("x", {"material": {"class": "CM2"}, "dark_flight_release": release})
    assert case.stone_model.bulk_density_kg_m3 == 2250
    assert case.stone_model.ablation_coefficient == GENERIC_DEFAULTS["ablation_coefficient"]

    release["stones"]["bulk_density_kg_m3"] = 3500.0
    release["stones"]["ablation_coefficient"] = 5e-9
    case = Case("x", {"material": {"class": "L5"}, "dark_flight_release": release})
    assert case.stone_model.bulk_density_kg_m3 == 3500.0
    assert case.defaults_used() == []


def test_fallback_open_range_and_apparent_value(tmp_path):
    path = tmp_path / "materials.json"
    path.write_text(json.dumps({
        "classes": {
            "CM": {"family": "carbonaceous chondrite", "bulk_density_kg_m3": [2200, 180], "strength_main_pa": [1e5, 4.3e6]},
            "C-ung": {"family": "carbonaceous chondrite", "bulk_density_kg_m3": None},
            "iron": {"family": "iron", "bulk_density_kg_m3": [7500, 200], "strength_main_pa": [2e7, None],
                     "intrinsic_ablation_s2_m2": None, "apparent_ablation_s2_m2": 2.28e-8},
        },
        "aliases": {"C2-ung": "C-ung", "IIAB iron": "iron"},
        "family_fallback": {"carbonaceous chondrite": "CM"},
    }))  # fmt: skip
    load_catalogue.cache_clear()
    ung = material_class("C2-ung", path)
    density, origin = ung.default("bulk_density_kg_m3")
    assert density == 2200 and "assumed from the CM class" in origin
    assert ung.default("ablation_coefficient") is None
    iron = material_class("IIAB iron", path)
    assert iron.default("strength_pa")[0] == 2e7  # open range: its lower bound
    value, origin = iron.default("ablation_coefficient")
    assert value == 2.28e-8 and "apparent" in origin
    load_catalogue.cache_clear()


def test_the_catalogue_is_complete():
    load_catalogue.cache_clear()
    catalogue = load_catalogue(materials_module.CATALOGUE_PATH)
    for key in catalogue["classes"]:
        entry = material_class(key)
        assert entry.name == key and entry.default("bulk_density_kg_m3") is not None
    for alias, key in catalogue["aliases"].items():
        assert material_class(alias).name == key
    assert material_class("H4 ordinary chondrite").name == "H"
    assert material_class("L5 ordinary chondrite").name == "L"
