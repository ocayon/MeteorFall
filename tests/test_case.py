"""Falls as data: data/<fall>/case.json read with load_case."""

import math

import pytest

import meteorfall as mf


def test_both_falls_are_listed():
    assert {"hamburg_2018", "novo_mesto_2020"} <= set(mf.list_cases())


def test_unknown_fall_is_an_error():
    with pytest.raises(FileNotFoundError, match="no case"):
        mf.load_case("atlantis_1999")


def test_hamburg_case():
    case = mf.load_case("hamburg_2018")
    assert case.observation.entry_speed_m_s == 15830.0
    assert case.meteoroid_variants == ["calibrated", "thesis"]
    calibrated = case.meteoroid()
    assert [e.height_m for e in calibrated.events] == [47966.0, 26466.0, 22566.0]  # observed heights plus N
    assert all(math.isinf(e.dynamic_pressure_pa) for e in calibrated.events)
    assert calibrated.events[-1].terminal
    assert case.meteoroid("thesis").events == ()
    assert len(case.recoveries) == 26
    assert case.reference_orbit["a"] == (2.73, 0.05)
    winds = case.winds("era5")
    assert len(winds) == len(case.wind_times_utc) == 5
    uncertainty = case.fall_uncertainty(winds)
    assert uncertainty.event_height_offset_m == (-300.0, 300.0)
    assert uncertainty.trajectory == case.trajectory_uncertainty


def test_novo_mesto_case_has_no_meteoroid_but_a_release():
    case = mf.load_case("novo_mesto_2020")
    assert case.meteoroid_variants == []
    with pytest.raises(ValueError, match="no meteoroid"):
        case.meteoroid()
    assert case.dark_flight_release.height_m == 15846.83  # 15.8 km above the geoid, plus N
    assert len(case.winds("sounding")) == len(case.winds("era5")) == 1
    assert case.terrain is not None


def test_find_dates_may_be_missing(tmp_path):
    from meteorfall.cases import load_recoveries

    path = tmp_path / "finds.csv"
    path.write_text("# comment\ndate,lat_deg,lon_deg,mass_g,note\n2023-02-15,49.82,0.83,92.6,first\n,49.81,0.84,148.2,\n")
    finds = load_recoveries(path)
    assert finds[0].found_on.isoformat() == "2023-02-15"
    assert finds[1].found_on is None and finds[1].mass_kg == 0.1482



def test_winds_are_raised_to_the_ellipsoid_by_the_geoid_height():
    """The weather models' heights are above mean sea level; the case's winds are above the ellipsoid (#16)."""
    case = mf.load_case("novo_mesto_2020")
    geoid_m = case.terrain.geoid_height_m
    assert 40.0 < geoid_m < 50.0
    for source in ("era5", "sounding"):
        raised = case.winds(source)[0]
        sea_level = case._winds_above_sea_level(source)[0]
        for height in (300.0, 2000.0, 9000.0):
            assert raised.velocity_at(height + geoid_m) == pytest.approx(sea_level.velocity_at(height), abs=1e-9)


def test_fragment_drag_range_is_in_sphere_units_for_a_non_sphere_k():
    """Issue #43: Kosice's published K is 1.14 x a sphere's; its stones are still drawn 1-2 x a sphere's K."""
    from meteorfall.dynamics import sphere_shape_density_coefficient

    case = mf.load_case("kosice_2010")
    uncertainty = case.fall_uncertainty(())
    assert uncertainty.fragment_drag_factor is None
    assert uncertainty.fragment_drag_factor_sphere == (1.0, 2.0)
    published = case.meteoroid("published")
    sphere_k = sphere_shape_density_coefficient(published.bulk_density_kg_m3)
    assert published.shape_density_coefficient / sphere_k == pytest.approx(1.141, abs=1e-3)
    low, high = uncertainty.fragment_drag_range(published)
    assert (low * published.shape_density_coefficient, high * published.shape_density_coefficient) == pytest.approx(
        (sphere_k, 2.0 * sphere_k)
    )
    # every variant, and every fall, draws the same physical shapes
    for name, variant in (("kosice_2010", "gamma_a_0.7"), ("hamburg_2018", None), ("zdar_nad_sazavou_2014", None)):
        properties = mf.load_case(name).meteoroid(variant)
        k = properties.shape_density_coefficient
        low, high = mf.load_case(name).fall_uncertainty(()).fragment_drag_range(properties)
        sphere = sphere_shape_density_coefficient(properties.bulk_density_kg_m3)
        assert (low * k / sphere, high * k / sphere) == pytest.approx((1.0, 2.0))


def test_release_stones_drag_range_is_in_sphere_units():
    """Stones with their own K: the sphere-unit range is turned into a factor on that K (issue #43)."""
    from meteorfall.dynamics import sphere_shape_density_coefficient

    sphere_k = sphere_shape_density_coefficient(3500.0)
    release = {"stones": {"bulk_density_kg_m3": 3500.0, "ablation_coefficient": 5e-9}}
    config = {"monte_carlo": {"fragment_drag_factor_sphere": [1.0, 2.0]}, "dark_flight_release": release}
    assert mf.Case("test", config)._stones(release).drag_factor_range == pytest.approx((1.0, 2.0))  # sphere K
    release["stones"]["shape_density_coefficient"] = 1.6 * sphere_k
    assert mf.Case("test", config)._stones(release).drag_factor_range == pytest.approx((1.0 / 1.6, 2.0 / 1.6))


def test_old_fragment_drag_key_warns_and_both_keys_are_an_error():
    case = mf.Case("test", {"monte_carlo": {"fragment_drag_factor": [0.67, 1.33]}})
    with pytest.warns(UserWarning, match="fragment_drag_factor_sphere"):
        uncertainty = case.fall_uncertainty(())
    assert uncertainty.fragment_drag_factor == (0.67, 1.33) and uncertainty.fragment_drag_factor_sphere is None
    both = mf.Case("test", {"monte_carlo": {"fragment_drag_factor": [1.0, 2.0], "fragment_drag_factor_sphere": [1.0, 2.0]}})
    with pytest.raises(ValueError, match="not both"):
        both.fall_uncertainty(())
