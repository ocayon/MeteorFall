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

