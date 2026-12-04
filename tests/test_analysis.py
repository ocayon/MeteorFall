"""The end-to-end analysis of a fall: results, figures, saved files and the report (quick settings)."""

import json

import numpy as np
import pytest

import meteorfall as mf
from meteorfall.analysis import FIGURES, AnalysisOptions, make_figures, render_report, run_analysis, save_results
from meteorfall.case import check_inputs

QUICK = AnalysisOptions(quick=True, fetch=False, animation=False, clones=500)


@pytest.mark.slow
@pytest.mark.parametrize("fall, mode", [("hamburg_2018", "full flight"), ("novo_mesto_2020", "dark flight from release")])
def test_analysis_writes_report_figures_and_results(tmp_path, fall, mode):
    analysis = run_analysis(mf.load_case(fall), QUICK, log=lambda *_: None)
    assert analysis.mode == mode
    assert len(analysis.results) == 4 and analysis.representative in range(4)

    figures = make_figures(analysis, tmp_path / "figures", log=lambda *_: None)
    assert set(figures) == set(FIGURES) - {"approach"}
    assert all(path.stat().st_size > 10_000 for path in figures.values())

    paths = save_results(analysis, tmp_path)
    with np.load(paths["results"]) as data:
        assert data["impact_mass_kg"].size == data["impact_run"].size > 0
        assert data["orbit_clone_a_au"].size == 500
    summary = json.loads(paths["summary"].read_text(encoding="utf-8"))
    assert summary["fall"] == fall and summary["orbit"]["neo_group"] == "Apollo"

    report = render_report(analysis, figures)
    for heading in ("## Summary", "## 1. The Fireball", "## 3. Strewn Field", "## 4. Recovered Meteorites",
                    "## 5. Orbit", "## 6. Origin", "## 7. Material", "## 9. Inputs and Data"):  # fmt: skip
        assert heading in report
    assert "${" not in report  # every placeholder filled
    assert "figures/strewn_field.png" in report and "figures/approach.gif" not in report


def test_minimum_inputs():
    case = mf.load_case("hamburg_2018")
    minimal = mf.Case(name="hamburg_2018", config={key: case.config[key] for key in ("title", "observation")})
    absent = check_inputs(minimal)
    assert any(line.startswith("no meteoroid") for line in absent)
    assert not any(line.startswith("no dark_flight_release") for line in check_inputs(case))  # not needed with a meteoroid
    broken = mf.Case(name="hamburg_2018", config={"title": "x", "observation": {"epoch_utc": "2018-01-17T01:08:29"}})
    with pytest.raises(ValueError, match="required inputs"):
        check_inputs(broken)


def test_orbit_only_needs_no_wind_or_terrain(monkeypatch, tmp_path):
    def no_download(*args, **kwargs):
        raise AssertionError("the orbit alone needs no ERA5 or terrain")

    monkeypatch.setattr("meteorfall.case.ensure_inputs", no_download)
    case = mf.load_case("hamburg_2018")
    observation = {k: v for k, v in case.config["observation"].items() if k != "ground_height_m"}  # defaults to 0
    minimal = mf.Case(name="hamburg_2018", config={"title": "x", "observation": observation,
                                                   "trajectory_uncertainty": case.config["trajectory_uncertainty"]})  # fmt: skip
    assert minimal.observation.ground_height_m == 0.0
    analysis = run_analysis(minimal, AnalysisOptions(quick=True, animation=False, clones=200), log=lambda *_: None)
    assert analysis.mode == "orbit only" and analysis.winds == () and analysis.terrain is None
    report = render_report(analysis, make_figures(analysis, tmp_path, log=lambda *_: None))
    assert "${" not in report and "ERA5 contains" not in report
