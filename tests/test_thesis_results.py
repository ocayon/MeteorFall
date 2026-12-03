"""Monte Carlo statistics against the 96 baseline runs saved by the thesis code (Table 5)."""

import numpy as np
import pytest

import meteorfall as mf

pytestmark = pytest.mark.slow

N_RUNS = 33


def per_run_statistics(run_index, n_breakups, lat, lon, mass) -> dict[str, np.ndarray]:
    runs = np.unique(run_index)
    return {
        "n_ground": np.array([np.sum(run_index == r) for r in runs], dtype=float),
        "n_breakups": np.asarray(n_breakups, dtype=float),
        "mean_mass": np.array([mass[run_index == r].mean() for r in runs]),
        "mean_lat": np.array([lat[run_index == r].mean() for r in runs]),
        "mean_lon": np.array([lon[run_index == r].mean() for r in runs]),
    }


@pytest.fixture(scope="module")
def thesis_statistics(thesis_runs_path):
    data = np.load(thesis_runs_path)
    return per_run_statistics(data["run"], data["n_breakups"], data["lat_deg"], data["lon_deg"], data["mass_kg"])


@pytest.fixture(scope="module")
def port_statistics(observation, properties, atmosphere, wind):
    results = mf.run_monte_carlo(observation, properties, atmosphere, wind, n_runs=N_RUNS, seed=2020)
    run_index = np.concatenate([np.full(len(r.ground_records), i) for i, r in enumerate(results)])
    points = np.concatenate([r.impact_points for r in results])
    masses = np.concatenate([r.impact_masses for r in results])
    return per_run_statistics(run_index, [r.n_breakups for r in results], points[:, 0], points[:, 1], masses)


@pytest.mark.parametrize("metric", ["n_ground", "n_breakups", "mean_mass", "mean_lat", "mean_lon"])
def test_monte_carlo_mean_agrees_with_thesis(thesis_statistics, port_statistics, metric):
    """Difference of means within 4 standard errors (Welch)."""
    a, b = thesis_statistics[metric], port_statistics[metric]
    standard_error = np.sqrt(a.var(ddof=1) / a.size + b.var(ddof=1) / b.size)
    assert abs(a.mean() - b.mean()) < 4.0 * standard_error


def test_table_5_values(thesis_statistics):
    """The saved runs are the ones behind thesis Table 5."""
    assert thesis_statistics["n_ground"].mean() == pytest.approx(182, abs=0.5)
