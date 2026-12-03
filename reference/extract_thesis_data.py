"""Extract the Hamburg inputs and thesis results into compact files under data/.

Sources:
    * GFS wind subset: the ``wind_subset`` saved by
      ``reference/matlab/make_reference.m`` (the 17x17-point box around the
      end of the luminous trajectory that the thesis code cut from the
      0.5 deg GFS analyses of 2018-01-17 00 and 06 UT).
    * Baseline Monte Carlo results: the 96 runs saved by the thesis code in
      ``PROGRAMA/HamburgMeteorite/results/no_sens`` (thesis Table 5).

Usage:
    python reference/extract_thesis_data.py [--programa D:/TFG/PROGRAMA]
"""

import argparse
from pathlib import Path

import numpy as np
from scipy.io import loadmat

from meteorfall import GfsWindSubset, hamburg_2018_data_dir


def extract_wind(reference_dir: Path, out_path: Path) -> None:
    """Save the GFS subset used by the thesis as ``.npz``."""
    wind = loadmat(reference_dir / "quick.mat", squeeze_me=True, struct_as_record=False)["wind_subset"]
    subset = GfsWindSubset(
        lon_deg=np.asarray(wind.lon_val, dtype=float),
        lat_deg=np.asarray(wind.lat_val, dtype=float),
        pressure_pa=np.asarray(wind.p_val, dtype=float),
        pressure_vertical_pa=np.asarray(wind.pvert_val, dtype=float),
        east=(np.asarray(wind.wind_u1, dtype=float), np.asarray(wind.wind_u2, dtype=float)),
        north=(np.asarray(wind.wind_v1, dtype=float), np.asarray(wind.wind_v2, dtype=float)),
        vertical=(np.asarray(wind.wind_vert1, dtype=float), np.asarray(wind.wind_vert2, dtype=float)),
        time_first_s=float(wind.t_first),
        time_second_s=float(wind.t_second),
        time_event_s=float(wind.t_0),
    )
    subset.save(out_path)
    print(f"wrote {out_path}")


def extract_monte_carlo_runs(results_dir: Path, out_path: Path) -> None:
    """Save the impacts of all saved runs as flat arrays with a run index."""
    columns = {"run": [], "lat_deg": [], "lon_deg": [], "mass_kg": [], "speed_m_s": [], "time_s": []}
    n_breakups = []
    run_ids = sorted(int(p.stem.split("_")[1]) for p in results_dir.glob("sim_*.mat"))
    for run_id in run_ids:
        end = loadmat(results_dir / f"sim_{run_id}.mat", squeeze_me=True, struct_as_record=False)["END"]
        masses = np.atleast_1d(end.mf).astype(float)
        columns["run"].extend([run_id] * masses.size)
        columns["lat_deg"].extend(np.atleast_1d(end.latf))
        columns["lon_deg"].extend(np.atleast_1d(end.lonf))
        columns["mass_kg"].extend(masses)
        columns["speed_m_s"].extend(np.atleast_1d(end.v_e))
        columns["time_s"].extend(np.atleast_1d(end.t_end))
        n_breakups.append(int(end.n_frag))
    np.savez_compressed(
        out_path,
        run_ids=np.array(run_ids),
        n_breakups=np.array(n_breakups),
        **{k: np.asarray(v, dtype=float if k != "run" else int) for k, v in columns.items()},
    )
    print(f"wrote {out_path} ({len(run_ids)} runs, {len(columns['run'])} fragments)")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--programa", type=Path, default=Path("D:/TFG/PROGRAMA"), help="thesis PROGRAMA folder")
    args = parser.parse_args()

    data_dir = hamburg_2018_data_dir()
    extract_wind(data_dir / "matlab_reference", data_dir / "gfs_wind_subset_20180117.npz")
    extract_monte_carlo_runs(
        args.programa / "HamburgMeteorite" / "results" / "no_sens", data_dir / "thesis_baseline_runs.npz"
    )


if __name__ == "__main__":
    main()
