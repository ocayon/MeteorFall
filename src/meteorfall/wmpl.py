"""Read a WMPL trajectory report into the inputs of a fall.

The Western Meteor Physics Library (WMPL, Vida et al.) solves fireball trajectories from several cameras and
writes a text report (``<YYYYMMDD_hhmmss>_report.txt``). Networks and fall papers publish these reports. This
module reads what MeteorFall needs from one:

* the begin and end points of the trajectory (heights above the WGS84 ellipsoid) and the time of the begin point;
* the radiant, apparent and ground-fixed, as azimuth and elevation at the begin point, and the initial speed,
  with their one-sigma errors;
* WMPL's own orbit, for comparison.

:func:`case_entries` turns these into the ``observation``, ``trajectory_uncertainty`` and ``reference_orbit``
entries of a ``case.json``; ``scripts/import_wmpl.py`` writes them into a fall's folder.
"""

from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
import re

_NUMBER = r"[-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?"


@dataclass(frozen=True)
class WmplReport:
    """What MeteorFall reads from a WMPL trajectory report.

    Attributes:
        path (Path): The report.
        reference_time_utc (datetime): Time of the reference (begin) point, UTC.
        begin (tuple[float, float, float]): Latitude [deg], longitude [deg] and height [m] of the begin point.
        end (tuple[float, float, float]): The same for the end point.
        azimuth_deg (tuple[float, float]): Radiant azimuth from north through east, apparent ground-fixed, and its sigma.
        elevation_deg (tuple[float, float]): Radiant elevation, apparent ground-fixed, and its sigma.
        initial_speed_m_s (tuple[float, float]): Initial speed, ground-fixed, and its sigma [m/s].
        orbit (dict[str, tuple[float, float]]): WMPL's orbit (a, e, i, raan, argp, q, Q, T_J) with sigmas.
    """

    path: Path
    reference_time_utc: datetime
    begin: tuple[float, float, float]
    end: tuple[float, float, float]
    azimuth_deg: tuple[float, float]
    elevation_deg: tuple[float, float]
    initial_speed_m_s: tuple[float, float]
    orbit: dict[str, tuple[float, float]]


def _section(text: str, title: str) -> str:
    start = text.find(title)
    if start < 0:
        raise ValueError(f"WMPL report has no section {title!r}")
    end = text.find("\n\n", start)
    return text[start : end if end > 0 else len(text)]


def _value(section: str, name: str) -> tuple[float, float]:
    """The value and its +/- sigma of ``name = value +/- sigma`` (sigma 0 if absent or nan)."""
    match = re.search(rf"^\s*{re.escape(name)}\s*=\s*({_NUMBER})(?:\s*\+/-\s*({_NUMBER}|nan))?", section, re.MULTILINE)
    if match is None:
        raise ValueError(f"WMPL report: no {name!r} in\n{section[:200]}")
    sigma = match.group(2)
    return float(match.group(1)), (0.0 if sigma in (None, "nan") else float(sigma))


def _point(section: str) -> tuple[float, float, float]:
    return _value(section, "Lat")[0], _value(section, "Lon")[0], _value(section, "Ht")[0]


def read_wmpl_report(path: Path) -> WmplReport:
    """Read a WMPL trajectory report.

    Args:
        path (Path): ``*_report.txt`` written by WMPL's trajectory solver.

    Returns:
        WmplReport: Begin and end points, radiant, speed and orbit.
    """
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    reference = _section(text, "Reference point on the trajectory:")
    time = re.search(r"Time:\s*(\d{4}-\d\d-\d\d \d\d:\d\d:\d\d(?:\.\d+)?)", reference)
    if time is None:
        raise ValueError("WMPL report: no time of the reference point")
    ground = _section(text, "Radiant (apparent ground-fixed")
    orbit_section = _section(text, "Orbit:")
    orbit = {}
    for key, name in (("a", "a"), ("e", "e"), ("i", "i"), ("raan", "node"), ("argp", "peri"), ("q", "q"), ("Q", "Q"),
                      ("T_J", "Tj")):  # fmt: skip
        try:
            orbit[key] = _value(orbit_section, name)
        except ValueError:
            pass
    speed, speed_sigma = _value(ground, "Vinit")
    return WmplReport(
        path=Path(path),
        reference_time_utc=datetime.fromisoformat(time.group(1)),
        begin=_point(_section(text, "Begin point on the trajectory:")),
        end=_point(_section(text, "End point on the trajectory:")),
        azimuth_deg=_value(ground, "Azimuth"),
        elevation_deg=_value(ground, "Elevation"),
        initial_speed_m_s=(speed * 1000.0, speed_sigma * 1000.0),
        orbit=orbit,
    )


def case_entries(report: WmplReport, ground_height_m: float = 0.0) -> dict:
    """``observation``, ``trajectory_uncertainty`` and ``reference_orbit`` entries for a ``case.json``.

    Args:
        report (WmplReport): The report.
        ground_height_m (float): Flat ground height used where there is no terrain [m].

    Returns:
        dict: The three entries, each with its source.
    """
    name = report.path.name
    lat0, lon0, h0 = report.begin
    lat1, lon1, h1 = report.end
    return {
        "observation": {
            "source": f"WMPL trajectory report {name}: begin and end points (heights above the WGS84 ellipsoid), "
                      "time of the begin point, initial speed and radiant (apparent, ground-fixed)",
            "epoch_utc": report.reference_time_utc.isoformat(),
            "start": {"lat_deg": lat0, "lon_deg": lon0, "height_m": h0},
            "end": {"lat_deg": lat1, "lon_deg": lon1, "height_m": h1},
            "entry_speed_m_s": report.initial_speed_m_s[0],
            "radiant": {"source": f"WMPL report {name}, radiant (apparent ground-fixed) at the begin point",
                        "azimuth_deg": report.azimuth_deg[0], "elevation_deg": report.elevation_deg[0],
                        "at": "start"},  # fmt: skip
            "ground_height_m": ground_height_m,
            "ground_height_note": "Flat ground only where there is no terrain; the terrain grid replaces it.",
        },
        "trajectory_uncertainty": {
            "source": f"WMPL report {name}: one-sigma errors of the ground-fixed radiant and initial speed",
            "slope_deg": report.elevation_deg[1],
            "azimuth_deg": report.azimuth_deg[1],
            "speed_m_s": report.initial_speed_m_s[1],
        },
        "reference_orbit": {"source": f"WMPL report {name} (WMPL's own orbit)", **{k: list(v) for k, v in report.orbit.items()}},
    }
