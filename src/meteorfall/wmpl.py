"""Read a WMPL trajectory report into the inputs of a fall.

The Western Meteor Physics Library (WMPL, Vida et al.) solves fireball trajectories from several cameras and
writes a text report (``<YYYYMMDD_hhmmss>_report.txt``). Networks and fall papers publish these reports. This
module reads what MeteorFall needs from one:

* the begin and end points of the trajectory (heights above the WGS84 ellipsoid) and the time of the begin point;
* the radiant, apparent and ground-fixed, as azimuth and elevation at the begin point, and the initial speed,
  with their one-sigma errors;
* WMPL's own orbit, for comparison.

The Global Meteor Network publishes no per-event reports, only trajectory summaries: one row per meteor,
with the same WMPL solution (``globalmeteornetwork.org/data/traj_summary_data/``, CC BY 4.0).
:func:`read_gmn_summary` reads one row of such a summary into the same :class:`WmplReport`.

:func:`case_entries` turns these into the ``observation``, ``trajectory_uncertainty`` and ``reference_orbit``
entries of a ``case.json``; ``scripts/import_wmpl.py`` writes them into a fall's folder.
"""

from dataclasses import dataclass
from datetime import datetime
import math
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
        source (str): How the case cites it (default: "WMPL trajectory report <file name>").
        heights (str): What the heights are, for the case's source notes.
        radiant (str): Which radiant the azimuth and elevation are, for the case's source notes.
    """

    path: Path
    reference_time_utc: datetime
    begin: tuple[float, float, float]
    end: tuple[float, float, float]
    azimuth_deg: tuple[float, float]
    elevation_deg: tuple[float, float]
    initial_speed_m_s: tuple[float, float]
    orbit: dict[str, tuple[float, float]]
    source: str = ""
    heights: str = "heights above the WGS84 ellipsoid"
    radiant: str = "apparent, ground-fixed"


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
    cite = report.source or f"WMPL trajectory report {report.path.name}"
    lat0, lon0, h0 = report.begin
    lat1, lon1, h1 = report.end
    return {
        "observation": {
            "source": f"{cite}: begin and end points ({report.heights}), "
                      f"time of the begin point, initial speed and radiant ({report.radiant})",
            "epoch_utc": report.reference_time_utc.isoformat(),
            "start": {"lat_deg": lat0, "lon_deg": lon0, "height_m": h0},
            "end": {"lat_deg": lat1, "lon_deg": lon1, "height_m": h1},
            "entry_speed_m_s": report.initial_speed_m_s[0],
            "radiant": {"source": f"{cite}, radiant ({report.radiant}) at the begin point",
                        "azimuth_deg": report.azimuth_deg[0], "elevation_deg": report.elevation_deg[0],
                        "at": "start"},  # fmt: skip
            "ground_height_m": ground_height_m,
            "ground_height_note": "Flat ground only where there is no terrain; the terrain grid replaces it.",
        },
        "trajectory_uncertainty": {
            "source": f"{cite}: one-sigma errors of the radiant and initial speed",
            "slope_deg": report.elevation_deg[1],
            "azimuth_deg": report.azimuth_deg[1],
            "speed_m_s": report.initial_speed_m_s[1],
        },
        "reference_orbit": {"source": f"{cite} (WMPL's own orbit)", **{k: list(v) for k, v in report.orbit.items()}},
    }


# GMN trajectory summaries -------------------------------------------------------------------

_GMN_ORBIT = (("a", "a"), ("e", "e"), ("i", "i"), ("raan", "node"), ("argp", "peri"), ("q", "q"), ("Q", "Q"),
              ("T_J", "TisserandJ"))  # fmt: skip


def _gmn_find(path: Path, trajectory_id: str) -> tuple[list[str], str]:
    """The comment (header) lines of a GMN summary and the row of one trajectory."""
    header = []
    with open(path, encoding="utf-8", errors="replace") as file:
        for line in file:
            if line.startswith("#"):
                header.append(line.rstrip("\n"))
            elif line.split(";", 1)[0].strip() == trajectory_id:
                return header, line.rstrip("\n")
    raise ValueError(f"no trajectory {trajectory_id!r} in {path}")


def _gmn_columns(header: list[str]) -> list[tuple[str, str]]:
    """(name, unit) of each column, from the two header lines that start the table."""
    rows = [line.lstrip("#") for line in header if line.strip("# ")]
    start = next((k for k, line in enumerate(rows) if "Unique trajectory" in line), None)
    if start is None or start + 1 >= len(rows):
        raise ValueError("GMN summary: no column header ('Unique trajectory ...')")
    names, units = ([c.strip() for c in line.split(";")] for line in rows[start : start + 2])
    return list(zip(names, units))


def _gmn_float(text: str) -> float:
    try:
        return float(text)
    except ValueError:  # "None" or empty
        return math.nan


def read_gmn_summary(path: Path, trajectory_id: str) -> WmplReport:
    """Read one trajectory from a GMN trajectory summary (daily, monthly or yearly file).

    Columns are found by their header names, so the reader does not depend on their order. Heights [km] and
    speeds [km/s] are converted to SI; a missing or nan sigma becomes 0. The summary states neither the datum
    of its heights nor whether ``Azim``/``Elev`` are the ground-fixed radiant; they are used as the report's
    values would be, and the case's source notes say so.

    Args:
        path (Path): ``traj_summary_*.txt``.
        trajectory_id (str): Unique trajectory identifier, the first column (e.g. ``20261114002748_QGcmG``).

    Returns:
        WmplReport: Begin and end points, radiant, speed and orbit of that trajectory.
    """
    header, row = _gmn_find(Path(path), trajectory_id)
    columns = _gmn_columns(header)
    values = [c.strip() for c in row.split(";")]

    def index(name: str, unit: str | None = None) -> int:
        for k, (n, u) in enumerate(columns):
            if n == name and (unit is None or u == unit):
                return k
        raise ValueError(f"GMN summary: no column {name!r}")

    def value(name: str) -> tuple[float, float]:
        k = index(name)
        sigma = _gmn_float(values[k + 1]) if columns[k + 1][0] == "+/-" else math.nan
        return _gmn_float(values[k]), (sigma if math.isfinite(sigma) else 0.0)

    def point(suffix: str) -> tuple[float, float, float]:
        return value(f"Lat{suffix}")[0], value(f"Lon{suffix}")[0], round(value(f"Ht{suffix}")[0] * 1000.0, 3)

    speed, speed_sigma = value("Vinit")
    return WmplReport(
        path=Path(path),
        reference_time_utc=datetime.fromisoformat(values[index("Beginning", "UTC Time")]),
        begin=point("Beg"),
        end=point("End"),
        azimuth_deg=value("Azim +E"),
        elevation_deg=value("Elev"),
        initial_speed_m_s=(round(speed * 1000.0, 3), round(speed_sigma * 1000.0, 3)),
        orbit={key: value(name) for key, name in _GMN_ORBIT},
        source=f"GMN trajectory summary {Path(path).name}, trajectory {trajectory_id} (CC BY 4.0)",
        heights="heights as given; the summary does not state their datum",
        radiant="azimuth and elevation of the summary; it does not state whether ground-fixed",
    )


def gmn_summary_excerpt(path: Path, trajectory_id: str) -> str:
    """The header and the row of one trajectory of a GMN summary, to keep in the fall's folder as its source."""
    header, row = _gmn_find(Path(path), trajectory_id)
    return "\n".join([*header, row]) + "\n"
