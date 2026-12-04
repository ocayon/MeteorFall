"""Read a WMPL trajectory report into the inputs of a fall.

The Western Meteor Physics Library (WMPL, Vida et al.) solves fireball trajectories from several cameras and
writes a text report (``<YYYYMMDD_hhmmss>_report.txt``). Networks and fall papers publish these reports. This
module reads what MeteorFall needs from one:

* the begin and end points of the trajectory and the time of the begin point;
* the radiant, apparent and ground-fixed, as azimuth and elevation at the begin point, and the initial speed,
  with their one-sigma errors;
* WMPL's own orbit, for comparison.

**Heights.** Since May 2019 WMPL gives heights above the EGM96 geoid (mean sea level); MeteorFall works above
the WGS84 ellipsoid. Reports since April 2024 print both (``Ht MSL``, ``Ht WGS84``) and the WGS84 one is used.
Older reports print one ``Ht``, whose datum their Notes state ("Height (m) is in the EGM96 datum"; reports
before 28 May 2019 say WGS84, though from 3 May 2019 the values were already EGM96). EGM96 heights are moved to
the ellipsoid by adding the geoid height N of each point (:func:`on_ellipsoid`, GeographicLib's GeoidEval).

The Global Meteor Network publishes no per-event reports, only trajectory summaries: one row per meteor,
with the same WMPL solution (``globalmeteornetwork.org/data/traj_summary_data/``, CC BY 4.0).
:func:`read_gmn_summary` reads one row of such a summary into the same :class:`WmplReport`.

:func:`case_entries` turns these into the ``observation``, ``trajectory_uncertainty`` and ``reference_orbit``
entries of a ``case.json``; ``scripts/import_wmpl.py`` writes them into a fall's folder.
"""

from dataclasses import dataclass, replace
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
        height_datum (str): "WGS84" (above the ellipsoid) or "EGM96" (above the geoid, mean sea level).
        geoid_heights_m (tuple[float, float] | None): Geoid heights N added at the begin and end points, if the
            heights were moved from EGM96 to WGS84 (:func:`on_ellipsoid`).
        heights (str): A note on the heights for the case's source notes (empty if nothing to add).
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
    height_datum: str = "WGS84"
    geoid_heights_m: tuple[float, float] | None = None
    heights: str = ""
    radiant: str = "apparent, ground-fixed"


def _section(text: str, title: str) -> str:
    start = text.find(title)
    if start < 0:
        raise ValueError(f"WMPL report has no section {title!r}")
    end = text.find("\n\n", start)
    section = text[start : end if end > 0 else len(text)]
    # the begin, end and lowest points follow each other without a blank line: stop at the next one
    return re.split(r"\n(?=\S[^\n]*point on the trajectory:)", section)[0]


def _value(section: str, name: str) -> tuple[float, float]:
    """The value and its +/- sigma of ``name = value +/- sigma`` (sigma 0 if absent or nan)."""
    match = re.search(rf"^\s*{re.escape(name)}\s*=\s*({_NUMBER})(?:\s*\+/-\s*({_NUMBER}|nan))?", section, re.MULTILINE)
    if match is None:
        raise ValueError(f"WMPL report: no {name!r} in\n{section[:200]}")
    sigma = match.group(2)
    return float(match.group(1)), (0.0 if sigma in (None, "nan") else float(sigma))


def _first(section: str, *names: str) -> tuple[float, float]:
    """The first of ``names`` present in the section (labels changed in WMPL's 2024 reports)."""
    for name in names[:-1]:
        try:
            return _value(section, name)
        except ValueError:
            pass
    return _value(section, names[-1])


def _point(section: str, legacy_datum: str) -> tuple[tuple[float, float, float], str]:
    """Latitude, longitude, height of a point, and the datum of the height."""
    lat, lon = _first(section, "Lat (+N)", "Lat")[0], _first(section, "Lon (+E)", "Lon")[0]
    for name, datum in (("Ht WGS84", "WGS84"), ("Ht MSL", "EGM96"), ("Ht", legacy_datum)):
        try:
            return (lat, lon, _value(section, name)[0]), datum
        except ValueError:
            pass
    raise ValueError(f"WMPL report: no height in\n{section[:200]}")


def _legacy_datum(text: str) -> str:
    """Datum of the single ``Ht`` of a report before 2024, from its Notes (EGM96 if they do not say)."""
    if "are WGS84 coordinates of each point" in text:  # reports before 28 May 2019
        return "WGS84"
    return "EGM96"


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
    legacy = _legacy_datum(text)
    begin, begin_datum = _point(_section(text, "Begin point on the trajectory:"), legacy)
    end, end_datum = _point(_section(text, "End point on the trajectory:"), legacy)
    if begin_datum != end_datum:
        raise ValueError(f"WMPL report: begin height in {begin_datum}, end height in {end_datum}")
    return WmplReport(
        path=Path(path),
        reference_time_utc=datetime.fromisoformat(time.group(1)),
        begin=begin,
        end=end,
        azimuth_deg=_value(ground, "Azimuth"),
        elevation_deg=_value(ground, "Elevation"),
        initial_speed_m_s=(speed * 1000.0, speed_sigma * 1000.0),
        orbit=orbit,
        height_datum=begin_datum,
    )


def on_ellipsoid(report: WmplReport, geoid=None) -> WmplReport:
    """The report with its heights above the WGS84 ellipsoid.

    Args:
        report (WmplReport): The report.
        geoid (callable): ``geoid(lat_deg, lon_deg)``, the EGM96 geoid height N [m] (default: GeographicLib's
            GeoidEval web service, :func:`meteorfall.terrain.geoid_height_egm96`). Called only for EGM96 heights.

    Returns:
        WmplReport: Unchanged if already WGS84; else with N added at the begin and end points.
    """
    if report.height_datum == "WGS84":
        return report
    if geoid is None:
        from .terrain import geoid_height_egm96 as geoid
    (lat0, lon0, h0), (lat1, lon1, h1) = report.begin, report.end
    n0, n1 = float(geoid(lat0, lon0)), float(geoid(lat1, lon1))
    return replace(report, begin=(lat0, lon0, round(h0 + n0, 3)), end=(lat1, lon1, round(h1 + n1, 3)),
                   height_datum="WGS84", geoid_heights_m=(n0, n1))  # fmt: skip


def case_entries(report: WmplReport, ground_height_m: float = 0.0, geoid=None) -> dict:
    """``observation``, ``trajectory_uncertainty`` and ``reference_orbit`` entries for a ``case.json``.

    Args:
        report (WmplReport): The report.
        ground_height_m (float): Flat ground height used where there is no terrain [m above the ellipsoid].
        geoid (callable): Geoid heights for EGM96 heights (see :func:`on_ellipsoid`).

    Returns:
        dict: The three entries, each with its source; heights above the WGS84 ellipsoid.
    """
    report = on_ellipsoid(report, geoid)
    cite = report.source or f"WMPL trajectory report {report.path.name}"
    lat0, lon0, h0 = report.begin
    lat1, lon1, h1 = report.end
    heights = "heights above the WGS84 ellipsoid"
    if report.geoid_heights_m is not None:
        heights += (": the EGM96 heights of the source plus the geoid height N, {:+.2f} m at the begin and {:+.2f} m "
                    "at the end point (GeographicLib)").format(*report.geoid_heights_m)  # fmt: skip
    if report.heights:
        heights += f"; {report.heights}"
    return {
        "observation": {
            "source": f"{cite}: begin and end points ({heights}), "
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
    of its heights nor whether ``Azim``/``Elev`` are the ground-fixed radiant. The heights are taken as EGM96,
    as WMPL's own (since 2019), and the angles as a report's; the case's source notes say so.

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
        height_datum="EGM96",
        heights="the summary does not state the datum of its heights; taken as EGM96, as WMPL gives them since 2019",
        radiant="azimuth and elevation of the summary; it does not state whether ground-fixed",
    )


def gmn_summary_excerpt(path: Path, trajectory_id: str) -> str:
    """The header and the row of one trajectory of a GMN summary, to keep in the fall's folder as its source."""
    header, row = _gmn_find(Path(path), trajectory_id)
    return "\n".join([*header, row]) + "\n"


@dataclass(frozen=True)
class GmnRow:
    """The main entries of one row of a GMN trajectory summary, for finding a fireball among the rows.

    Attributes:
        trajectory_id (str): Unique trajectory identifier (for ``import_wmpl.py --gmn-id``).
        begin_utc (datetime): Time of the first point.
        begin (tuple[float, float, float]): First point: latitude, longitude [deg], height [km].
        end (tuple[float, float, float]): Last point.
        speed_km_s (float): Initial speed [km/s].
        peak_magnitude (float): Peak absolute magnitude.
        stations (tuple[str, ...]): Participating stations.
        source (str): File the row was read from ("" if not known).
    """

    trajectory_id: str
    begin_utc: datetime
    begin: tuple[float, float, float]
    end: tuple[float, float, float]
    speed_km_s: float
    peak_magnitude: float
    stations: tuple[str, ...]
    source: str = ""


def read_gmn_rows(text: str, source: str = "") -> list[GmnRow]:
    """All rows of a GMN trajectory summary (daily, monthly or yearly), with their main entries; ``source`` names
    the file."""
    lines = text.splitlines()
    columns = _gmn_columns([line for line in lines if line.startswith("#")])

    def index(name: str, unit: str | None = None) -> int:
        for k, (n, u) in enumerate(columns):
            if n == name and (unit is None or u == unit):
                return k
        raise ValueError(f"GMN summary: no column {name!r}")

    k_time, k_speed, k_peak = index("Beginning", "UTC Time"), index("Vinit"), index("Peak")
    k_begin = [index(name) for name in ("LatBeg", "LonBeg", "HtBeg")]
    k_end = [index(name) for name in ("LatEnd", "LonEnd", "HtEnd")]
    rows = []
    for line in lines:
        if line.startswith("#") or not line.strip():
            continue
        v = [c.strip() for c in line.split(";")]
        if len(v) < len(columns):
            continue
        rows.append(GmnRow(
            trajectory_id=v[0],
            begin_utc=datetime.fromisoformat(v[k_time]),
            begin=tuple(_gmn_float(v[k]) for k in k_begin),
            end=tuple(_gmn_float(v[k]) for k in k_end),
            speed_km_s=_gmn_float(v[k_speed]),
            peak_magnitude=_gmn_float(v[k_peak]),
            stations=tuple(s for s in v[-1].split(",") if s),
            source=source,
        ))  # fmt: skip
    return rows
