"""Independent observations of a screened fireball: satellite light curves and weather radar.

A CNEOS record (:mod:`meteorfall.screening`) gives a point, a velocity and an energy, and its mass from that energy
is several times too high for small events. Two public sources observe the same fireballs by other means, and
both can be searched automatically:

* **GLM bolides.** The Geostationary Lightning Mappers on the GOES weather satellites see bright fireballs over
  the Americas and the Pacific (from 2017). NASA publishes the vetted detections, each with a light curve: time,
  position and energy received at the satellite (``neo-bolide.ndc.nasa.gov``). :func:`fetch_glm_bolides` reads
  all of them, :func:`match_glm` finds a fireball among them.
* **NEXRAD weather radar.** Falling meteorites show up in Doppler weather radar during their dark flight, which
  tests directly whether anything fell and where (Fries & Fries 2010; 34 recovered falls by 2024). The US network's
  raw (Level II) volume scans are open on AWS (``unidata-nexrad-level2``). :func:`nexrad_sites_near` finds the
  radars within range of a fall, :func:`nexrad_scans` the scans during the dark flight. Looking for the meteorites
  in the scans is left to a person.

A third source gives a trajectory rather than a check:

* **Global Meteor Network.** GMN solves its multi-station meteors with WMPL and publishes one summary file a day
  (from December 2018; ``globalmeteornetwork.org/data/traj_summary_data/daily/``, CC BY 4.0). :func:`gmn_rows_near`
  reads the files around a date, :func:`match_gmn` finds a fireball among their rows, and
  ``scripts/import_wmpl.py --gmn-id`` turns a match into a case. The summaries seem to hold few meteorite droppers
  (docs/cases.md), so a match is a bonus, not the rule.
* **UK Meteor Network.** UKMON's API lists the multi-station events of a day and, for each, the WMPL solution with a
  page that holds the full WMPL report (``api.ukmeteors.co.uk``, CC BY 4.0). :func:`match_ukmon` finds a fireball
  among them, and the report goes straight into ``scripts/import_wmpl.py``. These solutions are automatic: for
  Winchcombe (2021) the UKMON report has the slope right (42.6 deg against 41.9 deg) but the speed 5 km/s too high
  (18.7 against 13.5-13.9 km/s, McMullan et al. 2024), so a match is checked before it is used.
"""

from dataclasses import dataclass, field
from datetime import datetime, timedelta, timezone
import ast
import json
import math
import re
from pathlib import Path
import urllib.parse
import urllib.request

from .wmpl import GmnRow, read_gmn_rows

GLM_EVENTS = "https://neo-bolide.ndc.nasa.gov/service/event/public"
GLM_SITE = "https://neo-bolide.ndc.nasa.gov"
NEXRAD_SITES = "https://www.ncei.noaa.gov/access/homr/file/nexrad-stations.txt"
NEXRAD_BUCKET = "https://unidata-nexrad-level2.s3.amazonaws.com"
GMN_DAILY = "https://globalmeteornetwork.org/data/traj_summary_data/daily/"
GMN_CACHE = Path(__file__).resolve().parents[2] / "data" / "gmn"
UKMON_API = "https://api.ukmeteors.co.uk/matches"
UKMON_ARCHIVE = "https://archive.ukmeteors.co.uk"
EARTH_RADIUS_M = 6371.0e3
USER_AGENT = "meteorfall"

GLM_MATCH_S = 60.0
"""Largest time difference between a CNEOS record and a GLM detection of the same fireball [s]."""

GLM_MATCH_M = 300.0e3
"""Largest distance between their positions [m] (CNEOS gives the peak to 0.1 deg; GLM projects its detections
onto a reference ellipsoid above the ground, which moves them by tens of km for a fireball far off nadir)."""

GMN_MATCH_S = 60.0
"""Largest time difference between a CNEOS peak and the beginning of a GMN trajectory of the same fireball [s]."""

GMN_MATCH_M = 200.0e3
"""Largest distance between the CNEOS peak point and the begin or end point of the GMN trajectory [m] (a steep
dropper's GMN begin point is tens of km from its peak, a shallow one's over a hundred)."""

RADAR_RANGE_M = 300.0e3
"""Radars within this distance of a fall are listed (the range searched by the AMS's automated pipeline)."""


def distance_m(lat1_deg: float, lon1_deg: float, lat2_deg: float, lon2_deg: float) -> float:
    """Great-circle distance on a sphere of the Earth's mean radius [m]."""
    lat1, lat2 = math.radians(lat1_deg), math.radians(lat2_deg)
    dlat, dlon = lat2 - lat1, math.radians(lon2_deg - lon1_deg)
    h = math.sin(dlat / 2.0) ** 2 + math.cos(lat1) * math.cos(lat2) * math.sin(dlon / 2.0) ** 2
    return 2.0 * EARTH_RADIUS_M * math.asin(min(1.0, math.sqrt(h)))


def _get(url: str, timeout_s: float) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(request, timeout=timeout_s) as response:
        return response.read()


@dataclass(frozen=True)
class GlmBolide:
    """One published GLM bolide detection.

    Attributes:
        event_id (str): Identifier on the NASA bolide site.
        time_utc (datetime): Time of the first detection (UTC, naive).
        lat_deg (float): Latitude [deg].
        lon_deg (float): Longitude [deg].
        detected_by (str): Instruments, e.g. "GLM-16,GLM-17".
        light_curves (tuple[str, ...]): Paths of the light curves (CSV: time, position and energy received at the
            satellite) on the bolide site, one per instrument.
    """

    event_id: str
    time_utc: datetime
    lat_deg: float
    lon_deg: float
    detected_by: str
    light_curves: tuple[str, ...] = field(default_factory=tuple)

    @property
    def light_curve_urls(self) -> list[str]:
        return [GLM_SITE + path for path in self.light_curves]


def _paths(value) -> tuple[str, ...]:
    if value is None or value == "":
        return ()
    if isinstance(value, str):
        value = ast.literal_eval(value) if value.startswith("[") else [value]
    return tuple(str(v) for v in value)


def parse_glm(payload: dict) -> list[GlmBolide]:
    """Detections of a response of the NASA bolide site's event service.

    Args:
        payload (dict): Decoded JSON: ``success`` and ``data``.

    Returns:
        list[GlmBolide]: The published detections, in time order.
    """
    bolides = []
    for event in payload.get("data", []):
        if event.get("status", "PUBLISHED") != "PUBLISHED":
            continue
        bolides.append(
            GlmBolide(
                event_id=str(event["_id"]),
                time_utc=datetime.fromtimestamp(float(event["datetime"]) / 1e3, timezone.utc).replace(tzinfo=None),
                lat_deg=float(event["latitude"]),
                lon_deg=float(event["longitude"]),
                detected_by=str(event.get("detectedBy", "")),
                light_curves=_paths(event.get("csv")),
            )
        )
    return sorted(bolides, key=lambda b: b.time_utc)


def fetch_glm_bolides(timeout_s: float = 120.0) -> list[GlmBolide]:
    """All published GLM bolides (one download of about 30 MB)."""
    return parse_glm(json.loads(_get(GLM_EVENTS, timeout_s)))


def match_glm(time_utc: datetime, lat_deg: float, lon_deg: float, bolides: list[GlmBolide]) -> list[GlmBolide]:
    """The GLM detections within :data:`GLM_MATCH_S` and :data:`GLM_MATCH_M` of a fireball, nearest in time first."""
    found = [b for b in bolides if abs((b.time_utc - time_utc).total_seconds()) <= GLM_MATCH_S
             and distance_m(lat_deg, lon_deg, b.lat_deg, b.lon_deg) <= GLM_MATCH_M]  # fmt: skip
    return sorted(found, key=lambda b: abs((b.time_utc - time_utc).total_seconds()))


@dataclass(frozen=True)
class NexradSite:
    """A NEXRAD weather radar.

    Attributes:
        icao (str): Station identifier, e.g. "KOTX".
        name (str): Station name.
        lat_deg (float): Latitude [deg].
        lon_deg (float): Longitude [deg].
    """

    icao: str
    name: str
    lat_deg: float
    lon_deg: float


def parse_nexrad_sites(text: str) -> list[NexradSite]:
    """Radars of NCEI's fixed-width station list (``nexrad-stations.txt``): rows whose type includes NEXRAD."""
    lines = text.splitlines()
    rule = next(k for k, line in enumerate(lines) if line.startswith("-----"))
    spans = [(m.start(), m.end()) for m in re.finditer(r"-+", lines[rule])]
    names = [lines[rule - 1][a:b].strip() if b <= len(lines[rule - 1]) else lines[rule - 1][a:].strip() for a, b in spans]
    column = {name: span for name, span in zip(names, spans)}
    sites = []
    for line in lines[rule + 1:]:
        if not line.strip():
            continue
        def cell(name: str) -> str:
            a, b = column[name]
            return line[a:b + 1].strip()
        if "NEXRAD" not in cell("STNTYPE"):
            continue
        sites.append(NexradSite(cell("ICAO"), cell("NAME"), float(cell("LAT")), float(cell("LON"))))
    return sites


def fetch_nexrad_sites(timeout_s: float = 60.0) -> list[NexradSite]:
    """The NEXRAD radars, from NCEI's station list."""
    return parse_nexrad_sites(_get(NEXRAD_SITES, timeout_s).decode("utf-8", errors="replace"))


def nexrad_sites_near(lat_deg: float, lon_deg: float, sites: list[NexradSite],
                      max_distance_m: float = RADAR_RANGE_M) -> list[tuple[NexradSite, float]]:  # fmt: skip
    """Radars within ``max_distance_m`` of a point, nearest first, with their distances [m]."""
    near = [(site, distance_m(lat_deg, lon_deg, site.lat_deg, site.lon_deg)) for site in sites]
    return sorted([(s, d) for s, d in near if d <= max_distance_m], key=lambda pair: pair[1])


_SCAN = re.compile(r"(?P<icao>[A-Z0-9]{4})(?P<date>\d{8})_(?P<time>\d{6})(?:_V\d+)?(?:\.gz)?$")


def parse_scan_keys(xml: str) -> list[tuple[datetime, str]]:
    """Volume scans (time, key) of an S3 listing of the NEXRAD bucket; other files (e.g. ``_MDM``) are skipped."""
    scans = []
    for key in re.findall(r"<Key>([^<]+)</Key>", xml):
        match = _SCAN.search(key.rsplit("/", 1)[-1])
        if match:
            scans.append((datetime.strptime(match["date"] + match["time"], "%Y%m%d%H%M%S"), key))
    return scans


def nexrad_scans(icao: str, start_utc: datetime, end_utc: datetime, timeout_s: float = 60.0) -> list[str]:
    """URLs of a radar's Level II volume scans that start between two times (UTC).

    Args:
        icao (str): Station, e.g. "KOTX".
        start_utc (datetime): First time.
        end_utc (datetime): Last time.
        timeout_s (float): Network timeout [s].

    Returns:
        list[str]: Download URLs, in time order.
    """
    urls = []
    day = start_utc.date()
    while day <= end_utc.date():
        prefix = f"{day:%Y/%m/%d}/{icao}/"
        query = urllib.parse.urlencode({"list-type": "2", "prefix": prefix})
        xml = _get(f"{NEXRAD_BUCKET}/?{query}", timeout_s).decode("utf-8", errors="replace")
        urls += [f"{NEXRAD_BUCKET}/{key}" for time, key in parse_scan_keys(xml) if start_utc <= time <= end_utc]
        day += timedelta(days=1)
    return sorted(urls)


def parse_gmn_listing(html: str) -> dict[str, str]:
    """Daily GMN summary files of the folder listing, by date (YYYYMMDD -> file name)."""
    return {m.group(1): m.group(0) for m in re.finditer(r"traj_summary_(\d{8})_solrange_[\d.]+-[\d.]+\.txt", html)}


def gmn_rows_near(time_utc: datetime, cache: Path = GMN_CACHE, timeout_s: float = 120.0) -> list[GmnRow] | None:
    """The rows of the GMN daily summaries of the day before, the day of and the day after a time.

    A daily file spans one degree of solar longitude, which does not start at midnight, so the neighbouring files
    are read too. Files are cached in ``cache``. Returns None before GMN's first file (December 2018).
    """
    days = [(time_utc + timedelta(days=d)).strftime("%Y%m%d") for d in (-1, 0, 1)]
    if days[2] < "20181209":
        return None
    cache = Path(cache)
    wanted = {day: cache / f"traj_summary_{day}.txt" for day in days}
    if not all(path.exists() for path in wanted.values()):
        files = parse_gmn_listing(_get(GMN_DAILY, timeout_s).decode("utf-8", errors="replace"))
        cache.mkdir(parents=True, exist_ok=True)
        for day, path in wanted.items():
            if not path.exists() and day in files:
                path.write_bytes(_get(GMN_DAILY + files[day], timeout_s))
    rows = []
    for path in wanted.values():
        if path.exists():
            rows += read_gmn_rows(path.read_text(encoding="utf-8", errors="replace"), str(path))
    return rows


def match_gmn(time_utc: datetime, lat_deg: float, lon_deg: float, rows: list[GmnRow]) -> list[tuple[GmnRow, float, float]]:
    """GMN trajectories within :data:`GMN_MATCH_S` and :data:`GMN_MATCH_M` of a fireball, nearest in time first.

    Returns each match with its time difference (GMN beginning minus the fireball's time) [s] and the distance of
    the nearer of its begin and end points [m].
    """
    found = {}
    for row in rows:
        dt = (row.begin_utc - time_utc).total_seconds()
        if abs(dt) > GMN_MATCH_S:
            continue
        distance = min(distance_m(lat_deg, lon_deg, lat, lon) for lat, lon, _ in (row.begin, row.end))
        if distance <= GMN_MATCH_M:
            found[row.trajectory_id] = (row, dt, distance)  # the neighbouring daily files may repeat a row
    return sorted(found.values(), key=lambda m: abs(m[1]))


@dataclass(frozen=True)
class UkmonEvent:
    """A multi-station event of the UK Meteor Network.

    Attributes:
        orbname (str): UKMON's name of the event, e.g. ``20210228_215416.116_UK``.
        time_utc (datetime): Time in the name (start of the event).
        begin (tuple[float, float, float]): First point: latitude, longitude [deg], height [km].
        end (tuple[float, float, float]): Last point.
        stations (tuple[str, ...]): Stations used.
        page_url (str): The event's page.
        report_url (str): Its WMPL report.
    """

    orbname: str
    time_utc: datetime
    begin: tuple[float, float, float]
    end: tuple[float, float, float]
    stations: tuple[str, ...]
    page_url: str
    report_url: str


def _ukmon_time(orbname: str) -> datetime:
    """The time in a UKMON event name, "20210228_215416.116_UK" (the fraction may be missing)."""
    match = re.match(r"(\d{8}_\d{6})(\.\d+)?", orbname)
    if not match:
        raise ValueError(f"not a UKMON event name: {orbname!r}")
    return datetime.strptime(match.group(1), "%Y%m%d_%H%M%S") + timedelta(seconds=float(match.group(2) or 0.0))


def ukmon_event(detail: dict) -> UkmonEvent:
    """An event from UKMON's ``reqtyp=detail`` answer.

    The page address may name the archive's old host, so its path is put on :data:`UKMON_ARCHIVE`; the report is
    ``<date>_<time>_report.txt`` in the same folder.
    """
    orbname = detail["orbname"]
    path = urllib.parse.urlparse(detail["urlstr"]).path
    folder = UKMON_ARCHIVE + path.rsplit("/", 1)[0]
    return UkmonEvent(
        orbname=orbname,
        time_utc=_ukmon_time(orbname),
        begin=(float(detail["_lat1"]), float(detail["_lng1"]), float(detail["_H1"])),
        end=(float(detail["_lat2"]), float(detail["_lng2"]), float(detail["_H2"])),
        stations=tuple(s for s in str(detail.get("stations", "")).split(";") if s),
        page_url=f"{folder}/index.html",
        report_url=f"{folder}/{orbname[:15]}_report.txt",
    )


def match_ukmon(time_utc: datetime, lat_deg: float, lon_deg: float,
                timeout_s: float = 60.0) -> list[tuple[UkmonEvent, float, float]]:
    """UKMON events within :data:`GMN_MATCH_S` and :data:`GMN_MATCH_M` of a fireball, nearest in time first.

    Returns each match with its time difference (UKMON minus the fireball's time) [s] and the distance of the nearer
    of its begin and end points [m].
    """
    days = {(time_utc + timedelta(seconds=s)).strftime("%Y%m%d") for s in (-GMN_MATCH_S, GMN_MATCH_S)}
    names = []
    for day in sorted(days):
        text = _get(f"{UKMON_API}?reqtyp=matches&reqval={day}", timeout_s).decode("utf-8", errors="replace")
        names += [json.loads(line)["orbname"] for line in text.splitlines() if line.strip()]
    found = []
    for name in names:
        try:
            dt = (_ukmon_time(name) - time_utc).total_seconds()
        except ValueError:
            continue
        if abs(dt) > GMN_MATCH_S:
            continue
        detail = json.loads(_get(f"{UKMON_API}?reqtyp=detail&reqval={urllib.parse.quote(name)}", timeout_s))
        event = ukmon_event(detail)
        distance = min(distance_m(lat_deg, lon_deg, lat, lon) for lat, lon, _ in (event.begin, event.end))
        if distance <= GMN_MATCH_M:
            found.append((event, dt, distance))
    return sorted(found, key=lambda m: abs(m[1]))
