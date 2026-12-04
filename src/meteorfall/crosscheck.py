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
"""

from dataclasses import dataclass, field
from datetime import datetime, timedelta, timezone
import ast
import json
import math
import re
import urllib.parse
import urllib.request

GLM_EVENTS = "https://neo-bolide.ndc.nasa.gov/service/event/public"
GLM_SITE = "https://neo-bolide.ndc.nasa.gov"
NEXRAD_SITES = "https://www.ncei.noaa.gov/access/homr/file/nexrad-stations.txt"
NEXRAD_BUCKET = "https://unidata-nexrad-level2.s3.amazonaws.com"
EARTH_RADIUS_M = 6371.0e3
USER_AGENT = "meteorfall"

GLM_MATCH_S = 60.0
"""Largest time difference between a CNEOS record and a GLM detection of the same fireball [s]."""

GLM_MATCH_M = 300.0e3
"""Largest distance between their positions [m] (CNEOS gives the peak to 0.1 deg; GLM projects its detections
onto a reference ellipsoid above the ground, which moves them by tens of km for a fireball far off nadir)."""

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
