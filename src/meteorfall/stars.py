"""Bright stars for calibrating a camera: catalogue, names, and where they appear in the sky.

The Bright Star Catalogue (Hoffleit & Warren, 5th revised edition; 9110 stars to about magnitude 6.5) is read from
HEASARC on first use and cached in ``data/catalogs/``. Proper names of about 80 bright stars, checked against SIMBAD,
come with the package (``data/star_names.json``), so a person can name "Capella" rather than "13Alp Aur".

:func:`star_altaz` gives the apparent azimuth and altitude at a site and time, with the proper motion to that date
and the refraction of a standard atmosphere: what a camera sees. On the Larvik video of the Ådalen fireball this
agrees with the network's own star labels to 0.01-0.03 deg above 30 deg altitude.
"""

from dataclasses import dataclass
from datetime import datetime
from importlib import resources
from pathlib import Path
import csv
import gzip
import io
import json
import re
import urllib.request

import numpy as np

BSC_URL = "https://heasarc.gsfc.nasa.gov/FTP/heasarc/dbase/tdat_files/heasarc_bsc5p.tdat.gz"
DEFAULT_CACHE = Path("data/catalogs/bsc5.csv")
USER_AGENT = "meteorfall"


@dataclass(frozen=True)
class StarCatalogue:
    """Stars of the Bright Star Catalogue (arrays of equal length).

    Attributes:
        hr (np.ndarray): Harvard Revised numbers.
        bayer (np.ndarray): Bayer/Flamsteed designations, e.g. "13Alp Aur" (may be empty).
        name (np.ndarray): Proper names where known, else "".
        ra_deg (np.ndarray): Right ascension, J2000, epoch 2000 [deg].
        dec_deg (np.ndarray): Declination, J2000, epoch 2000 [deg].
        vmag (np.ndarray): Visual magnitude.
        pmra_arcsec_yr (np.ndarray): Proper motion in right ascension (on the sky) [arcsec/yr].
        pmdec_arcsec_yr (np.ndarray): Proper motion in declination [arcsec/yr].
    """

    hr: np.ndarray
    bayer: np.ndarray
    name: np.ndarray
    ra_deg: np.ndarray
    dec_deg: np.ndarray
    vmag: np.ndarray
    pmra_arcsec_yr: np.ndarray
    pmdec_arcsec_yr: np.ndarray

    def __len__(self) -> int:
        return len(self.hr)

    def brighter_than(self, vmag: float) -> "StarCatalogue":
        """The stars brighter than a magnitude."""
        keep = self.vmag <= vmag
        return StarCatalogue(*(getattr(self, f)[keep] for f in self.__dataclass_fields__))

    def label(self, index: int) -> str:
        """Proper name if known, else the Bayer/Flamsteed designation, else the HR number."""
        if self.name[index]:
            return str(self.name[index])
        return _short_bayer(str(self.bayer[index])) or f"HR {self.hr[index]}"

    def find(self, text: str) -> int:
        """Index of a star given by proper name ("Capella"), Bayer designation ("Alp Aur", "alpha Aur") or
        "HR 1708". Case and spaces do not matter.

        Raises:
            KeyError: If no star matches; the message lists close names.
        """
        key = _normalise(text)
        match = re.fullmatch(r"hr(\d+)", key)
        if match:
            hits = np.flatnonzero(self.hr == int(match.group(1)))
            if hits.size:
                return int(hits[0])
        for index, name in enumerate(self.name):
            if name and _normalise(name) == key:
                return index
        key = _greek(key)
        for index, bayer in enumerate(self.bayer):
            short = _normalise(_short_bayer(str(bayer)))
            if short and (short == key or _normalise(str(bayer)) == key):
                return index
        close = [n for n in self.name if n and _normalise(n)[:3] == key[:3]]
        raise KeyError(f"no star called {text!r} in the catalogue" + (f"; did you mean {', '.join(close)}?" if close
                                                                        else ""))


_GREEK = {"alpha": "alp", "beta": "bet", "gamma": "gam", "delta": "del", "epsilon": "eps", "zeta": "zet",
          "eta": "eta", "theta": "the", "iota": "iot", "kappa": "kap", "lambda": "lam", "mu": "mu", "nu": "nu",
          "xi": "xi", "omicron": "omi", "pi": "pi", "rho": "rho", "sigma": "sig", "tau": "tau", "upsilon": "ups",
          "phi": "phi", "chi": "chi", "psi": "psi", "omega": "ome"}


def _normalise(text: str) -> str:
    return re.sub(r"[\s_.-]", "", text.lower())


def _greek(key: str) -> str:
    for word, short in _GREEK.items():
        if key.startswith(word):
            return short + key[len(word):]
    return key


def _short_bayer(bayer: str) -> str:
    """ "13Alp Aur" -> "Alp Aur"; "58    Ori" -> "58 Ori"."""
    text = bayer.strip()
    match = re.match(r"^\d*\s*([A-Za-z]{2,3}\d?)\s+([A-Za-z]{3})$", text)
    if match:
        return f"{match.group(1)} {match.group(2)}"
    match = re.match(r"^(\d+)\s+([A-Za-z]{3})$", text)
    return f"{match.group(1)} {match.group(2)}" if match else text


def _proper_names() -> dict[int, str]:
    table = json.loads(resources.files("meteorfall").joinpath("data/star_names.json").read_text(encoding="utf-8"))
    return {int(hr): name for hr, name in table.items() if not hr.startswith("_")}


def parse_bsc_tdat(text: str) -> list[dict[str, str]]:
    """Rows of HEASARC's Bright Star Catalogue table (tdat format)."""
    lines = text.splitlines()
    start = lines.index("<DATA>")
    stop = lines.index("<END>") if "<END>" in lines else len(lines)
    order = next(line for line in lines[:start] if line.startswith("line[1]")).split("=", 1)[1].split()
    return [dict(zip(order, line.split("|"))) for line in lines[start + 1: stop] if line.strip()]


def _download_catalogue(path: Path, timeout_s: float) -> None:
    request = urllib.request.Request(BSC_URL, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(request, timeout=timeout_s) as response:
        text = gzip.decompress(response.read()).decode("latin-1")
    rows = parse_bsc_tdat(text)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["hr", "bayer", "ra_deg", "dec_deg", "vmag", "pmra_arcsec_yr", "pmdec_arcsec_yr"])
        for row in rows:
            if row.get("vmag") and row.get("ra"):
                writer.writerow([row["hr"], row["alt_name"].strip(), row["ra"], row["dec"], row["vmag"],
                                 row["pmra"] or 0, row["pmdec"] or 0])


def load_catalogue(cache: str | Path = DEFAULT_CACHE, timeout_s: float = 120.0) -> StarCatalogue:
    """The Bright Star Catalogue, downloaded from HEASARC on first use (about 1 MB) and cached as CSV."""
    cache = Path(cache)
    if not cache.exists():
        _download_catalogue(cache, timeout_s)
    return catalogue_from_csv(cache.read_text(encoding="utf-8"))


def catalogue_from_csv(text: str) -> StarCatalogue:
    """A catalogue from the cached CSV text (columns as written by :func:`load_catalogue`)."""
    rows = list(csv.DictReader(io.StringIO(text)))
    names = _proper_names()
    hr = np.array([int(r["hr"]) for r in rows])
    return StarCatalogue(
        hr=hr,
        bayer=np.array([r["bayer"] for r in rows], dtype=object),
        name=np.array([names.get(int(h), "") for h in hr], dtype=object),
        ra_deg=np.array([float(r["ra_deg"]) for r in rows]),
        dec_deg=np.array([float(r["dec_deg"]) for r in rows]),
        vmag=np.array([float(r["vmag"]) for r in rows]),
        pmra_arcsec_yr=np.array([float(r["pmra_arcsec_yr"]) for r in rows]),
        pmdec_arcsec_yr=np.array([float(r["pmdec_arcsec_yr"]) for r in rows]),
    )


def star_altaz(catalogue: StarCatalogue, lat_deg: float, lon_deg: float, height_m: float, time_utc: datetime,
               pressure_hpa: float = 1013.25, temperature_c: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    """Apparent azimuth (from north through east) and altitude of each star, with refraction [deg].

    Args:
        catalogue (StarCatalogue): The stars.
        lat_deg (float): Site latitude [deg].
        lon_deg (float): Site longitude [deg].
        height_m (float): Site height above the ellipsoid [m].
        time_utc (datetime): Time (UTC, naive).
        pressure_hpa (float): Air pressure for the refraction [hPa]; 0 for none.
        temperature_c (float): Air temperature for the refraction [deg C].

    Returns:
        tuple[np.ndarray, np.ndarray]: Azimuth and altitude [deg].
    """
    import astropy.units as u
    from astropy.coordinates import AltAz, EarthLocation, SkyCoord
    from astropy.time import Time

    years = (time_utc - datetime(2000, 1, 1, 12)).total_seconds() / (365.25 * 86400.0)
    dec = catalogue.dec_deg + catalogue.pmdec_arcsec_yr * years / 3600.0
    ra = catalogue.ra_deg + catalogue.pmra_arcsec_yr * years / 3600.0 / np.cos(np.radians(catalogue.dec_deg))
    site = EarthLocation(lat=lat_deg * u.deg, lon=lon_deg * u.deg, height=height_m * u.m)
    frame = AltAz(obstime=Time(time_utc, scale="utc"), location=site, pressure=pressure_hpa * u.hPa,
                  temperature=temperature_c * u.deg_C, relative_humidity=0.5, obswl=0.55 * u.micron)
    altaz = SkyCoord(ra=ra * u.deg, dec=dec * u.deg).transform_to(frame)
    return altaz.az.deg, altaz.alt.deg
