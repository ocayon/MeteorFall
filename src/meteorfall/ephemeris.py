"""Heliocentric positions of the inner planets, Jupiter and the Moon from a JPL SPK kernel.

Used to draw the Solar System around the meteoroid orbit. Positions come
from ``jplephem`` in the ICRF (J2000 equatorial) frame and are rotated to the
J2000 ecliptic; epochs are given in UTC and converted to TDB with astropy.
Mercury to Jupiter are their system barycentres (codes 1-5), which for the
plots is the planet itself; Earth (399) and the Moon (301) are the bodies.
"""

from collections.abc import Sequence
from datetime import datetime, timedelta
import os
from pathlib import Path

import numpy as np

from .frames import DE440S_URL, equatorial_to_ecliptic

SUN = 10
EARTH_MOON_BARYCENTRE = 3
EARTH = 399
MOON = 301

BODY_CODES = {"Mercury": 1, "Venus": 2, "Earth": EARTH, "Moon": MOON, "Mars": 4, "Jupiter": 5}
"""NAIF codes of the bodies this module serves, by name."""

PLANETS = ("Mercury", "Venus", "Earth", "Mars", "Jupiter")
"""The planets drawn in the Solar System plots, from the Sun outwards."""

SIDEREAL_PERIOD_DAYS = {"Mercury": 87.969, "Venus": 224.701, "Earth": 365.256, "Mars": 686.980, "Jupiter": 4332.59}
"""Sidereal orbital periods [days], used to sample one full orbit."""


class PlanetEphemeris:
    """Positions of the Sun, Mercury to Jupiter, Earth and the Moon from a JPL SPK kernel.

    Args:
        spk_path (Path): Path to a DE4xx ``.bsp`` file with the barycentre
            segments (0, 1..5), (0, 10) and the Earth-Moon segments (3, 399), (3, 301).
        name (str | None): Name of the ephemeris for captions (default: the file name).
    """

    def __init__(self, spk_path: Path, name: str | None = None) -> None:
        from jplephem.spk import SPK

        self.spk_path = Path(spk_path)
        self.name = name or self.spk_path.stem.upper()
        self._kernel = SPK.open(str(self.spk_path))

    @classmethod
    def default(cls) -> "PlanetEphemeris":
        """Kernel from ``$METEORFALL_SPK``, else DE440s downloaded to the astropy cache."""
        path = os.environ.get("METEORFALL_SPK")
        if path:
            return cls(Path(path))
        from astropy.utils.data import download_file

        return cls(Path(download_file(DE440S_URL, cache=True)), name="DE440s")

    def heliocentric_ecliptic(self, body: str, epochs_utc: Sequence[datetime]) -> np.ndarray:
        """Position of a body relative to the Sun, J2000 ecliptic.

        Args:
            body (str): One of :data:`BODY_CODES`.
            epochs_utc (Sequence[datetime]): Epochs (UTC, naive).

        Returns:
            np.ndarray: Positions [km], shape (n, 3).
        """
        jd1, jd2 = _tdb_julian_dates(epochs_utc)
        return self._ecliptic(self._barycentric(BODY_CODES[body], jd1, jd2) - self._barycentric(SUN, jd1, jd2))

    def geocentric_ecliptic(self, body: str, epochs_utc: Sequence[datetime]) -> np.ndarray:
        """Position of a body relative to the Earth, J2000 ecliptic.

        Args:
            body (str): One of :data:`BODY_CODES`.
            epochs_utc (Sequence[datetime]): Epochs (UTC, naive).

        Returns:
            np.ndarray: Positions [km], shape (n, 3).
        """
        jd1, jd2 = _tdb_julian_dates(epochs_utc)
        return self._ecliptic(self._barycentric(BODY_CODES[body], jd1, jd2) - self._barycentric(EARTH, jd1, jd2))

    def orbit_track(self, body: str, epoch_utc: datetime, n_samples: int = 361) -> np.ndarray:
        """Heliocentric ecliptic positions [km] over the sidereal period that ends at ``epoch_utc``, shape (n, 3)."""
        period_days = SIDEREAL_PERIOD_DAYS[body]
        offsets_days = np.linspace(-period_days, 0.0, n_samples)
        return self.heliocentric_ecliptic(body, [epoch_utc + timedelta(days=float(d)) for d in offsets_days])

    def _barycentric(self, code: int, jd1: np.ndarray, jd2: np.ndarray) -> np.ndarray:
        """ICRF position [km] relative to the Solar System barycentre, shape (3, n)."""
        if code in (EARTH, MOON):
            return self._kernel[0, EARTH_MOON_BARYCENTRE].compute(jd1, jd2) + self._kernel[
                EARTH_MOON_BARYCENTRE, code
            ].compute(jd1, jd2)
        return self._kernel[0, code].compute(jd1, jd2)

    @staticmethod
    def _ecliptic(equatorial: np.ndarray) -> np.ndarray:
        return equatorial_to_ecliptic(equatorial).T


def _tdb_julian_dates(epochs_utc: Sequence[datetime]) -> tuple[np.ndarray, np.ndarray]:
    from astropy.time import Time

    tdb = Time(list(epochs_utc), scale="utc").tdb
    return np.atleast_1d(tdb.jd1), np.atleast_1d(tdb.jd2)
