"""Inertial frames and the Earth's ephemeris (thesis Sec. 4.2-4.3).

* ECEF -> GCRS (Earth-centred inertial, equatorial) with the IAU 2006/2000A
  model through ERFA, the same reduction as MATLAB ``ecef2eci``.
* Equatorial -> ecliptic J2000 by a rotation about x by the J2000 obliquity.
* Earth's state from a JPL SPK kernel (DE430/DE440) with ``jplephem``.
"""

from datetime import datetime
import math
import os
from pathlib import Path

import erfa
import numpy as np

from .constants import OBLIQUITY_J2000_RAD

DE440S_URL = "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp"


def _utc_julian_date(epoch_utc: datetime) -> tuple[float, float]:
    seconds = epoch_utc.second + epoch_utc.microsecond * 1e-6
    return erfa.dtf2d("UTC", epoch_utc.year, epoch_utc.month, epoch_utc.day, epoch_utc.hour, epoch_utc.minute, seconds)


def ecef_to_gcrs_matrix(epoch_utc: datetime, delta_at_s: float = 0.0, delta_ut1_s: float = 0.0) -> np.ndarray:
    """Rotation matrix from ECEF (ITRS) to GCRS, IAU 2006/2000A, no polar motion.

    The defaults ``delta_at_s = delta_ut1_s = 0`` are the defaults of MATLAB
    ``ecef2eci``, which the thesis used (TT = UTC + 32.184 s, UT1 = UTC).

    Args:
        epoch_utc (datetime): Epoch (UTC, naive).
        delta_at_s (float): TAI - UTC [s].
        delta_ut1_s (float): UT1 - UTC [s].

    Returns:
        np.ndarray: 3x3 matrix M with r_gcrs = M @ r_ecef.
    """
    utc1, utc2 = _utc_julian_date(epoch_utc)
    tt2 = utc2 + (delta_at_s + 32.184) / 86400.0
    ut12 = utc2 + delta_ut1_s / 86400.0
    celestial_to_terrestrial = erfa.c2t06a(utc1, tt2, utc1, ut12, 0.0, 0.0)
    return celestial_to_terrestrial.T


def equatorial_to_ecliptic(vector: np.ndarray) -> np.ndarray:
    """Rotate a J2000 equatorial vector to the J2000 ecliptic frame."""
    c, s = math.cos(OBLIQUITY_J2000_RAD), math.sin(OBLIQUITY_J2000_RAD)
    rotation = np.array([[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]])
    return rotation @ np.asarray(vector, dtype=float)


class EarthEphemeris:
    """Earth's barycentric state from a JPL SPK kernel.

    Args:
        spk_path (Path): Path to a DE4xx ``.bsp`` file containing segments
            (0, 3) and (3, 399).
    """

    def __init__(self, spk_path: Path) -> None:
        from jplephem.spk import SPK

        self.spk_path = Path(spk_path)
        self._kernel = SPK.open(str(self.spk_path))

    @classmethod
    def default(cls) -> "EarthEphemeris":
        """Kernel from ``$METEORFALL_SPK``, else DE440s downloaded to the astropy cache."""
        path = os.environ.get("METEORFALL_SPK")
        if not path:
            from astropy.utils.data import download_file

            path = download_file(DE440S_URL, cache=True)
        return cls(Path(path))

    def state_ssb_ecliptic(self, epoch_utc: datetime) -> tuple[np.ndarray, np.ndarray]:
        """Earth's position [km] and velocity [km/s] relative to the Solar System
        barycentre, in the J2000 ecliptic frame (SPICE ``ECLIPJ2000``).
        """
        from astropy.time import Time

        tdb = Time(epoch_utc, scale="utc").tdb
        jd1, jd2 = tdb.jd1, tdb.jd2
        p_emb, v_emb = self._kernel[0, 3].compute_and_differentiate(jd1, jd2)
        p_earth, v_earth = self._kernel[3, 399].compute_and_differentiate(jd1, jd2)
        position = equatorial_to_ecliptic(p_emb + p_earth)
        velocity = equatorial_to_ecliptic((v_emb + v_earth) / 86400.0)
        return position, velocity
