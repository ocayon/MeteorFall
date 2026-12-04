"""Independent observations of a screened fireball: GLM bolides and NEXRAD radars (offline)."""

from datetime import datetime

import pytest

from meteorfall.crosscheck import (
    distance_m, match_glm, nexrad_sites_near, parse_glm, parse_nexrad_sites, parse_scan_keys,
)

# Two records of the NASA bolide site's event service (fields trimmed): Viñales (2019-02-01 18:17:09 UTC, CNEOS
# peak 22.5 N, 83.8 W) and a rejected one.
GLM_PAYLOAD = {
    "success": True,
    "data": [
        {"_id": "5cfad897bc9a59037e1443c9", "status": "PUBLISHED", "datetime": 1549045029375,
         "latitude": 22.6, "longitude": -83.5, "detectedBy": "GLM-16,GLM-17",
         "csv": ["/csv/a_G16.nc.csv", "/csv/b_G17.nc.csv"]},
        {"_id": "x", "status": "REJECTED", "datetime": 1549045029375, "latitude": 22.6, "longitude": -83.5},
    ],
}

# Rows of NCEI's nexrad-stations.txt (fixed width, trailing blanks as in the file), with a TDWR that is not NEXRAD.
SITES = """\
NCDCID   ICAO WBAN  NAME                           COUNTRY              ST COUNTY                         LAT       LON        ELEV   UTC   STNTYPE
-------- ---- ----- ------------------------------ -------------------- -- ------------------------------ --------- ---------- ------ ----- --------------------------------------------------
30001906 KOTX 04106 SPOKANE                        UNITED STATES        WA SPOKANE                        47.680417 -117.62677 2449   -8    NEXRAD
30001909 KPDT 24155 PENDLETON                      UNITED STATES        OR UMATILLA                       45.69065  -118.85293 1580   -8    NEXRAD
30112653 TADW       ANDREWS AFB                    UNITED STATES        MD PRINCE GEORGE'S                38.695    -76.845    344    -5    TDWR
"""

LISTING = """<?xml version="1.0" encoding="UTF-8"?><ListBucketResult><Name>unidata-nexrad-level2</Name>
<Contents><Key>2026/08/14/KOTX/KOTX20260814_074445_V06</Key></Contents>
<Contents><Key>2026/08/14/KOTX/KOTX20260814_075140_V06</Key></Contents>
<Contents><Key>2026/08/14/KOTX/KOTX20260814_075834_V06_MDM</Key></Contents>
<Contents><Key>2010/02/28/KOTX/KOTX20100228_222459_V03.gz</Key></Contents>
</ListBucketResult>"""


def test_distance():
    assert distance_m(0.0, 0.0, 0.0, 1.0) == pytest.approx(111.195e3, rel=1e-4)
    assert distance_m(45.0, 15.0, 45.0, 15.0) == 0.0


def test_glm_parse_and_match():
    bolides = parse_glm(GLM_PAYLOAD)
    assert len(bolides) == 1  # the rejected record is left out
    vinales = bolides[0]
    assert vinales.time_utc == datetime(2019, 2, 1, 18, 17, 9, 375000)
    assert vinales.light_curve_urls == ["https://neo-bolide.ndc.nasa.gov/csv/a_G16.nc.csv",
                                        "https://neo-bolide.ndc.nasa.gov/csv/b_G17.nc.csv"]  # fmt: skip
    assert match_glm(datetime(2019, 2, 1, 18, 17, 9), 22.5, -83.8, bolides) == [vinales]
    assert match_glm(datetime(2019, 2, 1, 18, 19, 9), 22.5, -83.8, bolides) == []  # 2 min later
    assert match_glm(datetime(2019, 2, 1, 18, 17, 9), 26.5, -83.8, bolides) == []  # 440 km away


def test_glm_paths_as_text():
    """Some records give the file list as the text of a Python list."""
    payload = {"data": [dict(GLM_PAYLOAD["data"][0], csv="['/csv/a_G16.nc.csv']")]}
    assert parse_glm(payload)[0].light_curves == ("/csv/a_G16.nc.csv",)


def test_nexrad_sites():
    sites = parse_nexrad_sites(SITES)
    assert [s.icao for s in sites] == ["KOTX", "KPDT"]  # not the TDWR
    assert (sites[0].name, sites[0].lat_deg, sites[0].lon_deg) == ("SPOKANE", 47.680417, -117.62677)
    near = nexrad_sites_near(47.7, -119.4, sites)  # the CNEOS candidate of 2026-08-14
    assert [(s.icao, round(d / 1e3)) for s, d in near] == [("KOTX", 133), ("KPDT", 227)]
    assert nexrad_sites_near(47.7, -119.4, sites, max_distance_m=200e3)[0][0].icao == "KOTX"


def test_scan_keys():
    scans = parse_scan_keys(LISTING)
    assert [t for t, _ in scans] == [datetime(2026, 8, 14, 7, 44, 45), datetime(2026, 8, 14, 7, 51, 40),
                                     datetime(2010, 2, 28, 22, 24, 59)]  # fmt: skip
    assert scans[1][1] == "2026/08/14/KOTX/KOTX20260814_075140_V06"
