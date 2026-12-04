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


def test_gmn_listing_and_match():
    from meteorfall.crosscheck import match_gmn, parse_gmn_listing
    from meteorfall.wmpl import GmnRow

    listing = ('<a href="traj_summary_20240120_solrange_299.0-300.0.txt">x</a>'
               '<a href="traj_summary_20240121_solrange_300.0-301.0.txt">x</a><a href="traj_summary_yesterday.txt">')
    assert parse_gmn_listing(listing) == {"20240120": "traj_summary_20240120_solrange_299.0-300.0.txt",
                                          "20240121": "traj_summary_20240121_solrange_300.0-301.0.txt"}

    def row(identifier, time, lat, lon):
        return GmnRow(identifier, time, (lat, lon, 90.0), (lat + 0.3, lon + 0.1, 40.0), 20.0, -6.0, ("A", "B"))

    rows = [
        row("same", datetime(2024, 1, 21, 0, 32, 35), 52.3, 12.6),        # 3 s before, its end 4 km away
        row("elsewhere", datetime(2024, 1, 21, 0, 32, 40), 40.0, -3.0),   # same time, Spain
        row("later", datetime(2024, 1, 21, 0, 40, 0), 52.6, 12.7),       # same place, 7 min later
    ]
    matches = match_gmn(datetime(2024, 1, 21, 0, 32, 38), 52.6, 12.7, rows + rows[:1])  # a repeated row counts once
    assert [(m[0].trajectory_id, m[1]) for m in matches] == [("same", -3.0)]
    assert matches[0][2] < 10e3


def test_ukmon_event_from_its_detail():
    from meteorfall.crosscheck import _ukmon_time, ukmon_event

    # Fields of UKMON's answer for Winchcombe (api.ukmeteors.co.uk/matches?reqtyp=detail), trimmed; the page
    # address names the archive's old host.
    detail = {"orbname": "20210228_215416.116_UK", "_lat1": 51.864, "_lng1": -3.13851, "_H1": 92.4502,
              "_lat2": 51.8661, "_lng2": -2.06641, "_H2": 25.0402, "stations": "Wilcot_NW;Clanfield_NW;UK000S;",
              "urlstr": "https://archive.ukmeteornetwork.co.uk/reports/2021/orbits/202102/20210228/"
                        "20210228_215416.116_UK/index.html"}
    event = ukmon_event(detail)
    assert event.time_utc == datetime(2021, 2, 28, 21, 54, 16, 116000)
    assert event.begin == (51.864, -3.13851, 92.4502) and event.end[2] == 25.0402
    assert event.stations == ("Wilcot_NW", "Clanfield_NW", "UK000S")
    folder = "https://archive.ukmeteors.co.uk/reports/2021/orbits/202102/20210228/20210228_215416.116_UK"
    assert event.page_url == folder + "/index.html"
    assert event.report_url == folder + "/20210228_215416_report.txt"
    assert _ukmon_time("20230213_025913_UK") == datetime(2023, 2, 13, 2, 59, 13)
    with pytest.raises(ValueError):
        _ukmon_time("latest")
