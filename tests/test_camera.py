"""Camera calibration: projection, fit, rejection of wrong stars, snapping clicks, verdicts (synthetic, offline)."""

import numpy as np
import pytest

from meteorfall.camera import (
    CameraModel, ReferencePoint, add_catalogue_stars, assess_calibration, fit_camera, fit_with_rejection,
    offsets_from_trajectory, snap_to_star, star_image,
)

FISHEYE = CameraModel(az0_deg=95.0, alt0_deg=40.0, roll_deg=12.0, f_px=640.0, k1=-0.03, k2=0.0, cx_px=1010.0,
                      cy_px=780.0, width_px=2048, height_px=1536)
NARROW = CameraModel(az0_deg=250.0, alt0_deg=15.0, roll_deg=-3.0, f_px=1900.0, k1=0.3, cx_px=960.0, cy_px=540.0,
                     width_px=1920, height_px=1080)


def sky_points(model: CameraModel, n: int, seed: int = 0, noise_px: float = 0.0) -> list[ReferencePoint]:
    """Random directions that fall inside the image, with their pixels (and optional pixel noise)."""
    rng = np.random.default_rng(seed)
    points = []
    while len(points) < n:
        az, alt = rng.uniform(0, 360), np.degrees(np.arcsin(rng.uniform(0.02, 1.0)))
        x, y = model.pixel(az, alt)
        if 20 < x < model.width_px - 20 and 20 < y < model.height_px - 20:
            dx, dy = rng.normal(0, noise_px, 2) if noise_px else (0.0, 0.0)
            points.append(ReferencePoint(f"s{len(points)}", float(x + dx), float(y + dy), az, alt))
    return points


@pytest.mark.parametrize("model", [FISHEYE, NARROW])
def test_pixel_and_direction_are_inverse(model):
    az = np.array([model.az0_deg, model.az0_deg + 20.0, model.az0_deg - 10.0])
    alt = np.array([model.alt0_deg, model.alt0_deg + 5.0, max(1.0, model.alt0_deg - 8.0)])
    x, y = model.pixel(az, alt)
    az2, alt2 = model.direction(x, y)
    assert np.allclose(((az2 - az + 180) % 360) - 180, 0, atol=1e-8) and np.allclose(alt2, alt, atol=1e-8)


def test_axis_lands_on_principal_point_and_east_is_right_when_looking_north():
    model = CameraModel(0.0, 0.0, 0.0, 1000.0, cx_px=500.0, cy_px=400.0, width_px=1000, height_px=800)
    assert np.allclose(model.pixel(0.0, 0.0), (500.0, 400.0))
    x, y = model.pixel(10.0, 0.0)
    assert x > 500.0 and abs(y - 400.0) < 1e-6
    x, y = model.pixel(0.0, 10.0)
    assert y < 400.0  # up in the sky is up in the image


@pytest.mark.parametrize("model", [FISHEYE, NARROW])
def test_fit_recovers_the_camera_without_a_start(model):
    points = sky_points(model, 20, noise_px=0.3)
    result = fit_camera(points, model.width_px, model.height_px)
    assert result.rms_px < 0.5
    test = sky_points(model, 50, seed=5)
    x, y = result.model.pixel([p.az_deg for p in test], [p.alt_deg for p in test])
    assert np.max(np.hypot(x - [p.x_px for p in test], y - [p.y_px for p in test])) < 2.0


def test_a_misidentified_star_is_rejected_and_reported():
    points = sky_points(FISHEYE, 12, noise_px=0.3)
    wrong = points[3]
    points[3] = ReferencePoint("Wrongstar", wrong.x_px + 60.0, wrong.y_px - 40.0, wrong.az_deg, wrong.alt_deg)
    result = fit_with_rejection(points, FISHEYE.width_px, FISHEYE.height_px)
    assert [p.label for p, _ in result.rejected] == ["Wrongstar"]
    assert result.rms_px < 0.6
    verdict = assess_calibration(result)
    assert verdict.status == "check" and "Wrongstar" in verdict.actions[0]


def test_few_stars_or_a_poor_fit_are_flagged():
    simple = CameraModel(95.0, 40.0, 12.0, 640.0, cx_px=1024.0, cy_px=768.0, width_px=2048, height_px=1536)
    result = fit_camera(sky_points(simple, 4, noise_px=0.2), simple.width_px, simple.height_px)
    verdict = assess_calibration(result)
    assert verdict.status == "check" and "Only 4 stars" in verdict.actions[0]
    bad = fit_camera(sky_points(FISHEYE, 8, noise_px=8.0), FISHEYE.width_px, FISHEYE.height_px,
                     parameters=("az0_deg", "alt0_deg", "roll_deg", "f_px"))
    assert assess_calibration(bad).status == "failed"


def test_fireball_outside_the_stars_is_flagged_with_suggestions():
    points = [p for p in sky_points(FISHEYE, 40, noise_px=0.2) if p.x_px < 900][:10]
    result = fit_camera(points, FISHEYE.width_px, FISHEYE.height_px)
    verdict = assess_calibration(result, region_px=np.array([[1900.0, 400.0], [1950.0, 420.0]]),
                                 suggestions=["Procyon"])
    assert verdict.status == "check" and any("Procyon" in a for a in verdict.actions)


def stars_on_image(model: CameraModel, points: list[ReferencePoint], seed: int = 3) -> np.ndarray:
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[0:model.height_px, 0:model.width_px]
    image = rng.normal(20.0, 2.0, (model.height_px, model.width_px))
    for p in points:
        r0, c0 = int(p.y_px), int(p.x_px)
        sl = (slice(max(0, r0 - 8), r0 + 9), slice(max(0, c0 - 8), c0 + 9))
        image[sl] += 150.0 * np.exp(-((xx[sl] - p.x_px) ** 2 + (yy[sl] - p.y_px) ** 2) / (2 * 1.3**2))
    return image


def test_snap_finds_the_star_near_a_click():
    model = CameraModel(0.0, 30.0, 0.0, 400.0, cx_px=200.0, cy_px=150.0, width_px=400, height_px=300)
    star = ReferencePoint("a", 123.4, 87.6, 0.0, 30.0)
    high, noise = star_image(stars_on_image(model, [star]))
    hit = snap_to_star(high, noise, 130.0, 80.0, radius_px=12.0)
    assert hit is not None and np.hypot(hit[0] - 123.4, hit[1] - 87.6) < 0.2
    assert snap_to_star(high, noise, 300.0, 200.0, radius_px=12.0) is None


def test_catalogue_stars_are_added_from_four_picks():
    model = CameraModel(120.0, 45.0, 5.0, 300.0, k1=-0.02, cx_px=320.0, cy_px=240.0, width_px=640, height_px=480)
    truth = sky_points(model, 30, seed=7)
    image = stars_on_image(model, truth)
    high, noise = star_image(image)
    picks = [ReferencePoint(p.label, p.x_px + 4.0, p.y_px - 3.0, p.az_deg, p.alt_deg) for p in truth[:4]]
    picks = [ReferencePoint(p.label, *snap_to_star(high, noise, p.x_px, p.y_px)[:2], p.az_deg, p.alt_deg)
             for p in picks]
    first = fit_camera(picks, model.width_px, model.height_px)
    labels = [p.label for p in truth]
    result = add_catalogue_stars(first, high, noise, labels, np.array([p.az_deg for p in truth]),
                                 np.array([p.alt_deg for p in truth]), np.full(len(truth), 2.0))
    assert len(result.points) >= 20 and result.rms_px < 0.3


def test_offsets_from_a_trajectory_seen_from_a_site():
    site = (59.0, 10.0, 100.0)
    begin, end = (59.7, 16.5, 81_000.0), (59.8, 16.8, 11_000.0)
    # Directions to points on the trajectory have zero offset, and the closest height is the point's height.
    from meteorfall.geodesy import ecef_to_enu_vector, lla_to_ecef
    s = lla_to_ecef(*site)
    azs, alts = [], []
    for frac in (0.2, 0.7):
        p = lla_to_ecef(*begin) + frac * (lla_to_ecef(*end) - lla_to_ecef(*begin))
        e = ecef_to_enu_vector(p - s, site[0], site[1])
        azs.append(np.degrees(np.arctan2(e[0], e[1])))
        alts.append(np.degrees(np.arcsin(e[2] / np.linalg.norm(e))))
    offset, height, miss = offsets_from_trajectory(*site, np.array(azs), np.array(alts), begin, end)
    assert np.allclose(offset, 0.0, atol=1e-6) and np.all(miss < 1.0)
    assert 11_000 < height[1] < height[0] < 81_000
    offset, _, _ = offsets_from_trajectory(*site, np.array(azs) + 0.5, np.array(alts), begin, end)
    assert np.all(np.abs(offset) > 0.1)
