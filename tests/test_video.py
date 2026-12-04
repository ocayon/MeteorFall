"""Finding and tracking a fireball in a video (synthetic frames, no video files)."""

import numpy as np
import pytest

from meteorfall.video import Detection, TrackerSettings, flicker_mask, link_track, track_fireball

SHAPE = (240, 320)
N_FRAMES = 40
FIRST, LAST = 15, 32  # frames with the fireball
START, VELOCITY = np.array([60.0, 50.0]), np.array([9.0, 6.5])  # x, y [px] and [px/frame]


def fireball_xy(frame: int) -> np.ndarray:
    return START + VELOCITY * (frame - FIRST)


def synthetic_video(seed: int = 1, peak_dn: float = 120.0, clouds: bool = False, hidden: range = range(0)):
    """Noisy sky with a moving Gaussian blob, the glow it casts, a running clock, and optionally a lit cloud."""
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[0 : SHAPE[0], 0 : SHAPE[1]]
    sky = 20.0 + 0.05 * xx
    frames = []
    for i in range(N_FRAMES):
        image = sky + rng.normal(0.0, 2.0, SHAPE)
        if FIRST <= i <= LAST and i not in hidden:
            x, y = fireball_xy(i)
            brightness = peak_dn * np.sin(np.pi * (i - FIRST + 1) / (LAST - FIRST + 2))
            image += brightness * np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * 1.8**2))
            image += 0.3 * brightness * np.exp(-((xx - 160) ** 2 + (yy - 120) ** 2) / (2 * 80.0**2))  # glow
            if clouds:  # a cloud edge lit by the fireball, at a place that jumps from frame to frame
                cx, cy = rng.uniform(20, 300), rng.uniform(150, 230)
                image += 0.5 * brightness * np.exp(-((xx - cx) ** 2 + (yy - cy) ** 2) / (2 * 2.5**2))
        image[220:230, 270:285] = 200.0 if (i // 7) % 2 else 30.0  # a clock digit changing every 7 frames
        image[220:230, 290:305] = 200.0 if i >= FIRST else 30.0  # the next digit, changing during the fireball
        frames.append((i / 25.0, np.clip(image, 0, 255).astype(np.uint8)))
    return frames


def test_flicker_mask_finds_the_clock_only():
    quiet = np.array([f for _, f in synthetic_video()[:FIRST]])
    mask = flicker_mask(quiet)
    assert mask[220:230, 270:305].all()  # also the digit that changes only later
    assert not mask[:200, :].any() and not mask[:, :220].any()


def test_track_recovers_the_positions():
    result = track_fireball(synthetic_video(), quiet_frames=10)
    frames = [d.frame for d in result.track]
    assert frames[0] <= FIRST + 1 and frames[-1] >= LAST - 1
    errors = [np.hypot(*(np.array([d.x_px, d.y_px]) - fireball_xy(d.frame))) for d in result.track]
    assert max(errors) < 0.3
    assert result.track[0].time_s == pytest.approx(frames[0] / 25.0)


def test_track_ignores_a_lit_cloud():
    result = track_fireball(synthetic_video(clouds=True), quiet_frames=10)
    errors = [np.hypot(*(np.array([d.x_px, d.y_px]) - fireball_xy(d.frame))) for d in result.track]
    assert len(result.track) >= LAST - FIRST - 1
    assert max(errors) < 0.5


def test_track_follows_its_line_across_a_hidden_stretch():
    hidden = range(22, 28)  # six frames behind a cloud: longer than max_misses
    result = track_fireball(synthetic_video(hidden=hidden), quiet_frames=10)
    frames = {d.frame for d in result.track}
    assert frames & set(range(FIRST + 1, 22)) and frames & set(range(28, LAST))
    assert not frames & set(hidden)
    errors = [np.hypot(*(np.array([d.x_px, d.y_px]) - fireball_xy(d.frame))) for d in result.track]
    assert max(errors) < 0.3


def test_saturation_is_flagged_and_light_curve_peaks_mid_flight():
    result = track_fireball(synthetic_video(peak_dn=400.0), quiet_frames=10)
    middle = (FIRST + LAST) // 2
    by_frame = {d.frame: d for d in result.track}
    assert by_frame[middle].saturated_px > 0
    assert by_frame[FIRST + 1].saturated_px == 0
    assert abs(int(np.argmax(result.glow_dn)) - middle) <= 1


def test_link_track_stops_after_misses():
    def at(frame, x):
        return Detection(frame, frame / 10.0, x, 10.0, 10.0 + frame, 0.0, 0)

    candidates = [[at(0, 0.0)], [at(1, 10.0)], [at(2, 20.0)], [], [], [], [], [at(7, 70.0)]]
    track = link_track(candidates, TrackerSettings(max_misses=2))
    assert [d.frame for d in track] == [0, 1, 2]  # frame 7 is the brightest, but alone after four misses
    assert [d.frame for d in link_track(candidates, TrackerSettings(max_misses=4))] == [0, 1, 2, 7]


def test_a_steady_light_is_not_the_fireball():
    def at(frame, x, snr):
        return Detection(frame, frame / 10.0, x, 10.0, snr, 0.0, 0)

    steady = [[at(i, 200.0, 50.0)] for i in range(10)]  # bright all along, e.g. a clock digit missed by the mask
    for i in range(3, 9):
        steady[i].append(at(i, 10.0 * i, 20.0))
    assert [d.x_px for d in link_track(steady)] == [30.0, 40.0, 50.0, 60.0, 70.0, 80.0]


def test_too_few_frames_for_the_background():
    with pytest.raises(ValueError):
        track_fireball(synthetic_video()[:5], quiet_frames=10)
