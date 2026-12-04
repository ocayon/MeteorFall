"""Finding and tracking a fireball in a video, with its raw light curve (issue #30, step 1).

A video of a fireball, from a network camera or a casual one (security, dashboard, phone), gives the fireball's
position in the image frame by frame and its brightness. With a calibration of the camera (a later step), the
positions become directions on the sky, and directions from several sites give the trajectory.

The steps here need no calibration and run without a person:

* **Background.** The median of quiet frames before the fireball. Static objects (buildings, trees, a burned-in
  grid) cancel in the difference with it. Pixels that change in the quiet frames, such as a running timestamp,
  are masked (:func:`flicker_mask`).
* **Detection.** In each frame, the difference with the background is high-passed to remove the broad glow that
  a bright fireball casts on the sky and the clouds, and smoothed to the size of the fireball's image. Its local
  maxima above a multiple of the frame's robust noise are the candidates (:func:`detect`). This runs at two
  scales: a point for a clear sky, and a blob tens of pixels wide for a fireball seen through haze or thin cloud,
  which spreads its light (Larvik, Ådalen).
* **Tracking.** What sets the fireball apart from a light or a lit cloud is that new light keeps arriving where it
  is: each candidate's *novelty* is the brightening since the previous frame at its place. Tracks are grown from
  the most novel candidates, frame by frame forward and backward with a constant-velocity prediction, and once a
  few points are known, along their straight line in the image, which carries a track across a fireball hidden
  by a cloud (:func:`link_track`). The track with the most novelty is the fireball. A cloud lit by the fireball
  makes candidates that jump about; they are left out because they do not follow the prediction or the line.
* **Centroid and light curve.** Each detection has an intensity-weighted centroid, the background-subtracted flux
  in an aperture, and the number of saturated pixels. Fireballs saturate most cameras, so the flux of a saturated
  frame is a lower bound; the flare times remain usable. The glow of the whole frame is given as a second light
  curve: it keeps rising when the head saturates, but also responds to the camera's automatic gain.

Times are the container's presentation times, so videos with a variable frame rate keep their real timing. They
are relative to the first frame: the absolute time comes from the station (a burned-in clock, a log), not from
here.

The videos are read with OpenCV (``pip install -e ".[video]"``), imported only when a file is read.
"""

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Iterator
import csv
import hashlib
import itertools
import json
import urllib.request

import numpy as np
from scipy import ndimage

SATURATION_DN = 250.0
"""Pixel value from which an 8-bit frame counts as saturated [DN] (compression keeps saturated areas just below
255)."""

USER_AGENT = "meteorfall"
ZENODO_API = "https://zenodo.org/api/records"


@dataclass(frozen=True)
class TrackerSettings:
    """Settings of the detection and tracking (pixels of the full frame).

    Attributes:
        scales (tuple[tuple[float, float], ...]): Detection scales, each (smoothing to the size of the fireball's
            image, width of the high-pass that removes the glow) [px]. A candidate of a larger scale is dropped
            where a smaller scale found one.
        threshold_sigma (float): Detection threshold in units of the frame's robust noise.
        max_candidates (int): Brightest candidates kept per frame and scale.
        min_separation_px (float): Smallest distance between two candidates of a frame at the smallest scale
            [px]; it grows in proportion at larger scales.
        gate_px (float): Largest distance between a prediction and the detection taken [px].
        gate_growth_px (float): Gate added per frame without a detection [px].
        max_misses (int): Frames without a detection after which a track ends, before its line is known.
        line_points (int): Detections from which the track's line in the image is known. A meteor's path is a
            great circle, close to a straight line over the part of the image it crosses.
        line_tolerance_px (float): Largest distance of a detection from the line, once known [px].
        max_gap_frames (int): Frames without a detection after which a track with a known line ends. The line
            carries the track across a fireball hidden by a cloud.
        min_motion_px (float): Tracks that stay within this distance of their start are not the fireball (a
            light, a clock digit the mask missed) [px].

    The centroid window has a radius of four smoothing widths (at least 8 px), the photometric aperture of six
    (at least 12 px), with the sky from an annulus between 1.5 and 2 aperture radii.
    """

    scales: tuple[tuple[float, float], ...] = ((2.0, 25.0), (8.0, 80.0))
    threshold_sigma: float = 6.0
    max_candidates: int = 20
    min_separation_px: float = 10.0
    gate_px: float = 25.0
    gate_growth_px: float = 10.0
    max_misses: int = 3
    line_points: int = 6
    line_tolerance_px: float = 12.0
    max_gap_frames: int = 40
    min_motion_px: float = 15.0


@dataclass(frozen=True)
class Detection:
    """One candidate in one frame.

    Attributes:
        frame (int): Frame index.
        time_s (float): Presentation time of the frame from the first frame [s].
        x_px (float): Centroid, column [px] (0 at the centre of the first pixel).
        y_px (float): Centroid, row [px].
        snr (float): Peak of the smoothed high-passed difference over the frame's noise.
        flux_dn (float): Background-subtracted sum in the aperture, sky annulus removed [DN].
        saturated_px (int): Pixels at or above the saturation level within the aperture.
        scale_px (float): Smoothing of the scale that found it [px]: the larger, the more diffuse the image and the
            less precise the centroid.
        novelty (float): Largest brightening since the previous frame within the centroid window, in units of the
            noise of that change: high where the fireball's head arrives, near zero on a steady light.
    """

    frame: int
    time_s: float
    x_px: float
    y_px: float
    snr: float
    flux_dn: float
    saturated_px: int
    scale_px: float = 0.0
    novelty: float = 0.0


@dataclass(frozen=True)
class TrackResult:
    """The fireball's track in a video and the frame-wide light curve.

    Attributes:
        track (tuple[Detection, ...]): The fireball, one detection per frame where it was found, in time order.
        times_s (np.ndarray): Presentation time of every frame [s].
        glow_dn (np.ndarray): Sum of the positive difference with the background over the unmasked frame, per
            frame [DN].
        saturated_px (np.ndarray): Saturated unmasked pixels per frame.
        max_difference (np.ndarray): Largest difference with the background per pixel over the video [DN], for
            figures.
        mask (np.ndarray): Pixels left out (True), e.g. a running timestamp.
        quiet_frames (tuple[int, int]): Frames whose median is the background, [start, stop).
        candidates (tuple[Detection, ...]): Every candidate of every frame, for diagnostics.
    """

    track: tuple[Detection, ...]
    times_s: np.ndarray
    glow_dn: np.ndarray
    saturated_px: np.ndarray
    max_difference: np.ndarray
    mask: np.ndarray
    quiet_frames: tuple[int, int]
    candidates: tuple[Detection, ...]


def iter_video(path: str | Path) -> Iterator[tuple[float, np.ndarray]]:
    """Frames of a video file as (presentation time [s], luminance image as uint8).

    Args:
        path (str | Path): Video file (any format FFmpeg reads).

    Yields:
        tuple[float, np.ndarray]: Time of the frame from the first frame [s], and the frame (rows, columns).
    """
    try:
        import cv2
    except ImportError as error:  # pragma: no cover - depends on the installation
        raise ImportError('reading videos needs OpenCV: pip install -e ".[video]"') from error
    capture = cv2.VideoCapture(str(path))
    if not capture.isOpened():
        raise OSError(f"cannot open the video {path}")
    try:
        while True:
            ok, frame = capture.read()
            if not ok:
                return
            time_s = capture.get(cv2.CAP_PROP_POS_MSEC) / 1000.0
            gray = frame if frame.ndim == 2 else cv2.cvtColor(frame, cv2.COLOR_BGR2GRAY)
            yield time_s, gray
    finally:
        capture.release()


def flicker_mask(quiet: np.ndarray, threshold_dn: float = 20.0, text_dn: float = 120.0, grow_px: int = 3,
                 text_margin_px: int = 40) -> np.ndarray:
    """Areas that change during the quiet frames: a running clock burned into the image, flickering lights.

    A clock's digits switch between text and background, so most of their pixels change by over a hundred DN
    (Larvik: 230); a flickering light changes by a few tens (Larvik: under 70). A changing area of the first kind
    is masked with its bounding box widened along the text line, because the clock's other digits sit next to it
    and change later, during the fireball. One of the second kind is masked with a narrow border only: a wide box
    there would hide a fireball low over the lit horizon.

    Args:
        quiet (np.ndarray): Quiet frames (frames, rows, columns).
        threshold_dn (float): Range of a pixel over the quiet frames above which it changes [DN].
        text_dn (float): 90th percentile of the range of an area above which it is text [DN].
        grow_px (int): Border around a flickering area [px].
        text_margin_px (int): Margin to the left and right of a text area [px].

    Returns:
        np.ndarray: Mask (rows, columns), True where left out.
    """
    span = quiet.max(axis=0).astype(np.float32) - quiet.min(axis=0).astype(np.float32)
    changing = ndimage.binary_dilation(span > threshold_dn, iterations=grow_px)
    mask = changing.copy()
    labels, _ = ndimage.label(changing)
    for index, box in enumerate(ndimage.find_objects(labels), start=1):
        if np.percentile(span[box][labels[box] == index], 90) > text_dn:
            rows, cols = box
            mask[max(0, rows.start - grow_px): rows.stop + grow_px,
                 max(0, cols.start - text_margin_px): cols.stop + text_margin_px] = True
    return mask


def _robust_sigma(values: np.ndarray) -> float:
    median = np.median(values)
    return float(1.4826 * np.median(np.abs(values - median))) or 1.0


def _blur(image: np.ndarray, sigma: float) -> np.ndarray:
    """Gaussian smoothing, with OpenCV when it is installed (several times faster than SciPy on large frames).
    Wide kernels run on a frame reduced by up to a quarter of the width, then enlarged again."""
    try:
        import cv2
    except ImportError:
        return ndimage.gaussian_filter(image, sigma, mode="nearest")
    factor = int(min(8, sigma // 4))
    if factor < 2:
        return cv2.GaussianBlur(image, (0, 0), sigma, borderType=cv2.BORDER_REPLICATE)
    rows, cols = image.shape
    small = cv2.resize(image, (cols // factor, rows // factor), interpolation=cv2.INTER_AREA)
    small = cv2.GaussianBlur(small, (0, 0), sigma / factor, borderType=cv2.BORDER_REPLICATE)
    return cv2.resize(small, (cols, rows), interpolation=cv2.INTER_LINEAR)


def _local_max(image: np.ndarray, size: int) -> np.ndarray:
    """Largest value in a square of the given width around each pixel."""
    try:
        import cv2
    except ImportError:
        return ndimage.maximum_filter(image, size=size)
    return cv2.dilate(image, np.ones((size, size), np.uint8), borderType=cv2.BORDER_REPLICATE)


def detect(frame: np.ndarray, background: np.ndarray, mask: np.ndarray, frame_index: int, time_s: float,
           settings: TrackerSettings = TrackerSettings(), saturation_dn: float = SATURATION_DN,
           noise_step: int = 4, previous: np.ndarray | None = None) -> list[Detection]:
    """Candidates for the fireball in one frame, at each scale of the settings.

    Args:
        frame (np.ndarray): The frame (rows, columns).
        background (np.ndarray): The background, same shape [DN].
        mask (np.ndarray): Pixels left out (True).
        frame_index (int): Index of the frame.
        time_s (float): Its presentation time [s].
        settings (TrackerSettings): Detection settings.
        saturation_dn (float): Saturation level [DN].
        noise_step (int): Subsampling of the pixels used for the noise estimate.
        previous (np.ndarray | None): The previous frame, for the novelty (zero without it).

    Returns:
        list[Detection]: Candidates, smallest scale first, brightest first within a scale.
    """
    difference = frame.astype(np.float32) - background
    difference[mask] = 0.0
    keep = ~mask[::noise_step, ::noise_step]
    smallest = settings.scales[0][0]
    change = None
    if previous is not None:
        change = frame.astype(np.float32) - previous.astype(np.float32)
        change[mask] = 0.0
    detections: list[Detection] = []
    for psf_sigma, glow_sigma in settings.scales:
        if change is not None:
            novel = _blur(change - _blur(change, glow_sigma), psf_sigma)
            novel /= _robust_sigma(novel[::noise_step, ::noise_step][keep])
        high_pass = difference - _blur(difference, glow_sigma)
        smoothed = _blur(high_pass, psf_sigma)
        smoothed[mask] = 0.0
        noise = _robust_sigma(smoothed[::noise_step, ::noise_step][keep])
        separation = settings.min_separation_px * psf_sigma / smallest
        size = int(2 * separation + 1)
        peaks = (smoothed == _local_max(smoothed, size)) & (smoothed > settings.threshold_sigma * noise)
        rows, cols = np.nonzero(peaks)
        order = np.argsort(smoothed[rows, cols])[::-1][: settings.max_candidates]
        found = list(detections)
        np.clip(high_pass, 0.0, None, out=high_pass)
        centroid_radius, aperture_radius = max(8.0, 4.0 * psf_sigma), max(12.0, 6.0 * psf_sigma)
        for row, col in zip(rows[order], cols[order]):
            if any(np.hypot(d.x_px - col, d.y_px - row) < centroid_radius for d in found):
                continue
            x, y = _centroid(high_pass, row, col, centroid_radius)
            flux, saturated = _aperture(difference, frame, x, y, aperture_radius, saturation_dn)
            if flux <= 0.0:  # not brighter than the background: an edge of a cloud that moved, not a light
                continue
            novelty = 0.0
            if change is not None:
                window, xx, yy = _window(novel.shape, x, y, centroid_radius)
                novelty = float(novel[window].max())
            detections.append(Detection(frame_index, time_s, x, y, float(smoothed[row, col] / noise), flux,
                                        saturated, psf_sigma, novelty))
    return detections


def _window(shape: tuple[int, int], x: float, y: float, radius: float):
    r = int(np.ceil(radius))
    row0, row1 = max(0, int(round(y)) - r), min(shape[0], int(round(y)) + r + 1)
    col0, col1 = max(0, int(round(x)) - r), min(shape[1], int(round(x)) + r + 1)
    yy, xx = np.mgrid[row0:row1, col0:col1]
    return (slice(row0, row1), slice(col0, col1)), xx, yy


def _centroid(image: np.ndarray, row: int, col: int, radius: float) -> tuple[float, float]:
    window, xx, yy = _window(image.shape, col, row, radius)
    inside = (xx - col) ** 2 + (yy - row) ** 2 <= radius**2
    weight = np.where(inside, image[window], 0.0)
    total = weight.sum()
    if total <= 0.0:
        return float(col), float(row)
    return float((weight * xx).sum() / total), float((weight * yy).sum() / total)


def _aperture(difference: np.ndarray, frame: np.ndarray, x: float, y: float, radius: float,
              saturation_dn: float) -> tuple[float, int]:
    window, xx, yy = _window(difference.shape, x, y, 2.0 * radius)
    r2 = (xx - x) ** 2 + (yy - y) ** 2
    inner, annulus = r2 <= radius**2, (r2 > (1.5 * radius) ** 2) & (r2 <= (2.0 * radius) ** 2)
    values = difference[window]
    sky = float(np.median(values[annulus])) if annulus.any() else 0.0
    flux = float((values[inner] - sky).sum())
    saturated = int((frame[window][inner] >= saturation_dn).sum())
    return flux, saturated


def link_track(candidates: list[list[Detection]], settings: TrackerSettings = TrackerSettings(),
               seeds: int = 10) -> list[Detection]:
    """The fireball's track among the candidates of all frames.

    A track starts at a novel candidate (bright ones first when there is no novelty) and is extended forward and
    backward. Each step predicts the position
    from the last two detections (constant velocity, scaled to the frames in between), or from the last one, and
    takes the candidate nearest the prediction within the gate. After ``max_misses`` frames without one, the
    track ends. Tracks are grown from ``seeds`` candidates, and the one with the largest summed
    novelty (then signal-to-noise ratio) is the fireball, so a lone bright flash elsewhere does not take its place.
    Steady ends are trimmed, and tracks that do not move are left out.

    Args:
        candidates (list[list[Detection]]): Candidates per frame, index = frame.
        settings (TrackerSettings): Gate and misses.
        seeds (int): Number of tracks grown, each from the brightest candidate not in a track yet.

    Returns:
        list[Detection]: The track in time order (empty without candidates).
    """
    flat = sorted((d for frame in candidates for d in frame), key=lambda d: (d.novelty, d.snr), reverse=True)
    tracks: list[list[Detection]] = []
    used: set[int] = set()
    for seed in flat:  # each seed starts a new track: not a detection of a track grown already
        if len(tracks) == seeds:
            break
        if id(seed) in used:
            continue
        tracks.append(_grow(seed, candidates, settings))
        used.update(id(d) for d in tracks[-1])
    tracks = [_trim(track, settings) for track in tracks]
    tracks = [track for track in tracks if _motion(track) >= settings.min_motion_px]
    return max(tracks, key=lambda track: (sum(max(d.novelty, 0.0) for d in track), sum(d.snr for d in track)),
               default=[])


def _trim(track: list[Detection], settings: TrackerSettings) -> list[Detection]:
    """Drop steady detections at the ends of a track: a light the track ran into before or after the fireball."""
    n = settings.line_points
    while len(track) > n and np.hypot(track[n].x_px - track[0].x_px, track[n].y_px - track[0].y_px) < n * 0.5:
        track = track[1:]
    while len(track) > n and np.hypot(track[-1].x_px - track[-1 - n].x_px,
                                      track[-1].y_px - track[-1 - n].y_px) < n * 0.5:
        track = track[:-1]
    return track


def _motion(track: list[Detection]) -> float:
    """Largest distance of a detection from the first [px]."""
    return max(np.hypot(d.x_px - track[0].x_px, d.y_px - track[0].y_px) for d in track)


def _line(points: list[Detection]) -> tuple[np.ndarray, np.ndarray]:
    """Centre and unit direction of the straight line through the detections (principal axis), weighted by their
    signal-to-noise ratio: the sharp detections set the line, not the uncertain ones of a diffuse phase."""
    xy = np.array([(d.x_px, d.y_px) for d in points])
    weight = np.array([max(d.snr, 0.0) for d in points]) + 1e-9
    centre = (weight[:, None] * xy).sum(axis=0) / weight.sum()
    direction = np.linalg.svd(np.sqrt(weight)[:, None] * (xy - centre), full_matrices=False)[2][0]
    return centre, direction


def _grow(seed: Detection, candidates: list[list[Detection]], settings: TrackerSettings) -> list[Detection]:
    """The track through a seed: forward, backward, then forward again, so that each pass knows the line of all the
    detections found so far (a seed at the edge of a hidden stretch has no line on its own side)."""
    track = [seed]
    for step in (1, -1, 1):
        side = track if step == 1 else track[::-1]  # in the order of travel: side[-1] is the frontier
        side = _extend(side, candidates, settings, step)
        track = side if step == 1 else side[::-1]
    return track


def _extend(side: list[Detection], candidates: list[list[Detection]], settings: TrackerSettings,
            step: int) -> list[Detection]:
    side = list(side)
    misses = 0
    frame = side[-1].frame + step
    while 0 <= frame < len(candidates):
        on_line = len(side) >= settings.line_points
        if misses > (settings.max_gap_frames if on_line else settings.max_misses):
            break
        last = side[-1]
        gap = abs(frame - last.frame)
        options = candidates[frame]
        if on_line:
            # Across a gap, the fireball stays on its line and keeps moving forward along it.
            centre, direction = _line(side)
            recent = side[-settings.line_points:]
            # The sense of travel from the frontier and a detection some frames back: neighbouring detections of a
            # slow or saturated head can be out of order by jitter.
            forward = np.sign(np.dot([last.x_px - recent[0].x_px, last.y_px - recent[0].y_px], direction)) or 1.0
            normal = np.array([-direction[1], direction[0]])
            step_px = float(np.median([np.hypot(b.x_px - a.x_px, b.y_px - a.y_px) / abs(b.frame - a.frame)
                                       for a, b in zip(recent[:-1], recent[1:])]))

            def fits(d: Detection, origin: Detection, frames: int) -> float | None:
                offset = np.array([d.x_px, d.y_px])
                across = abs(np.dot(offset - centre, normal))
                along = forward * np.dot(offset - np.array([origin.x_px, origin.y_px]), direction)
                if across <= settings.line_tolerance_px + d.scale_px and                         -settings.line_tolerance_px <= along <= settings.gate_px + 2.0 * step_px * frames:
                    return abs(along - step_px * frames)
                return None

            scored = [(score, d) for d in options if (score := fits(d, last, gap)) is not None]
            if misses > settings.max_misses:
                # After a long gap, a detection counts only if the next frames confirm it on the line.
                ahead = range(frame + step, frame + step * (settings.max_misses + 2), step)
                scored = [(score, d) for score, d in scored
                          if any(fits(e, d, abs(f - frame)) is not None
                                 for f in ahead if 0 <= f < len(candidates) for e in candidates[f])]
        else:
            if len(side) >= 2:
                before = side[-2]
                rate = (frame - last.frame) / (last.frame - before.frame)
                px = last.x_px + rate * (last.x_px - before.x_px)
                py = last.y_px + rate * (last.y_px - before.y_px)
            else:
                px, py = last.x_px, last.y_px
            gate = settings.gate_px + settings.gate_growth_px * (gap - 1)
            scored = [(float(np.hypot(d.x_px - px, d.y_px - py)), d) for d in options]
            scored = [o for o in scored if o[0] <= gate]
        if scored:
            side.append(min(scored, key=lambda o: o[0])[1])
            misses = 0
        else:
            misses += 1
        frame += step
    return side


def track_fireball(frames: Iterable[tuple[float, np.ndarray]], quiet_frames: int | tuple[int, int] = 10,
                   settings: TrackerSettings = TrackerSettings(), saturation_dn: float = SATURATION_DN,
                   extra_mask: np.ndarray | None = None, window: tuple[int, int] | None = None) -> TrackResult:
    """Find the fireball in a sequence of frames and follow it.

    Args:
        frames (Iterable[tuple[float, np.ndarray]]): (time [s], frame) pairs, e.g. from :func:`iter_video`.
        quiet_frames (int | tuple[int, int]): Frames before the fireball for the background: the first n, or
            [start, stop).
        settings (TrackerSettings): Detection and tracking settings.
        saturation_dn (float): Saturation level [DN].
        extra_mask (np.ndarray | None): Further pixels to leave out (True), e.g. a caption the clock mask misses.
        window (tuple[int, int] | None): Frames [start, stop) in which to look for the fireball, when a person
            knows roughly when it was there (e.g. a drifting cloud otherwise makes a longer track).

    Returns:
        TrackResult: The track, the glow light curve and the images for figures.
    """
    start, stop = (0, quiet_frames) if isinstance(quiet_frames, int) else quiet_frames
    frames = iter(frames)
    head = list(itertools.islice(frames, stop))  # held until the background is known
    if len(head) < stop:
        raise ValueError(f"the video has fewer frames ({len(head)}) than the quiet frames asked for ({stop})")
    quiet = np.asarray([frame for _, frame in head[start:stop]])
    background = np.median(quiet, axis=0).astype(np.float32)
    mask = flicker_mask(quiet)
    if extra_mask is not None:
        mask |= extra_mask
    max_difference = np.zeros_like(background)
    times, glow, saturated, candidates = [], [], [], []
    previous = None
    for index, (time_s, frame) in enumerate(itertools.chain(head, frames)):
        difference = frame.astype(np.float32) - background
        difference[mask] = 0.0
        np.maximum(max_difference, difference, out=max_difference)
        times.append(time_s)
        glow.append(float(np.clip(difference, 0.0, None).sum()))
        saturated.append(int(((frame >= saturation_dn) & ~mask).sum()))
        inside = window is None or window[0] <= index < window[1]
        candidates.append(detect(frame, background, mask, index, time_s, settings, saturation_dn,
                                 previous=previous) if inside else [])
        previous = frame
    track = link_track(candidates, settings)
    return TrackResult(tuple(track), np.asarray(times), np.asarray(glow), np.asarray(saturated), max_difference,
                       mask, (start, stop), tuple(d for frame in candidates for d in frame))


def write_track_csv(result: TrackResult, path: str | Path) -> None:
    """Write the track as CSV: one row per detection, with the frame's glow."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["frame", "time_s", "x_px", "y_px", "snr", "novelty", "flux_dn", "saturated_px", "scale_px",
                         "glow_dn"])
        for d in result.track:
            writer.writerow([d.frame, f"{d.time_s:.4f}", f"{d.x_px:.2f}", f"{d.y_px:.2f}", f"{d.snr:.1f}", f"{d.novelty:.1f}",
                             f"{d.flux_dn:.0f}", d.saturated_px, f"{d.scale_px:g}", f"{result.glow_dn[d.frame]:.0f}"])


def fetch_zenodo_record(record_id: int | str, destination: str | Path, timeout_s: float = 120.0) -> list[Path]:
    """Download the files of an open Zenodo record, checking their MD5 sums. Files already present are kept.

    Args:
        record_id (int | str): Zenodo record number, e.g. 21526146 (the Ådalen observations).
        destination (str | Path): Folder for the files; ``record.json`` holds the record's metadata.
        timeout_s (float): Timeout per request [s].

    Returns:
        list[Path]: The files of the record.
    """
    destination = Path(destination)
    destination.mkdir(parents=True, exist_ok=True)
    request = urllib.request.Request(f"{ZENODO_API}/{record_id}", headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(request, timeout=timeout_s) as response:
        record = json.loads(response.read())
    (destination / "record.json").write_text(json.dumps(record, indent=1), encoding="utf-8")
    paths = []
    for entry in record["files"]:
        path = destination / Path(entry["key"]).name
        expected = entry["checksum"].removeprefix("md5:")
        if not (path.exists() and _md5(path) == expected):
            request = urllib.request.Request(entry["links"]["self"], headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(request, timeout=timeout_s) as response:
                path.write_bytes(response.read())
            if _md5(path) != expected:
                raise OSError(f"checksum mismatch for {path}")
        paths.append(path)
    return paths


def _md5(path: Path) -> str:
    return hashlib.md5(path.read_bytes()).hexdigest()
