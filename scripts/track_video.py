"""Find and track a fireball in videos; write the track, the raw light curve and a figure per video (issue #30).

    python scripts/track_video.py --zenodo 21526146 --dest data/video/adalen_2020     # fetch the Ådalen videos
    python scripts/track_video.py data/video/adalen_2020/Larvik.mp4 --quiet 60 --out results/video/adalen_2020         --strip 92:168 --strip-step 6

Each video gets ``<out>/<name>/track.csv`` (frame, time, centroid, signal-to-noise, novelty, aperture flux,
saturated pixels, scale, frame glow), ``<out>/<name>/track.png`` and, with ``--strip``, ``strip.png``. Raw videos stay out of git (``data/video/`` is ignored).
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from meteorfall.video import TrackResult, fetch_zenodo_record, iter_video, track_fireball, write_track_csv

SATURATED_MARK = 5
"""Detections with at least this many saturated pixels in the aperture are marked in the figure."""


def parse_quiet(text: str) -> int | tuple[int, int]:
    if ":" in text:
        start, stop = text.split(":")
        return int(start), int(stop)
    return int(text)


def parse_range(text: str) -> tuple[int, int]:
    start, stop = text.split(":")
    return int(start), int(stop)


def parse_box(text: str) -> tuple[int, int, int, int]:
    """x0:x1,y0:y1 in pixels."""
    xs, ys = text.split(",")
    x0, x1 = (int(v) for v in xs.split(":"))
    y0, y1 = (int(v) for v in ys.split(":"))
    return x0, x1, y0, y1


def figure(result: TrackResult, title: str, path: Path) -> None:
    track = result.track
    fig = plt.figure(figsize=(15, 5.6))
    grid = fig.add_gridspec(1, 3, width_ratios=[1.5, 1.0, 1.4])
    image = fig.add_subplot(grid[0])
    image.imshow(np.clip(result.max_difference, 0, 255), cmap="gray", vmin=0, vmax=120)
    if result.mask.any():
        image.contour(result.mask, levels=[0.5], colors="tab:red", linewidths=0.6)
    image.set_title("Largest difference with the background\n(red: masked, e.g. the clock)", fontsize=10)
    image.set_xticks([]), image.set_yticks([])
    zoom = fig.add_subplot(grid[1])
    if track:
        x = np.array([d.x_px for d in track])
        y = np.array([d.y_px for d in track])
        t = np.array([d.time_s for d in track])
        sat = np.array([d.saturated_px >= SATURATED_MARK for d in track])
        image.plot(x, y, color="tab:orange", lw=1.0)
        margin = max(40.0, 0.15 * max(np.ptp(x), np.ptp(y)))
        x0, x1 = max(0, x.min() - margin), min(result.mask.shape[1], x.max() + margin)
        y0, y1 = max(0, y.min() - margin), min(result.mask.shape[0], y.max() + margin)
        image.add_patch(plt.Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, color="tab:orange", lw=1.0))
        zoom.imshow(np.clip(result.max_difference, 0, 255), cmap="gray", vmin=0, vmax=255)
        diffuse = np.array([d.scale_px > min(s.scale_px for s in track) for d in track])
        for flag, marker in ((False, "o"), (True, "s")):
            pick = diffuse == flag
            points = zoom.scatter(x[pick], y[pick], c=t[pick] - t[0], s=14, marker=marker, cmap="viridis",
                                  vmin=0, vmax=t[-1] - t[0], edgecolors=np.where(sat[pick], "red", "none"),
                                  linewidths=0.8)
        zoom.set_xlim(x0, x1), zoom.set_ylim(y1, y0)
        fig.colorbar(points, ax=zoom, fraction=0.046, label="time from first detection [s]")
        zoom.set_title(f"Track: {len(track)} frames\n(square: diffuse, red ring: 5+ saturated px)", fontsize=10)
    else:
        zoom.text(0.5, 0.5, "no track", ha="center", va="center", transform=zoom.transAxes)
    zoom.set_xlabel("x [px]"), zoom.set_ylabel("y [px]")
    curve = fig.add_subplot(grid[2])
    curve.plot(result.times_s, result.glow_dn / result.glow_dn.max(), color="0.6", lw=1.2,
               label="whole frame (glow)")
    if track:
        flux = np.array([d.flux_dn for d in track])
        scale = flux.max() if flux.max() > 0 else 1.0
        curve.plot(t, flux / scale, color="tab:blue", lw=1.2, label="fireball, aperture")
        curve.scatter(t[sat], flux[sat] / scale, s=18, color="tab:red", zorder=3, label="5+ saturated px")
    curve.set_xlabel("time from first frame [s]"), curve.set_ylabel("relative signal")
    curve.set_title("Raw light curves (camera gain not removed)", fontsize=10)
    curve.legend(fontsize=8, loc="upper left")
    fig.suptitle(title)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=110)
    plt.close(fig)


def strip(video: Path, result: TrackResult, frames: range, box: tuple[int, int, int, int] | None,
          path: Path) -> None:
    """Frames minus the background, cropped around the track (or the box x0:x1,y0:y1), with the detections."""
    background = None
    shots = []
    for index, (time_s, frame) in enumerate(iter_video(video)):
        if index == result.quiet_frames[0]:
            quiet = []
        if result.quiet_frames[0] <= index < result.quiet_frames[1]:
            quiet.append(frame)
            if index + 1 == result.quiet_frames[1]:
                background = np.median(np.asarray(quiet), axis=0)
        if index in frames:
            shots.append((index, time_s, frame))
    if box is None:
        xs = [d.x_px for d in result.track] or [result.mask.shape[1] / 2]
        ys = [d.y_px for d in result.track] or [result.mask.shape[0] / 2]
        margin = 60
        box = (int(max(0, min(xs) - margin)), int(min(result.mask.shape[1], max(xs) + margin)),
               int(max(0, min(ys) - margin)), int(min(result.mask.shape[0], max(ys) + margin)))
    x0, x1, y0, y1 = box
    on_track = {d.frame: d for d in result.track}
    columns = min(6, len(shots))
    rows = int(np.ceil(len(shots) / columns))
    width = 3.0 * (x1 - x0) / max(x1 - x0, y1 - y0) + 0.4
    height = 3.0 * (y1 - y0) / max(x1 - x0, y1 - y0) + 0.6
    fig, axes = plt.subplots(rows, columns, figsize=(columns * width, rows * height), squeeze=False)
    for ax in axes.flat:
        ax.axis("off")
    for ax, (index, time_s, frame) in zip(axes.flat, shots):
        difference = frame.astype(np.float32) - background
        ax.imshow(difference[y0:y1, x0:x1], cmap="gray", vmin=-10, vmax=120, extent=(x0, x1, y1, y0))
        if index in on_track:
            d = on_track[index]
            ax.plot(d.x_px, d.y_px, "o", mfc="none", mec="tab:orange", ms=14, mew=1.2)
        ax.set_title(f"frame {index}, {time_s:.2f} s", fontsize=9)
    fig.suptitle(f"{video.name}: frame minus background (orange: tracked)", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=90)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("videos", nargs="*", type=Path, help="video files")
    parser.add_argument("--quiet", type=parse_quiet, default=10,
                        help="frames before the fireball for the background: n (the first n) or start:stop")
    parser.add_argument("--window", type=parse_range,
                        help="look for the fireball only in frames start:stop (when a cloud or a light misleads)")
    parser.add_argument("--mask", type=parse_box, action="append", default=[],
                        help="leave out a box x0:x1,y0:y1 [px]; repeatable")
    parser.add_argument("--out", type=Path, default=Path("results/video"), help="output folder")
    parser.add_argument("--strip", type=parse_range,
                        help="also save a strip of frames start:stop (every --strip-step) around the track")
    parser.add_argument("--strip-step", type=int, default=1)
    parser.add_argument("--strip-box", type=parse_box, help="crop x0:x1,y0:y1 for the strip [px]")
    parser.add_argument("--zenodo", help="first download this Zenodo record into --dest")
    parser.add_argument("--dest", type=Path, help="folder for the Zenodo files")
    args = parser.parse_args()
    if args.zenodo:
        for path in fetch_zenodo_record(args.zenodo, args.dest or Path("data/video") / args.zenodo):
            print(path)
    for video in args.videos:
        extra = None
        if args.mask:
            first = next(iter_video(video))[1]
            extra = np.zeros(first.shape, dtype=bool)
            for x0, x1, y0, y1 in args.mask:
                extra[y0:y1, x0:x1] = True
        result = track_fireball(iter_video(video), quiet_frames=args.quiet, extra_mask=extra, window=args.window)
        out = args.out / video.stem.split()[0].split("-")[0]
        write_track_csv(result, out / "track.csv")
        figure(result, f"{video.name}: {len(result.times_s)} frames", out / "track.png")
        if args.strip:
            strip(video, result, range(args.strip[0], args.strip[1], args.strip_step), args.strip_box,
                  out / "strip.png")
        if result.track:
            first, last = result.track[0], result.track[-1]
            n_sat = sum(d.saturated_px >= SATURATED_MARK for d in result.track)
            print(f"{video.name}: track of {len(result.track)} frames, {first.time_s:.2f}-{last.time_s:.2f} s, "
                  f"({first.x_px:.0f}, {first.y_px:.0f}) -> ({last.x_px:.0f}, {last.y_px:.0f}) px, "
                  f"{n_sat} with {SATURATED_MARK}+ saturated px -> {out}")
        else:
            print(f"{video.name}: no track -> {out}")


if __name__ == "__main__":
    main()
