# Fireball Videos: Finding and Tracking the Fireball

Issue #30 set out to turn videos of a fireball into the inputs MeteorFall needs: the trajectory and a light curve with the flare times. Video from network cameras and casual cameras (security, dashboard, phone) is often the only record of a meteorite fall. This page covers the step that runs without a person: finding the fireball in each frame, following it, and measuring its raw brightness. The rest of the way to a trajectory is left to the networks and to WMPL ([below](#from-video-to-trajectory)).

```bash
pip install -e ".[video]"     # OpenCV, to read the videos
python scripts/track_video.py --zenodo 21526146 --dest data/video/adalen_2020          # the Ådalen record
python scripts/track_video.py data/video/adalen_2020/Larvik.mp4 --quiet 60 --out results/video/adalen_2020 \
    --strip 92:170 --strip-step 6
```

`results/video/<fall>/<camera>/track.csv` holds one row per frame where the fireball was found: time, centroid, signal-to-noise ratio, novelty, aperture flux, saturated pixels and the glow of the whole frame. `track.png` shows the track and the light curves, `strip.png` the frames. Raw videos are downloaded on demand into `data/video/`, which git ignores: they belong to the people who filmed them.

## How It Works

`meteorfall.video.track_fireball`:

1. **Background.** The median of quiet frames before the fireball (`--quiet`). Static objects cancel, including a grid burned into the image. Areas that change during the quiet frames are masked. A clock's digits change by over 100 DN (Larvik: 230), so the box around them is widened along the line of text, to cover the digits that change later. Flickering lights change by a few tens of DN and get a 3 px border only.
2. **Detection** at two scales: a point (2 px), and a blob (8 px) for a fireball seen through haze. Each frame minus the background is high-passed to remove the glow the fireball casts on the sky. The local maxima above 6 times the robust noise are the candidates.
3. **Novelty.** For each candidate, the brightening since the previous frame at its place. It is high where the head arrives and near zero on a light or a lit cloud. It is what tells the fireball from a steady light; signal-to-noise alone does not.
4. **Tracking.** Tracks grow from the most novel candidates, with a constant-velocity prediction. Once six points are known, the track follows its straight line in the image (a meteor path is a great circle), weighted towards the sharp detections. After a gap of more than three frames, a detection must lie on that line and be confirmed in the next frames. Steady ends are trimmed, and tracks that move less than 15 px are dropped. The track with the most novelty is the fireball.
5. **Light curves.** The flux in an aperture at the head, with the saturated pixels counted, and the glow of the whole frame. Both are raw: the camera's gain is not removed.

The times are the video container's presentation times, so a video with a variable frame rate keeps its real timing. They count from the first frame; the absolute time comes from the station, e.g. the clock burned into the image (not read automatically).

## Test on Ådalen (2020)

The Ådalen iron fall (Sweden, 2020-11-07) has its raw observations open on Zenodo (doi:10.5281/zenodo.21526146, CC BY 4.0; Moilanen, Gritsevich & Visuri 2026, arXiv:2602.15440). The record contains three videos and seven images. The paper gives the four sites used for the trajectory, their star-fit residuals (0.4–0.8 px) and the reference trajectory (Kyrylenko et al. 2023): from 81.5 km to 11.3 km at 17.5 km/s.

| Camera | Video | Tracked automatically | Usable for |
|---|---|---|---|
| Larvik (Norwegian network) | 2048×1536, 15 fps, 12 s; the network's az/alt grid and star labels burned in | 58 frames, 6.20–10.80 s: sharp 6.20–8.00 s, through cloud to 9.4 s, at the horizon 10.27–10.80 s | Positions and timing; the lowest point seen |
| Tampere | 1920×1080, 3.1 fps, 22 s; clouds | No: a cloud edge lit by the fireball is followed instead | Needs a person |
| Harestua | 1920×1080, 10 fps, 5 s; behind trees | Glow through the trees only; the head is not seen | The time of the brightening |

### Larvik

![Larvik: track and light curves](figures/video_larvik_track.png)

![Larvik: frames minus the background](figures/video_larvik_strip.png)

The fireball crosses the image near the eastern horizon, about 380 km away, moving towards the horizon.
- **6.20–8.00 s:** a sharp head, 28 frames. It moves at 51 px/s, and the points lie within 0.9 px (RMS) of a straight line.
- **8.0–9.4 s:** the head is seen through cloud as a glow tens of pixels wide. Here the track takes the brightest point of the glow, which is less precise.
- **9.4–10.3 s:** no position. The cloud is lit over a wide area, and the frame's glow peaks at 9.7 s.
- **10.27–10.80 s:** the head again, low over the horizon at x ≈ 1952 px. The paper notes that Larvik recorded the lowest observed height (11.4 km), which makes these frames the most valuable of the video.

The aperture flux peaks at 7.2 s, but this curve follows only the sharp head. The glow of the whole frame peaks at 9.7 s, when the fireball is behind the cloud. The camera's gain changes too: the saturated pixels of the street lights in view drop from 66 to 35 as the fireball brightens. So neither curve is a magnitude yet.

### Tampere: where a person is needed

![Tampere: frames minus the background](figures/video_tampere_strip.png)

The fireball is visible low among the trees for four frames (42–46, 13.65–14.95 s; 3 fps). Then the camera's gain brightens the whole cloudy sky. The fireball is found in frames 44 and 45, where it is by far the most novel candidate (novelty 218 and 273, against under 100 for any other). But it moves only 2 px before going behind a tree, and a two-frame track is too short. The tree edges flicker during the quiet frames, so 88% of that area is masked. The tracker follows a lit cloud edge instead, even with `--window 42:60`. A person marking the fireball in two or three frames would do better.

## Limits

- **Diffuse phases:** a fireball behind haze or cloud gives a glow, not a point. Positions taken there are rough and should get low weight in the triangulation.
- **Saturation:** counted per detection, not corrected. At Larvik the head saturates at most a few pixels: the camera lowers its gain.
- **Quiet frames:** the background needs frames before the fireball. For a clock to be masked, its last digit must change during them (Larvik: `--quiet 60`, 4 s).
- **Short or hidden tracks:** fewer than about six detections, or a fireball near trees and buildings, need a person.
- **Moving cameras** (dashboard, handheld) are not handled: the background would have to be registered frame by frame first.

## From Video to Trajectory

Issue #30 stopped after this step. Calibrating the cameras and triangulating were dropped: network cameras are calibrated by their networks, which solve the trajectories themselves ([where to get them](screening.md#where-to-ask-for-a-trajectory)), and casual footage needs landmarks measured at each site. A start on star calibration is kept on the branch `video-calibration`.

For a fall seen only on cameras that no network calibrated, the route uses existing tools:

1. **Directions:** the azimuth and altitude of the fireball in each frame, from a star calibration (SkyFit2 in the Global Meteor Network's RMS software) or from landmarks (a map, or a photo taken from the same spot by day). Tracking (above) gives the pixels and times.
2. **Triangulation:** WMPL's trajectory solver (`wmpl.Trajectory`, MIT licence, Vida et al. 2020) takes the directions and sites of two or more cameras and writes a `*_report.txt`.
3. **Into MeteorFall:** `python scripts/import_wmpl.py <report> <fall>`, then `scripts/analyse.py`.

WMPL needs NumPy below 2.0, so it goes in its own environment, not in MeteorFall's.
