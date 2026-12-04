"""Animation of the meteoroid's approach, from the Solar System down to the strewn field.

The animation is one continuous camera move in six stages (frame counts in
:class:`Storyboard`):

1. **Heliocentric.** Top view of the ecliptic over the last two years;
   Mercury to Jupiter move on their JPL-ephemeris orbits, the meteoroid on
   its two-body orbit with a fading trail.
2. **Zoom.** The view shrinks onto the Earth while the frame of reference
   moves from the Sun to the Earth.
3. **Geocentric.** The final two days: the Moon's orbit and the meteoroid
   approaching from its radiant.
4. **Descent.** The camera turns from the ecliptic view to a side view of
   the fall site while the meteoroid reaches the top of the luminous
   trajectory.
5. **Fall.** The observed luminous trajectory and the fragments of one
   simulated fall on their way to the ground.
6. **Strewn field.** The camera looks straight down at the Monte Carlo
   ground fragments and the recovered meteorites.

Geometry: an orthographic camera (centre, orientation, half-height of the
view) looks at a scene in the heliocentric J2000 ecliptic frame [km]. The
meteoroid moves on a fixed two-body ellipse: this is for visualisation, not
an N-body integration, and it ignores the Earth's gravity, so the final
approach is a straight line. The ellipse is translated by a constant so
that it meets the start of the observed luminous trajectory at the epoch;
the position implied by the elements can differ from the ephemeris Earth
(for example if the orbit used a barycentric Earth state), which is
invisible in the Solar System but not next to the Earth. Earth-fixed
objects (fall site, trajectory, fragments) turn with the Earth until the
epoch and then stay fixed. The Earth is a shaded sphere without coastlines.
"""

from collections.abc import Sequence
from dataclasses import dataclass
from datetime import datetime, timedelta
from enum import Enum
import math
from typing import Protocol

from matplotlib.animation import FuncAnimation
from matplotlib.artist import Artist
from matplotlib.collections import LineCollection
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch
from matplotlib.path import Path
import numpy as np
from scipy.spatial.transform import Rotation, Slerp

from ..cases import FallObservation, RecoveredMeteorite
from ..constants import AU_KM, MU_SUN_KM3_S2
from ..ephemeris import PLANETS
from ..frames import ecef_to_gcrs_matrix, equatorial_to_ecliptic
from ..geodesy import enu_to_ecef_vector, lla_to_ecef
from ..kepler import KeplerianElements, positions_at_true_anomalies, propagate_two_body
from ..simulation import Outcome
from ..strewn_field import TrackFrame
from .solar_system import MAIN_BELT_AU
from .style import BLUE_RAMP, DARK, Theme, halo, mass_axis_formatter, mass_norm, new_figure, theme_context
from .trajectory import FragmentPath

DAY_S = 86400.0
SIDE_VIEW_ELEVATION_DEG = 22.0
"""Elevation of the viewing direction in the side view of the fall [deg]."""
CONTENT_BOX = ((-0.9, 0.9), (-0.82, 0.62))
"""Screen region (x and y, in units of the half-height) that the views of the fall site fill, clear of the text."""
GROUND_GRID_SPACING_KM = 2.0
APPROACH_VIEW_SCALE = 1.5
"""Half-height of the approach views as a multiple of the Earth-meteoroid distance."""
APPROACH_FOCUS = 0.3
"""Position of the approach-view centre on the line from the Earth (0) to the meteoroid (1)."""
TRAIL_FRAMES = 30
PRE_ENTRY_S = 2.0
"""The fall stage starts this long before the first observed point, so the meteoroid is seen arriving [s]."""
LUMINOUS_PHASE_S = 6.0
"""Fall time shown at the pace of the luminous flight before the clock turns logarithmic [s]."""


class Stage(Enum):
    """Stages of the animation, in order."""

    HELIOCENTRIC = "heliocentric"
    ZOOM = "zoom"
    GEOCENTRIC = "geocentric"
    DESCENT = "descent"
    FALL = "fall"
    FIELD = "field"


@dataclass(frozen=True)
class Storyboard:
    """Frame counts of the stages and the times at which they change.

    Attributes:
        heliocentric_frames (int): Frames of stage 1.
        zoom_frames (int): Frames of stage 2.
        geocentric_frames (int): Frames of stage 3.
        descent_frames (int): Frames of stage 4.
        fall_frames (int): Frames of stage 5.
        field_frames (int): Frames of the camera move of stage 6.
        hold_frames (int): Still frames at the end.
        heliocentric_span_days (float): Start of the animation before the epoch [days].
        zoom_start_days (float): Start of the zoom before the epoch [days].
        geocentric_start_days (float): Start of the geocentric stage before the epoch [days].
        descent_start_s (float): Start of the descent before the epoch [s].
        luminous_share (float): Share of the fall frames spent on the arrival and the luminous flight.
        fps (int): Frames per second.
    """

    heliocentric_frames: int = 110
    zoom_frames: int = 40
    geocentric_frames: int = 36
    descent_frames: int = 34
    fall_frames: int = 36
    field_frames: int = 30
    hold_frames: int = 30
    heliocentric_span_days: float = 700.0
    zoom_start_days: float = 30.0
    geocentric_start_days: float = 2.0
    descent_start_s: float = 1800.0
    luminous_share: float = 0.4
    fps: int = 10

    @property
    def stage_frames(self) -> list[tuple[Stage, int]]:
        """Frame count of each stage; the hold frames belong to the last stage."""
        return [
            (Stage.HELIOCENTRIC, self.heliocentric_frames),
            (Stage.ZOOM, self.zoom_frames),
            (Stage.GEOCENTRIC, self.geocentric_frames),
            (Stage.DESCENT, self.descent_frames),
            (Stage.FALL, self.fall_frames),
            (Stage.FIELD, self.field_frames + self.hold_frames),
        ]

    @property
    def n_frames(self) -> int:
        """Total number of frames."""
        return sum(count for _, count in self.stage_frames)


@dataclass(frozen=True)
class Camera:
    """Orthographic camera.

    Attributes:
        centre_km (np.ndarray): Point at the centre of the view, heliocentric ecliptic [km].
        rotation (np.ndarray): 3x3 matrix whose rows are the screen-right,
            screen-up and towards-the-viewer unit vectors.
        half_height_km (float): Half the height of the view [km].
    """

    centre_km: np.ndarray
    rotation: np.ndarray
    half_height_km: float

    def project(self, points_km: np.ndarray) -> np.ndarray:
        """Screen x and y in units of the half-height, and depth towards the viewer [km], shape (n, 3)."""
        camera = (np.atleast_2d(points_km) - self.centre_km) @ self.rotation.T
        camera[:, :2] /= self.half_height_km
        return camera


class PlanetPositions(Protocol):
    """What the scene needs from an ephemeris (see :class:`~meteorfall.ephemeris.PlanetEphemeris`)."""

    def heliocentric_ecliptic(self, body: str, epochs_utc: Sequence[datetime]) -> np.ndarray: ...

    def geocentric_ecliptic(self, body: str, epochs_utc: Sequence[datetime]) -> np.ndarray: ...

    def orbit_track(self, body: str, epoch_utc: datetime, n_samples: int = 361) -> np.ndarray: ...


@dataclass(frozen=True)
class ApproachScene:
    """Everything the animation draws, sampled at every frame; heliocentric J2000 ecliptic [km] unless noted.

    Attributes:
        epoch_utc (datetime): Epoch of the first observed trajectory point.
        storyboard (Storyboard): Stage lengths.
        stages (list[Stage]): Stage of each frame.
        progress (np.ndarray): Progress within the stage, 0 to 1, per frame.
        orbit_time_s (np.ndarray): Time relative to the epoch, <= 0 [s], per frame.
        fall_time_s (np.ndarray): Time since the first observed point [s], per frame of
            the last two stages (negative just before the entry) and 0 before them.
        cameras (list[Camera]): Camera of each frame.
        trail_weight (np.ndarray): Weight of the Earth in the frame of
            reference of the trail (0 heliocentric, 1 geocentric), per frame.
        planets (dict[str, np.ndarray]): Planet positions, shape (F, 3).
        planet_tracks (dict[str, np.ndarray]): One orbit of each planet, shape (n, 3).
        moon (np.ndarray): Moon positions, shape (F, 3).
        moon_orbit_geocentric (np.ndarray): One lunar orbit around the epoch, geocentric, shape (n, 3).
        meteoroid (np.ndarray): Meteoroid positions, shape (F, 3).
        meteoroid_orbit (np.ndarray): The meteoroid ellipse, shape (n, 3).
        anchor_offset_km (float): Length of the translation applied to the
            two-body orbit so that it meets the luminous trajectory [km].
        earth_to_ecliptic (np.ndarray): ECEF-to-ecliptic rotation, shape (F, 3, 3).
        earth_radius_km (float): Radius of the drawn Earth sphere (geocentric radius of the site) [km].
        site_ecef_m (np.ndarray): Origin of the track frame, ECEF [m].
        track_axes_ecef (np.ndarray): Along-track, left and up unit vectors at the site, ECEF rows.
        luminous_ecef_m (np.ndarray): Start and end of the luminous trajectory, ECEF [m], shape (2, 3).
        luminous_duration_s (float): Duration of the luminous flight at the entry speed [s].
        luminous_heights_km (tuple[float, float]): Height of its start and end [km].
        fragment_paths (list[FragmentPath]): Fragments of one simulated fall.
        impacts_ecef_m (np.ndarray): Ground fragments of all runs, ECEF [m], shape (n, 3).
        impact_masses_kg (np.ndarray): Their masses [kg].
        n_runs (int): Number of simulated falls behind the impacts.
        recoveries_ecef_m (np.ndarray): Recovered meteorites, ECEF [m], shape (m, 3).
        recovery_masses_kg (np.ndarray): Their masses [kg].
        ephemeris_name (str): Name of the planetary ephemeris, for the caption.
        title (str): Title of the animation.
        site (str): Where the fall happened, for the descent caption.
    """

    epoch_utc: datetime
    storyboard: Storyboard
    stages: list[Stage]
    progress: np.ndarray
    orbit_time_s: np.ndarray
    fall_time_s: np.ndarray
    cameras: list[Camera]
    trail_weight: np.ndarray
    planets: dict[str, np.ndarray]
    planet_tracks: dict[str, np.ndarray]
    moon: np.ndarray
    moon_orbit_geocentric: np.ndarray
    meteoroid: np.ndarray
    meteoroid_orbit: np.ndarray
    anchor_offset_km: float
    earth_to_ecliptic: np.ndarray
    earth_radius_km: float
    site_ecef_m: np.ndarray
    track_axes_ecef: np.ndarray
    luminous_ecef_m: np.ndarray
    luminous_duration_s: float
    luminous_heights_km: tuple[float, float]
    fragment_paths: list[FragmentPath]
    impacts_ecef_m: np.ndarray
    impact_masses_kg: np.ndarray
    n_runs: int
    recoveries_ecef_m: np.ndarray
    recovery_masses_kg: np.ndarray
    ephemeris_name: str
    title: str = "Meteorite fall"
    site: str = "the fall site"

    @property
    def n_frames(self) -> int:
        """Number of frames."""
        return len(self.stages)

    def earth_fixed(self, ecef_m: np.ndarray, frame: int) -> np.ndarray:
        """Scene positions [km] of Earth-fixed points (ECEF [m]) at a frame, shape (n, 3)."""
        return self.planets["Earth"][frame] + np.atleast_2d(ecef_m) @ self.earth_to_ecliptic[frame].T / 1e3


@dataclass(frozen=True)
class LocalViews:
    """The two views of the fall site, in track axes (along, left, up).

    Attributes:
        side_target_ecef_m (np.ndarray): Centre of the side view, ECEF [m].
        side_rotation (np.ndarray): Camera rows of the side view in track axes.
        side_half_height_km (float): Half-height of the side view [km].
        map_target_ecef_m (np.ndarray): Centre of the map view, ECEF [m].
        map_half_height_km (float): Half-height of the map view [km].
    """

    side_target_ecef_m: np.ndarray
    side_rotation: np.ndarray
    side_half_height_km: float
    map_target_ecef_m: np.ndarray
    map_half_height_km: float


def smootherstep(x: float | np.ndarray) -> float | np.ndarray:
    """Ease-in-out on [0, 1] with zero first and second derivatives at both ends."""
    x = np.clip(x, 0.0, 1.0)
    return x * x * x * (x * (6.0 * x - 15.0) + 10.0)


def log_interpolate(start: float, end: float, fraction: float | np.ndarray) -> float | np.ndarray:
    """Geometric interpolation between two positive values."""
    return start * (end / start) ** np.asarray(fraction)


def log_ramp(value: float, start: float, end: float) -> float:
    """0 at ``start``, 1 at ``end``, linear in log(value) in between, clipped."""
    return float(np.clip(math.log(value / start) / math.log(end / start), 0.0, 1.0))


def build_approach_scene(
    observation: FallObservation,
    elements: KeplerianElements,
    ephemeris: PlanetPositions,
    fragment_paths: Sequence[FragmentPath],
    impact_points_deg: np.ndarray,
    impact_masses_kg: np.ndarray,
    n_runs: int,
    recoveries: Sequence[RecoveredMeteorite],
    storyboard: Storyboard = Storyboard(),
    ephemeris_name: str = "DE440s",
    title: str | None = None,
    site: str = "the fall site",
) -> ApproachScene:
    """Sample the ephemeris, the meteoroid orbit and the camera path at every frame.

    Args:
        observation (FallObservation): Observed trajectory and epoch.
        elements (KeplerianElements): Heliocentric ecliptic elements of the
            meteoroid at the epoch (elliptic).
        ephemeris (PlanetPositions): Planet and Moon positions, e.g. a
            :class:`~meteorfall.ephemeris.PlanetEphemeris`.
        fragment_paths (Sequence[FragmentPath]): Fragments of one simulated fall.
        impact_points_deg (np.ndarray): Latitude and longitude of the ground
            fragments of all runs [deg], shape (n, 2).
        impact_masses_kg (np.ndarray): Their masses [kg].
        n_runs (int): Number of runs behind the impacts, for the caption.
        recoveries (Sequence[RecoveredMeteorite]): Recovered meteorites.
        storyboard (Storyboard): Stage lengths.
        ephemeris_name (str): Name of the ephemeris, for the caption.
        title (str | None): Title of the animation (default: the observation's
            name and date).
        site (str): Where the fall happened, e.g. "Michigan".

    Returns:
        ApproachScene: The sampled scene.
    """
    landing_times = [path.time_s[-1] for path in fragment_paths if path.outcome is Outcome.GROUND]
    stages, progress, orbit_time, fall_time = _plan_frames(storyboard, max(landing_times, default=60.0))
    epochs = [observation.epoch_utc + timedelta(seconds=float(t)) for t in orbit_time]

    planets = {name: ephemeris.heliocentric_ecliptic(name, epochs) for name in PLANETS}
    planet_tracks = {name: ephemeris.orbit_track(name, observation.epoch_utc) for name in PLANETS}
    lunar_month = [observation.epoch_utc + timedelta(days=float(d)) for d in np.linspace(-13.7, 13.7, 241)]
    earth_to_ecliptic = np.array([equatorial_to_ecliptic(ecef_to_gcrs_matrix(epoch)) for epoch in epochs])

    earth_at_epoch = ephemeris.heliocentric_ecliptic("Earth", [observation.epoch_utc])[0]
    entry_at_epoch = earth_at_epoch + equatorial_to_ecliptic(ecef_to_gcrs_matrix(observation.epoch_utc)) @ (
        observation.start_ecef / 1e3
    )
    offset = entry_at_epoch - propagate_two_body(elements, MU_SUN_KM3_S2, np.array([0.0]))[0]
    meteoroid = propagate_two_body(elements, MU_SUN_KM3_S2, orbit_time) + offset

    frame = TrackFrame.from_observation(observation)
    site_ecef = lla_to_ecef(frame.origin_lat_deg, frame.origin_lon_deg, frame.origin_height_m)
    track_axes = _track_axes_ecef(frame)
    luminous = np.array([observation.start_ecef, observation.end_ecef])
    impacts = np.array([lla_to_ecef(lat, lon, observation.ground_height_m) for lat, lon in impact_points_deg])
    recovered = np.array([lla_to_ecef(m.lat_deg, m.lon_deg, observation.ground_height_m) for m in recoveries])
    impacts, recovered = impacts.reshape(-1, 3), recovered.reshape(-1, 3)
    views = _local_views(site_ecef, track_axes, luminous, np.vstack([impacts, recovered, site_ecef]))

    helio_half_height = 1.06 * max(np.abs(track[:, :2]).max() for track in planet_tracks.values())
    cameras, trail_weight = _camera_path(
        stages, progress, planets["Earth"], meteoroid, earth_to_ecliptic, helio_half_height, track_axes, views
    )
    return ApproachScene(
        epoch_utc=observation.epoch_utc,
        storyboard=storyboard,
        stages=stages,
        progress=progress,
        orbit_time_s=orbit_time,
        fall_time_s=fall_time,
        cameras=cameras,
        trail_weight=trail_weight,
        planets=planets,
        planet_tracks=planet_tracks,
        moon=ephemeris.heliocentric_ecliptic("Moon", epochs),
        moon_orbit_geocentric=ephemeris.geocentric_ecliptic("Moon", lunar_month),
        meteoroid=meteoroid,
        meteoroid_orbit=positions_at_true_anomalies(elements, np.linspace(0.0, 2.0 * math.pi, 721)) + offset,
        anchor_offset_km=float(np.linalg.norm(offset)),
        earth_to_ecliptic=earth_to_ecliptic,
        earth_radius_km=float(np.linalg.norm(site_ecef) / 1e3),
        site_ecef_m=site_ecef,
        track_axes_ecef=track_axes,
        luminous_ecef_m=luminous,
        luminous_duration_s=float(np.linalg.norm(luminous[1] - luminous[0]) / observation.entry_speed_m_s),
        luminous_heights_km=(observation.start_height_m / 1e3, observation.end_height_m / 1e3),
        fragment_paths=list(fragment_paths),
        impacts_ecef_m=impacts,
        impact_masses_kg=np.asarray(impact_masses_kg, dtype=float),
        n_runs=n_runs,
        recoveries_ecef_m=recovered,
        recovery_masses_kg=np.array([m.mass_kg for m in recoveries]),
        ephemeris_name=ephemeris_name,
        title=title or f"{observation.name}, {observation.epoch_utc:%d %B %Y}",
        site=site,
    )


def _plan_frames(storyboard: Storyboard, last_landing_s: float) -> tuple[list[Stage], np.ndarray, np.ndarray, np.ndarray]:
    """Stage, progress within the stage, orbit time and fall time of every frame."""
    board = storyboard
    stages, progress = [], []
    for stage, count in board.stage_frames:
        stages += [stage] * count
        steps = board.field_frames if stage is Stage.FIELD else count
        progress.append(np.minimum(np.arange(count) / max(steps, 1), 1.0))
    progress = np.concatenate(progress)
    stage_of = np.array([stage.value for stage in stages])

    def where(stage: Stage) -> np.ndarray:
        return stage_of == stage.value

    span, zoom_start = board.heliocentric_span_days, board.zoom_start_days
    orbit_time = np.zeros(len(stages))
    orbit_time[where(Stage.HELIOCENTRIC)] = -DAY_S * (span - (span - zoom_start) * progress[where(Stage.HELIOCENTRIC)])
    orbit_time[where(Stage.ZOOM)] = -DAY_S * log_interpolate(
        zoom_start, board.geocentric_start_days, progress[where(Stage.ZOOM)]
    )
    orbit_time[where(Stage.GEOCENTRIC)] = -log_interpolate(
        board.geocentric_start_days * DAY_S, board.descent_start_s, progress[where(Stage.GEOCENTRIC)]
    )
    orbit_time[where(Stage.DESCENT)] = -log_interpolate(
        board.descent_start_s, PRE_ENTRY_S, progress[where(Stage.DESCENT)]
    )

    # Fall stage: linear clock from just before the entry through the luminous flight, then logarithmic.
    final_fall_time = max(last_landing_s, LUMINOUS_PHASE_S)
    fall_progress = progress[where(Stage.FALL)]
    share = board.luminous_share
    fall_time = np.zeros(len(stages))
    fall_time[where(Stage.FALL)] = np.where(
        fall_progress < share,
        -PRE_ENTRY_S + (PRE_ENTRY_S + LUMINOUS_PHASE_S) * fall_progress / share,
        log_interpolate(LUMINOUS_PHASE_S, final_fall_time, np.clip((fall_progress - share) / (1.0 - share), 0, 1)),
    )
    fall_time[where(Stage.FIELD)] = final_fall_time
    orbit_time[where(Stage.FALL)] = np.minimum(fall_time[where(Stage.FALL)], 0.0)
    return stages, progress, orbit_time, fall_time


def _track_axes_ecef(frame: TrackFrame) -> np.ndarray:
    """Along-track, left-of-track and up unit vectors at the track-frame origin, ECEF rows."""
    azimuth = math.radians(frame.azimuth_deg)
    lat, lon = frame.origin_lat_deg, frame.origin_lon_deg
    along = enu_to_ecef_vector(math.sin(azimuth), math.cos(azimuth), 0.0, lat, lon)
    left = enu_to_ecef_vector(-math.cos(azimuth), math.sin(azimuth), 0.0, lat, lon)
    return np.array([along, left, enu_to_ecef_vector(0.0, 0.0, 1.0, lat, lon)])


def _local_views(site: np.ndarray, track_axes: np.ndarray, luminous: np.ndarray, ground: np.ndarray) -> LocalViews:
    """Side view framing the luminous trajectory and the field, and map view framing the field."""
    elevation = math.radians(SIDE_VIEW_ELEVATION_DEG)
    # Screen right along the track; the viewer stands right of the track, looking down at the elevation angle.
    side_rotation = np.array(
        [
            [1.0, 0.0, 0.0],
            [0.0, math.sin(elevation), math.cos(elevation)],
            [0.0, -math.cos(elevation), math.sin(elevation)],
        ]
    )
    luminous_track = (luminous - site) @ track_axes.T / 1e3
    ground_track = (ground - site) @ track_axes.T / 1e3
    side_centre, side_half = _fit_to_content_box(np.vstack([luminous_track, ground_track]) @ side_rotation.T)
    side_target = site + 1e3 * (side_centre[0] * track_axes[0] + side_centre[1] / math.cos(elevation) * track_axes[2])
    map_centre, map_half = _fit_to_content_box(ground_track)
    return LocalViews(
        side_target_ecef_m=side_target,
        side_rotation=side_rotation,
        side_half_height_km=side_half,
        map_target_ecef_m=site + 1e3 * (map_centre[0] * track_axes[0] + map_centre[1] * track_axes[1]),
        map_half_height_km=max(map_half, 1.0),
    )


def _fit_to_content_box(screen_km: np.ndarray) -> tuple[np.ndarray, float]:
    """View centre (screen x, y [km]) and half-height [km] that fit points into :data:`CONTENT_BOX`."""
    low, high = screen_km[:, :2].min(axis=0), screen_km[:, :2].max(axis=0)
    (x0, x1), (y0, y1) = CONTENT_BOX
    half_height = float(max((high[0] - low[0]) / (x1 - x0), (high[1] - low[1]) / (y1 - y0)))
    box_centre = np.array([0.5 * (x0 + x1), 0.5 * (y0 + y1)])
    return 0.5 * (low + high) - box_centre * half_height, half_height


def _camera_path(
    stages: list[Stage],
    progress: np.ndarray,
    earth: np.ndarray,
    meteoroid: np.ndarray,
    earth_to_ecliptic: np.ndarray,
    helio_half_height_km: float,
    track_axes: np.ndarray,
    views: LocalViews,
) -> tuple[list[Camera], np.ndarray]:
    """Camera and trail frame of reference of every frame.

    Zooms keep a point fixed relative to the view size: the offset between
    the old and the new centre shrinks with the half-height, so the new
    centre never leaves the screen while it moves to the middle.
    """

    def earth_fixed(ecef_m: np.ndarray, frame: int) -> np.ndarray:
        return earth[frame] + earth_to_ecliptic[frame] @ ecef_m / 1e3

    def local_rotation(rows_in_track_axes: np.ndarray, frame: int) -> np.ndarray:
        return rows_in_track_axes @ track_axes @ earth_to_ecliptic[frame].T

    def approach_half_height(frame: int) -> float:
        return APPROACH_VIEW_SCALE * float(np.linalg.norm(meteoroid[frame] - earth[frame]))

    def approach_focus(frame: int) -> np.ndarray:
        """Point between the Earth and the meteoroid that the approach views centre on."""
        return earth[frame] + APPROACH_FOCUS * (meteoroid[frame] - earth[frame])

    geocentric_half = approach_half_height(stages.index(Stage.GEOCENTRIC))
    descent_half = approach_half_height(stages.index(Stage.DESCENT))
    side_half, map_half = views.side_half_height_km, views.map_half_height_km

    cameras, trail_weight = [], np.ones(len(stages))
    for k, (stage, s) in enumerate(zip(stages, progress)):
        ease = float(smootherstep(s))
        if stage is Stage.HELIOCENTRIC:
            cameras.append(Camera(np.zeros(3), np.eye(3), helio_half_height_km))
            trail_weight[k] = 0.0
        elif stage is Stage.ZOOM:
            half = float(log_interpolate(helio_half_height_km, geocentric_half, ease))
            sun_weight = half / helio_half_height_km * (1.0 - ease)
            cameras.append(Camera(approach_focus(k) * (1.0 - sun_weight), np.eye(3), half))
            trail_weight[k] = 1.0 - sun_weight
        elif stage is Stage.GEOCENTRIC:
            cameras.append(Camera(approach_focus(k), np.eye(3), approach_half_height(k)))
        elif stage is Stage.DESCENT:
            half = float(log_interpolate(descent_half, side_half, ease))
            target = earth_fixed(views.side_target_ecef_m, k)
            rotation = _slerp(np.eye(3), local_rotation(views.side_rotation, k), ease)
            focus = approach_focus(k)
            cameras.append(Camera(target + (focus - target) * half / descent_half * (1.0 - ease), rotation, half))
        elif stage is Stage.FALL:
            target = earth_fixed(views.side_target_ecef_m, k)
            cameras.append(Camera(target, local_rotation(views.side_rotation, k), side_half))
        else:
            half = float(log_interpolate(side_half, map_half, ease))
            start, end = earth_fixed(views.side_target_ecef_m, k), earth_fixed(views.map_target_ecef_m, k)
            rotation = _slerp(local_rotation(views.side_rotation, k), local_rotation(np.eye(3), k), ease)
            cameras.append(Camera(end + (start - end) * half / side_half * (1.0 - ease), rotation, half))
    return cameras, trail_weight


def _slerp(start: np.ndarray, end: np.ndarray, fraction: float) -> np.ndarray:
    """Spherical interpolation between two rotation matrices."""
    return Slerp([0.0, 1.0], Rotation.from_matrix(np.stack([start, end])))([fraction]).as_matrix()[0]


# Rendering ---------------------------------------------------------------------


def nice_value(target: float) -> float:
    """Largest 1, 2 or 5 times a power of ten not above ``target``."""
    power = 10.0 ** math.floor(math.log10(target))
    return max(step * power for step in (1.0, 2.0, 5.0) if step * power <= target)


def scale_bar(target_km: float) -> tuple[float, str]:
    """Round scale-bar length [km] not above ``target_km`` and its label, in AU, km or m."""
    if target_km >= 0.05 * AU_KM:
        length_au = nice_value(target_km / AU_KM)
        return length_au * AU_KM, f"{length_au:g} AU"
    if target_km >= 1.0:
        length = nice_value(target_km)
        return length, f"{length:,.0f} km"
    length_m = nice_value(target_km * 1e3)
    return length_m / 1e3, f"{length_m:,.0f} m"


def format_countdown(seconds_before: float) -> str:
    """Time before the first observed point, in days, hours, minutes or seconds."""
    if seconds_before >= 3.0 * DAY_S:
        return f"T \N{MINUS SIGN} {seconds_before / DAY_S:,.0f} days"
    if seconds_before >= 3.0 * 3600.0:
        return f"T \N{MINUS SIGN} {seconds_before / 3600.0:.0f} h"
    if seconds_before >= 120.0:
        return f"T \N{MINUS SIGN} {seconds_before / 60.0:.0f} min"
    if seconds_before >= 10.0:
        return f"T \N{MINUS SIGN} {seconds_before:.0f} s"
    return f"T \N{MINUS SIGN} {seconds_before:.1f} s"


class ApproachAnimator:
    """Draws the frames of an :class:`ApproachScene` on one square figure.

    Args:
        scene (ApproachScene): The sampled scene.
        theme (Theme): Colours (the dark theme by default).
        size_in (float): Width and height of the figure [in].
    """

    def __init__(self, scene: ApproachScene, theme: Theme = DARK, size_in: float = 6.0) -> None:
        self.scene = scene
        self.theme = theme
        masses = [path.mass_kg[0] for path in scene.fragment_paths if path.mass_kg[0] >= 1e-3]
        self.norm = mass_norm(np.concatenate([masses, scene.impact_masses_kg]))
        self.colormap = theme.mass_colormap()
        self.day_colour = np.array(to_rgb(BLUE_RAMP[8]))
        self.night_colour = 0.8 * np.array(to_rgb(theme.surface)) + 0.2 * np.array(to_rgb(BLUE_RAMP[12]))
        self._graticule_ecef = _graticule_ecef(scene.earth_radius_km * 1e3)
        self._ground_grid_ecef = _ground_grid_ecef(scene)
        with theme_context(theme):
            self.figure = new_figure(size_in, size_in, layout=None)
            self.axes = self.figure.add_axes((0.0, 0.0, 1.0, 1.0))
            self.axes.set_xlim(-1.0, 1.0)
            self.axes.set_ylim(-1.0, 1.0)
            self.axes.set_aspect("equal")
            self.axes.set_axis_off()
            self._create_artists()

    def animation(self) -> FuncAnimation:
        """The animation, one call of :meth:`draw_frame` per frame."""
        return FuncAnimation(
            self.figure,
            self.draw_frame,
            frames=self.scene.n_frames,
            interval=1000.0 / self.scene.storyboard.fps,
            blit=False,
        )

    # Artists -------------------------------------------------------------------

    def _create_artists(self) -> None:
        theme, axes, figure = self.theme, self.axes, self.figure
        secondary = theme.ink_secondary
        self.belt = axes.add_patch(PathPatch(Path(np.zeros((1, 2))), facecolor=theme.context_fill, edgecolor="none",
                                             zorder=1))  # fmt: skip
        self.planet_orbits = {
            name: axes.plot([], [], color=secondary, linewidth=0.75, alpha=0.7, zorder=2)[0] for name in PLANETS
        }
        self.meteoroid_orbit = axes.plot([], [], color=theme.model, linewidth=1.0, zorder=2)[0]
        self.moon_orbit = axes.plot([], [], color=secondary, linewidth=0.75, zorder=2)[0]
        self.earth_image = axes.imshow(np.zeros((2, 2, 4)), extent=(-1.0, 1.0, -1.0, 1.0), origin="lower",
                                       interpolation="bilinear", zorder=3)  # fmt: skip
        self.graticule = axes.add_collection(LineCollection([], colors=secondary, linewidths=0.5, zorder=4))
        self.ground_grid = axes.add_collection(LineCollection([], colors=theme.axis, linewidths=0.5, zorder=4))
        self.sun_glow = axes.scatter([], [], s=420.0, color=theme.sun, alpha=0.18, linewidths=0.0, zorder=5)
        self.sun = axes.scatter([], [], s=90.0, color=theme.sun, linewidths=0.0, zorder=5)
        self.planet_dots = axes.scatter([], [], s=22.0, color=secondary, edgecolors=theme.surface, linewidths=1.0,
                                        zorder=6)  # fmt: skip
        self.earth_dot = axes.scatter([], [], s=48.0, color=theme.earth, edgecolors=theme.surface, linewidths=1.5,
                                      zorder=7)  # fmt: skip
        self.moon_dot = axes.scatter([], [], s=22.0, color=theme.ink, edgecolors=theme.surface, linewidths=1.0,
                                     zorder=7)  # fmt: skip
        self.labels = {
            name: axes.text(0.0, 0.0, name, color=secondary, fontsize=8.0, zorder=10, clip_on=True,
                            path_effects=halo(theme))
            for name in (*PLANETS, "Sun", "Moon", "Meteoroid")
        }
        self.labels["Earth"].set_color(theme.ink)
        self.labels["Meteoroid"].set_color(theme.ink)
        self.trail = axes.add_collection(LineCollection([], linewidths=1.5, capstyle="round", zorder=8))
        self.meteoroid_dot = axes.scatter([], [], s=36.0, color=theme.model, edgecolors=theme.surface, linewidths=1.5,
                                          zorder=9)  # fmt: skip
        self.luminous_glow = axes.plot([], [], color=theme.observed, linewidth=7.0, alpha=0.55,
                                       solid_capstyle="round", zorder=6)[0]  # fmt: skip
        self.luminous_core = axes.plot([], [], color=theme.ink, linewidth=1.5, solid_capstyle="round", zorder=7)[0]
        self.height_labels = [
            axes.text(0.0, 0.0, f"{height:.1f} km" if height < 50 else f"{height:.0f} km", color=secondary,
                      fontsize=8.0, zorder=10, ha=ha, va="bottom")  # fmt: skip
            for height, ha in zip(self.scene.luminous_heights_km, ("right", "left"))
        ]
        self.fragment_lines = axes.add_collection(
            LineCollection([], cmap=self.colormap, norm=self.norm, linewidths=0.6, alpha=0.5, zorder=6)
        )
        self.fragment_heads = axes.scatter([], [], s=18.0, c=[], cmap=self.colormap, norm=self.norm,
                                           edgecolors=theme.surface, linewidths=1.0, zorder=8)  # fmt: skip
        self.landed = axes.scatter([], [], s=9.0, c=[], cmap=self.colormap, norm=self.norm, linewidths=0.0, zorder=7)
        self.impacts = axes.scatter([], [], s=6.0, c=[], cmap=self.colormap, norm=self.norm, linewidths=0.0, zorder=7)
        self.recovered = axes.scatter([], [], s=34.0, marker="D", color=theme.observed, edgecolors=theme.surface,
                                      linewidths=1.0, zorder=9)  # fmt: skip

        self.scale_bar = axes.plot([], [], color=theme.ink, linewidth=1.5, solid_capstyle="butt", zorder=11)[0]
        self.scale_label = axes.text(-0.92, -0.9, "", color=secondary, fontsize=8.0, va="bottom", zorder=11)
        outline = halo(theme)
        self.title = figure.text(0.03, 0.965, self.scene.title, color=theme.ink,
                                 fontsize=11.0, fontweight="bold", va="top", path_effects=outline)  # fmt: skip
        self.caption = figure.text(0.03, 0.925, "", color=secondary, fontsize=8.0, va="top", path_effects=outline)
        self.clock = figure.text(0.97, 0.965, "", color=theme.ink, fontsize=9.0, ha="right", va="top",
                                 path_effects=outline)  # fmt: skip
        self.countdown = figure.text(0.97, 0.93, "", color=secondary, fontsize=8.5, ha="right", va="top",
                                     path_effects=outline)  # fmt: skip
        self.space_legend = figure.legend(
            handles=[
                Line2D([], [], color=theme.model, linewidth=1.5, marker="o", markersize=5.0,
                       markeredgecolor=theme.surface, label="Meteoroid (model orbit, two-body)"),  # fmt: skip
                Line2D([], [], linestyle="", marker="o", markersize=6.0, color=theme.earth,
                       markeredgecolor=theme.surface, label="Earth"),  # fmt: skip
            ],
            loc="lower right",
            fontsize=8.0,
        )
        self.ground_legend = figure.legend(
            handles=[
                Line2D([], [], color=theme.observed, linewidth=5.0, alpha=0.5, label="Luminous trajectory (observed)"),
                Line2D([], [], linestyle="", marker="o", markersize=4.0, color=BLUE_RAMP[3],
                       label="Model fragments (colour: mass)"),  # fmt: skip
                Line2D([], [], linestyle="", marker="D", markersize=5.5, color=theme.observed,
                       markeredgecolor=theme.surface, label="Recovered meteorites"),  # fmt: skip
            ],
            loc="upper right",
            fontsize=8.0,
            bbox_to_anchor=(1.0, 0.89),
        )
        self.colorbar_axes = figure.add_axes((0.66, 0.735, 0.3, 0.014), zorder=2)
        colorbar = figure.colorbar(self.impacts, cax=self.colorbar_axes, orientation="horizontal")
        colorbar.outline.set_visible(False)
        colorbar.ax.xaxis.set_major_formatter(mass_axis_formatter())
        colorbar.ax.tick_params(labelsize=7.0, length=2.0)

    # Frames --------------------------------------------------------------------

    def draw_frame(self, frame: int) -> list[Artist]:
        """Update every artist for one frame.

        Args:
            frame (int): Frame index.

        Returns:
            list[Artist]: The artists of the axes (for ``FuncAnimation``).
        """
        scene = self.scene
        camera = scene.cameras[frame]
        stage = scene.stages[frame]
        half_height = camera.half_height_km
        solar_alpha = 1.0 - log_ramp(half_height, 0.6 * AU_KM, 0.04 * AU_KM)
        lunar_alpha = log_ramp(half_height, 0.05 * AU_KM, 0.012 * AU_KM)
        ground_phase = stage in (Stage.FALL, Stage.FIELD)
        before_entry = not ground_phase or scene.fall_time_s[frame] < 0.0

        self._draw_solar_system(frame, camera, solar_alpha)
        self._draw_earth_and_moon(frame, camera, lunar_alpha)
        self._draw_meteoroid(frame, camera, visible=before_entry, label_alpha=1.0 - log_ramp(half_height, 2e4, 2e3))
        self._draw_fall(frame, camera, ground_phase)
        self._draw_chrome(frame, camera, ground_phase)
        return list(self.axes.get_children())

    def _xy(self, camera: Camera, points_km: np.ndarray) -> np.ndarray:
        return camera.project(points_km)[:, :2]

    def _place_label(self, name: str, camera: Camera, point_km: np.ndarray, alpha: float, radius: float = 0.0) -> None:
        """Label to the upper right of a point, or of a disc of the given radius in display units."""
        x, y = self._xy(camera, point_km)[0]
        label = self.labels[name]
        label.set_position((x + 0.7 * radius + 0.025, y + (-0.06 if name == "Sun" else 0.7 * radius + 0.02)))
        label.set_alpha(alpha)
        label.set_visible(alpha > 0.0 and abs(x) < 0.97 and abs(y) < 0.97)

    def _draw_solar_system(self, frame: int, camera: Camera, alpha: float) -> None:
        scene = self.scene
        angles = np.linspace(0.0, 2.0 * math.pi, 241)
        rings = [radius * AU_KM * np.column_stack([np.cos(angles), np.sin(angles), np.zeros_like(angles)])
                 for radius in MAIN_BELT_AU]  # fmt: skip
        ring = np.vstack([self._xy(camera, rings[1]), self._xy(camera, rings[0][::-1])])
        codes = np.full(len(ring), Path.LINETO)
        codes[[0, len(angles)]] = Path.MOVETO
        self.belt.set_path(Path(ring, codes))
        self.belt.set_alpha(alpha)
        for name, line in self.planet_orbits.items():
            line.set_data(*self._xy(camera, scene.planet_tracks[name]).T)
            line.set_alpha(0.7 * alpha)
        self.meteoroid_orbit.set_data(*self._xy(camera, scene.meteoroid_orbit).T)
        self.meteoroid_orbit.set_alpha(0.35 * alpha)
        sun = self._xy(camera, np.zeros(3))
        for artist in (self.sun, self.sun_glow):
            artist.set_offsets(sun)
            artist.set_alpha(alpha * (0.18 if artist is self.sun_glow else 1.0))
        self._place_label("Sun", camera, np.zeros(3), alpha)
        others = [name for name in PLANETS if name != "Earth"]
        self.planet_dots.set_offsets(np.vstack([self._xy(camera, scene.planets[name][frame]) for name in others]))
        self.planet_dots.set_alpha(alpha)
        for name in others:
            self._place_label(name, camera, scene.planets[name][frame], alpha)

    def _draw_earth_and_moon(self, frame: int, camera: Camera, lunar_alpha: float) -> None:
        scene = self.scene
        earth = scene.planets["Earth"][frame]
        disc_radius = scene.earth_radius_km / camera.half_height_km
        dot_alpha = 1.0 - float(np.clip((disc_radius - 0.006) / 0.01, 0.0, 1.0))
        self.earth_dot.set_offsets(self._xy(camera, earth))
        self.earth_dot.set_alpha(dot_alpha)
        self._place_label("Earth", camera, earth, 1.0 - log_ramp(disc_radius, 0.03, 0.06), disc_radius)
        # Once the sphere replaces the dot, the legend's dot no longer matches what is drawn.
        earth_entry = (self.space_legend.legend_handles[1], self.space_legend.texts[1])
        for artist in earth_entry:
            artist.set_alpha(dot_alpha)

        image = self._earth_image(frame, camera) if disc_radius > 0.004 else None
        self.earth_image.set_visible(image is not None)
        if image is not None:
            self.earth_image.set_data(image[0])
            self.earth_image.set_extent(image[1])
        graticule_alpha = 0.35 * float(np.clip((disc_radius - 0.01) / 0.05, 0.0, 1.0)) * (
            1.0 - log_ramp(camera.half_height_km, 3e3, 8e2)
        )
        self.graticule.set_segments(self._graticule_segments(frame, camera) if graticule_alpha > 0 else [])
        self.graticule.set_alpha(graticule_alpha)

        self.moon_orbit.set_data(*self._xy(camera, earth + scene.moon_orbit_geocentric).T)
        self.moon_orbit.set_alpha(0.6 * lunar_alpha)
        self.moon_dot.set_offsets(self._xy(camera, scene.moon[frame]))
        self.moon_dot.set_alpha(lunar_alpha)
        self._place_label("Moon", camera, scene.moon[frame], lunar_alpha)

    def _earth_image(self, frame: int, camera: Camera, pixels: int = 220) -> tuple[np.ndarray, tuple] | None:
        """Lambert-shaded sphere over the part of the view it covers, as RGBA and extent."""
        scene = self.scene
        centre = camera.project(scene.planets["Earth"][frame])[0]
        radius = scene.earth_radius_km / camera.half_height_km
        x0, x1 = max(-1.0, centre[0] - radius), min(1.0, centre[0] + radius)
        y0, y1 = max(-1.0, centre[1] - radius), min(1.0, centre[1] + radius)
        if x0 >= x1 or y0 >= y1:
            return None
        x, y = np.meshgrid(np.linspace(x0, x1, pixels), np.linspace(y0, y1, pixels))
        dx, dy = (x - centre[0]) / radius, (y - centre[1]) / radius
        rho = np.sqrt(dx * dx + dy * dy)
        normals = np.stack([dx, dy, np.sqrt(np.clip(1.0 - rho * rho, 0.0, 1.0))], axis=-1) @ camera.rotation
        to_sun = -scene.planets["Earth"][frame] / np.linalg.norm(scene.planets["Earth"][frame])
        sunlight = normals @ to_sun
        day = smootherstep((sunlight + 0.08) / 0.3) * (0.55 + 0.45 * np.clip(sunlight, 0.0, 1.0))
        rgb = self.night_colour + (self.day_colour - self.night_colour) * day[..., None]
        pixel = max((x1 - x0), (y1 - y0)) / pixels
        alpha = np.clip((1.0 - rho) * radius / pixel + 0.5, 0.0, 1.0)
        return np.dstack([rgb, alpha]), (x0, x1, y0, y1)

    def _graticule_segments(self, frame: int, camera: Camera) -> list[np.ndarray]:
        """Visible parts of the parallels and meridians."""
        scene = self.scene
        earth = camera.project(scene.planets["Earth"][frame])[0]
        segments = []
        for line in self._graticule_ecef:
            projected = camera.project(scene.earth_fixed(line, frame))
            segments += _visible_runs(projected[:, :2], projected[:, 2] > earth[2])
        return segments

    def _draw_meteoroid(self, frame: int, camera: Camera, visible: bool, label_alpha: float) -> None:
        scene = self.scene
        self.meteoroid_dot.set_visible(visible)
        self.trail.set_visible(visible)
        self.labels["Meteoroid"].set_visible(visible)
        if not visible:
            return
        first = max(0, frame - TRAIL_FRAMES)
        earth = scene.planets["Earth"]
        weight = scene.trail_weight[frame]
        trail = scene.meteoroid[first : frame + 1] - weight * (earth[first : frame + 1] - earth[frame])
        points = self._xy(camera, trail)
        segments = np.stack([points[:-1], points[1:]], axis=1)
        fade = np.linspace(0.0, 1.0, len(segments) + 1)[1:] ** 1.5
        colour = np.array(to_rgb(self.theme.model))
        self.trail.set_segments(segments)
        self.trail.set_colors(np.column_stack([np.tile(colour, (len(segments), 1)), fade]))
        self.meteoroid_dot.set_offsets(self._xy(camera, scene.meteoroid[frame]))
        self._place_label("Meteoroid", camera, scene.meteoroid[frame], label_alpha)

    def _draw_fall(self, frame: int, camera: Camera, ground_phase: bool) -> None:
        scene = self.scene
        stage, progress = scene.stages[frame], scene.progress[frame]
        grid_alpha = 0.6 * log_ramp(camera.half_height_km, 600.0, 120.0)
        self.ground_grid.set_segments(
            [self._xy(camera, scene.earth_fixed(line, frame)) for line in self._ground_grid_ecef] if grid_alpha else []
        )
        self.ground_grid.set_alpha(grid_alpha)

        for artist in (self.luminous_glow, self.luminous_core, *self.height_labels):
            artist.set_visible(ground_phase and scene.fall_time_s[frame] > 0.0)
        for artist in (self.fragment_lines, self.fragment_heads, self.landed, self.impacts, self.recovered):
            artist.set_visible(ground_phase)
        if not ground_phase:
            return
        fall_time = scene.fall_time_s[frame]
        start, end = scene.earth_fixed(scene.luminous_ecef_m, frame)
        shown = start + (end - start) * min(fall_time / scene.luminous_duration_s, 1.0)
        luminous = self._xy(camera, np.vstack([start, shown]))
        for line in (self.luminous_glow, self.luminous_core):
            line.set_data(*luminous.T)
        fade_out = 1.0 - float(smootherstep(progress)) if stage is Stage.FIELD else 1.0
        for label, point in zip(self.height_labels, self._xy(camera, np.vstack([start, end]))):
            label.set_position((point[0] + (-0.02 if label.get_ha() == "right" else 0.02), point[1]))
            label.set_alpha(fade_out)
        self.height_labels[1].set_visible(fall_time >= scene.luminous_duration_s)

        lines, line_mass, heads, head_mass, landed, landed_mass = [], [], [], [], [], []
        for path in scene.fragment_paths:
            if path.time_s[0] > fall_time:
                continue
            flown = path.time_s <= fall_time
            points = path.position_ecef_m[flown]
            if fall_time < path.time_s[-1]:
                head = np.array([np.interp(fall_time, path.time_s, path.position_ecef_m[:, i]) for i in range(3)])
                points = np.vstack([points, head])
                heads.append(head)
                head_mass.append(float(np.interp(fall_time, path.time_s, path.mass_kg)))
            elif path.outcome is Outcome.GROUND:
                landed.append(path.position_ecef_m[-1])
                landed_mass.append(path.mass_kg[-1])
            if len(points) > 1:
                lines.append(self._xy(camera, scene.earth_fixed(points, frame)))
                line_mass.append(path.mass_kg[0])
        self.fragment_lines.set_segments(lines)
        self.fragment_lines.set_array(np.asarray(line_mass))
        self.fragment_lines.set_alpha(0.5 * fade_out)
        self._set_points(self.fragment_heads, heads, head_mass, frame, camera, 1.0)
        self._set_points(self.landed, landed, landed_mass, frame, camera, fade_out)

        fade_in = float(smootherstep(progress)) if stage is Stage.FIELD else 0.0
        self._set_points(self.impacts, scene.impacts_ecef_m, scene.impact_masses_kg, frame, camera, 0.85 * fade_in)
        self.recovered.set_offsets(self._xy(camera, scene.earth_fixed(scene.recoveries_ecef_m, frame)))
        self.recovered.set_alpha(fade_in)

    def _set_points(self, artist, ecef_m, masses, frame: int, camera: Camera, alpha: float) -> None:
        ecef_m = np.asarray(ecef_m).reshape(-1, 3)
        artist.set_offsets(self._xy(camera, self.scene.earth_fixed(ecef_m, frame)) if len(ecef_m) else np.empty((0, 2)))
        artist.set_array(np.asarray(masses, dtype=float))
        artist.set_alpha(alpha)

    def _draw_chrome(self, frame: int, camera: Camera, ground_phase: bool) -> None:
        scene = self.scene
        stage = scene.stages[frame]
        captions = {
            Stage.HELIOCENTRIC: f"Ecliptic seen from the north. Planets: JPL {scene.ephemeris_name}; "
            "meteoroid: model orbit as a two-body ellipse.",
            Stage.ZOOM: "Zooming in on the Earth; the frame of reference moves from the Sun to the Earth.",
            Stage.GEOCENTRIC: "Geocentric view: the meteoroid approaches past the Moon's orbit.",
            Stage.DESCENT: f"Turning towards the fall site in {scene.site} (Earth drawn without coastlines).",
            Stage.FALL: "Side view: observed luminous trajectory and the fragments of one model run.",
            Stage.FIELD: f"Strewn field from above: {scene.n_runs} model runs and "
            f"{len(scene.recovery_masses_kg)} recovered meteorites.",
        }
        self.caption.set_text(captions[stage])
        if ground_phase and scene.fall_time_s[frame] >= 0.0:
            self.clock.set_text(f"{scene.epoch_utc:%Y-%m-%d %H:%M:%S} UTC")
            self.countdown.set_text(f"T + {scene.fall_time_s[frame]:,.1f} s")
        else:
            seconds_before = -scene.orbit_time_s[frame]
            moment = scene.epoch_utc - timedelta(seconds=float(seconds_before))
            self.clock.set_text(f"{moment:%Y-%m-%d}" if seconds_before >= 3 * DAY_S else f"{moment:%Y-%m-%d %H:%M} UTC")
            self.countdown.set_text(format_countdown(seconds_before))

        length, label = scale_bar(0.5 * camera.half_height_km)
        self.scale_bar.set_data([-0.92, -0.92 + length / camera.half_height_km], [-0.93, -0.93])
        self.scale_label.set_text(label + (" (horizontal)" if stage is Stage.FALL else ""))
        self.space_legend.set_visible(not ground_phase)
        self.ground_legend.set_visible(ground_phase)
        self.colorbar_axes.set_visible(ground_phase)


def _visible_runs(points: np.ndarray, visible: np.ndarray) -> list[np.ndarray]:
    """Split a polyline into its runs of visible points."""
    runs, start = [], None
    for index, is_visible in enumerate(np.append(visible, False)):
        if is_visible and start is None:
            start = index
        elif not is_visible and start is not None:
            if index - start > 1:
                runs.append(points[start:index])
            start = None
    return runs


def _graticule_ecef(radius_m: float) -> list[np.ndarray]:
    """Parallels every 30 deg (to +-60) and meridians every 30 deg on a sphere, ECEF [m]."""
    angles = np.radians(np.linspace(0.0, 360.0, 181))
    lines = []
    for latitude in np.radians(np.arange(-60.0, 61.0, 30.0)):
        lines.append(radius_m * np.column_stack([np.cos(latitude) * np.cos(angles), np.cos(latitude) * np.sin(angles),
                                                 np.full_like(angles, np.sin(latitude))]))  # fmt: skip
    latitudes = np.radians(np.linspace(-90.0, 90.0, 91))
    for longitude in np.radians(np.arange(0.0, 360.0, 30.0)):
        lines.append(radius_m * np.column_stack([np.cos(latitudes) * np.cos(longitude),
                                                 np.cos(latitudes) * np.sin(longitude), np.sin(latitudes)]))  # fmt: skip
    return lines


def _ground_grid_ecef(scene: ApproachScene) -> list[np.ndarray]:
    """Square grid in the ground plane of the track frame covering the trajectory and the field, ECEF [m]."""
    track = (np.vstack([scene.luminous_ecef_m, scene.impacts_ecef_m, scene.recoveries_ecef_m]) - scene.site_ecef_m)
    along_left = track @ scene.track_axes_ecef[:2].T / 1e3
    spacing = GROUND_GRID_SPACING_KM
    low = np.floor(along_left.min(axis=0) / spacing - 2.0) * spacing
    high = np.ceil(along_left.max(axis=0) / spacing + 2.0) * spacing
    along_axis, left_axis = scene.track_axes_ecef[0], scene.track_axes_ecef[1]
    lines = []
    for along in np.arange(low[0], high[0] + spacing / 2, spacing):
        ends = [along * along_axis + left * left_axis for left in (low[1], high[1])]
        lines.append(scene.site_ecef_m + 1e3 * np.array(ends))
    for left in np.arange(low[1], high[1] + spacing / 2, spacing):
        ends = [along * along_axis + left * left_axis for along in (low[0], high[0])]
        lines.append(scene.site_ecef_m + 1e3 * np.array(ends))
    return lines


def animate_approach(scene: ApproachScene, theme: Theme = DARK, size_in: float = 6.0) -> FuncAnimation:
    """Animation of the approach and fall described by ``scene``.

    Args:
        scene (ApproachScene): Scene from :func:`build_approach_scene`.
        theme (Theme): Colours.
        size_in (float): Width and height of the figure [in].

    Returns:
        FuncAnimation: The animation (save it with a ``PillowWriter`` for a GIF).
    """
    return ApproachAnimator(scene, theme, size_in).animation()

