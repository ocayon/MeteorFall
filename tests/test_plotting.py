"""Smoke tests of the figures and the animation on tiny synthetic inputs (Agg backend)."""

from dataclasses import replace
from datetime import date, datetime
import io
import math

import matplotlib

matplotlib.use("Agg")

from matplotlib import animation  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

import meteorfall as mf  # noqa: E402
from meteorfall.constants import AU_KM  # noqa: E402
from meteorfall.geodesy import lla_to_ecef  # noqa: E402
from meteorfall.plotting import (  # noqa: E402
    ApproachAnimator,
    FragmentPath,
    OrbitSolution,
    Stage,
    Storyboard,
    animate_approach,
    build_approach_scene,
    plot_atmospheric_trajectory,
    plot_heliocentric_orbit,
    plot_orbit_samples,
    plot_source_region,
    plot_strewn_field,
    reintegrate_fragments,
)
from meteorfall.plotting.approach import format_countdown, scale_bar  # noqa: E402
from meteorfall.plotting.style import format_mass  # noqa: E402

BROWN_LIKE = mf.KeplerianElements(
    2.73 * AU_KM, 0.661, math.radians(0.604), math.radians(296.421), math.radians(211.65), math.radians(328.4)
)
TINY_STORYBOARD = Storyboard(
    heliocentric_frames=2, zoom_frames=2, geocentric_frames=2, descent_frames=2, fall_frames=3, field_frames=2,
    hold_frames=1,
)  # fmt: skip


def render(figure: Figure) -> None:
    figure.savefig(io.BytesIO(), format="png", dpi=40)


def ground_record(observation: mf.FallObservation, fragment_id: str, along_deg: float, mass_kg: float):
    """A fragment that falls from the end of the luminous trajectory to the ground."""
    start = np.concatenate([observation.end_ecef, [0.0, 0.0, -100.0], [mass_kg]])
    lat, lon = observation.end_lat_deg + along_deg, observation.end_lon_deg - along_deg
    end = np.concatenate([lla_to_ecef(lat, lon, observation.ground_height_m), [0.0, 0.0, -30.0], [mass_kg]])
    return mf.FragmentRecord(fragment_id, 3.0, start, 200.0, end, mf.Outcome.GROUND, 10)


@pytest.fixture(scope="module")
def synthetic_results(observation) -> list[mf.FallResult]:
    start = observation.initial_state(10.0)
    breakup_end = np.concatenate([observation.end_ecef, start[3:6] * 0.5, [9.0]])
    parent = mf.FragmentRecord("1", 0.0, start, 3.0, breakup_end, mf.Outcome.BREAKUP, 10)
    children = [ground_record(observation, f"1.{k}", 0.002 * k, 0.5 / k) for k in (1, 2, 3)]
    return [mf.FallResult(records=[parent, *children]), mf.FallResult(records=children[:2])]


@pytest.fixture(scope="module")
def synthetic_recoveries(observation) -> list[mf.RecoveredMeteorite]:
    return [
        mf.RecoveredMeteorite(date(2018, 1, 18), observation.end_lat_deg + 0.001 * k, observation.end_lon_deg, mass)
        for k, mass in enumerate((0.0008, 0.012, 0.1))
    ]


def synthetic_paths(results: list[mf.FallResult]) -> list[FragmentPath]:
    paths = []
    for record in results[0].records:
        fraction = np.linspace(0.0, 1.0, 5)[:, None]
        positions = record.start_state[:3] + fraction * (record.end_state[:3] - record.start_state[:3])
        times = record.start_time_s + fraction[:, 0] * (record.end_time_s - record.start_time_s)
        masses = np.linspace(record.start_state[6], record.end_state[6], 5)
        paths.append(FragmentPath(record.fragment_id, times, positions, masses, record.outcome))
    return paths


class CircularEphemeris:
    """Planets on circular, coplanar orbits and a circular lunar orbit: a stand-in for the JPL kernel."""

    RADII_AU = {"Mercury": 0.387, "Venus": 0.723, "Earth": 1.0, "Mars": 1.524, "Jupiter": 5.203}
    MOON_RADIUS_KM = 384_400.0
    MOON_PERIOD_DAYS = 27.32
    REFERENCE = datetime(2018, 1, 1)

    def _days(self, epochs) -> np.ndarray:
        return np.array([(epoch - self.REFERENCE).total_seconds() / 86400.0 for epoch in epochs])

    @staticmethod
    def _circle(radius: float, angle: np.ndarray) -> np.ndarray:
        return np.column_stack([radius * np.cos(angle), radius * np.sin(angle), np.zeros_like(angle)])

    def _planet(self, body: str, days: np.ndarray) -> np.ndarray:
        radius = self.RADII_AU[body]
        return self._circle(radius * AU_KM, 2.0 * math.pi * days / (365.25 * radius**1.5))

    def geocentric_ecliptic(self, body, epochs):
        assert body == "Moon"
        return self._circle(self.MOON_RADIUS_KM, 2.0 * math.pi * self._days(epochs) / self.MOON_PERIOD_DAYS)

    def heliocentric_ecliptic(self, body, epochs):
        days = self._days(epochs)
        if body == "Moon":
            return self._planet("Earth", days) + self.geocentric_ecliptic("Moon", epochs)
        return self._planet(body, days)

    def orbit_track(self, body, epoch_utc, n_samples=361):
        return self._circle(self.RADII_AU[body] * AU_KM, np.linspace(0.0, 2.0 * math.pi, n_samples))


@pytest.fixture(scope="module")
def tiny_scene(observation, synthetic_results, synthetic_recoveries):
    points = np.concatenate([result.impact_points for result in synthetic_results])
    masses = np.concatenate([result.impact_masses for result in synthetic_results])
    return build_approach_scene(
        observation, BROWN_LIKE, CircularEphemeris(), synthetic_paths(synthetic_results), points, masses,
        len(synthetic_results), synthetic_recoveries, TINY_STORYBOARD, "circular orbits", site="Michigan",
    )  # fmt: skip


def test_strewn_field_figure(observation, synthetic_results, synthetic_recoveries):
    frame = mf.TrackFrame.from_observation(observation)
    figure = plot_strewn_field(synthetic_results, synthetic_recoveries, observation, frame, 1e-3, "Recovered")
    assert len(figure.axes) == 4  # header, map, mass panel, colour bar
    render(figure)


def test_reintegrated_path_ends_at_the_record(observation, properties, atmosphere):
    """An unbroken body re-integrated from its record ends exactly at the recorded end state."""
    unbreakable = replace(properties, mass_kg=5.0, strength_pa=1e15)
    calm = mf.WindProfile.calm()
    result = mf.simulate_fall(observation, unbreakable, atmosphere, calm, mf.NumpyRandomSource(0))
    dynamics = mf.FragmentDynamics(unbreakable, atmosphere, calm, observation.ground_height_m)
    (path,) = reintegrate_fragments(result, dynamics, samples_per_fragment=20)
    record = result.records[0]
    assert np.all(np.diff(path.time_s) > 0)
    np.testing.assert_allclose(path.position_ecef_m[0], record.start_state[:3])
    np.testing.assert_allclose(path.position_ecef_m[-1], record.end_state[:3])
    assert path.time_s[-1] == record.end_time_s
    assert np.all(np.diff(path.mass_kg) <= 0)


def test_atmospheric_trajectory_figure(observation, synthetic_results):
    frame = mf.TrackFrame.from_observation(observation)
    render(plot_atmospheric_trajectory(synthetic_paths(synthetic_results), observation, frame))


def test_heliocentric_orbit_figure(observation):
    ephemeris = CircularEphemeris()
    tracks = {name: ephemeris.orbit_track(name, observation.epoch_utc) for name in ephemeris.RADII_AU}
    positions = {name: track[0] for name, track in tracks.items()}
    orbits = [OrbitSolution("Model", BROWN_LIKE), OrbitSolution("Reference", replace(BROWN_LIKE, eccentricity=0.65))]
    render(plot_heliocentric_orbit(orbits, tracks, positions, observation.epoch_utc))
    with pytest.raises(ValueError):
        plot_heliocentric_orbit(orbits * 2, tracks, positions, observation.epoch_utc)


def test_source_region_figure():
    render(plot_source_region([OrbitSolution("Model", BROWN_LIKE), OrbitSolution("Reference", BROWN_LIKE, 0.05)]))


def test_scene_meets_the_luminous_trajectory(tiny_scene):
    """The translated two-body path reaches the first observed point at the epoch."""
    entry_frames = [k for k, t in enumerate(tiny_scene.fall_time_s) if tiny_scene.stages[k] is Stage.FALL and t >= 0]
    k = entry_frames[0]
    start = tiny_scene.earth_fixed(tiny_scene.luminous_ecef_m[0], k)[0]
    assert np.linalg.norm(tiny_scene.meteoroid[k] - start) < 1.0  # [km]
    assert tiny_scene.n_frames == TINY_STORYBOARD.n_frames
    assert np.all(np.diff(tiny_scene.orbit_time_s) >= 0)


def test_descent_caption_names_the_site(tiny_scene):
    """The descent caption gives the site's name, not its ECEF position."""
    assert tiny_scene.site == "Michigan"
    animator = ApproachAnimator(tiny_scene, size_in=2.0)
    animator.draw_frame(tiny_scene.stages.index(Stage.DESCENT))
    assert "fall site in Michigan (" in animator.caption.get_text()


def test_every_animation_frame_draws(tiny_scene):
    animator = ApproachAnimator(tiny_scene, size_in=2.0)
    for frame in range(tiny_scene.n_frames):
        animator.draw_frame(frame)
        render(animator.figure)


def test_animation_saves_a_gif(tiny_scene, tmp_path):
    path = tmp_path / "approach.gif"
    animate_approach(tiny_scene, size_in=1.5).save(path, writer=animation.PillowWriter(fps=5), dpi=40)
    assert path.stat().st_size > 0


def test_labels():
    assert [format_mass(m) for m in (150.0, 0.1026, 8e-6)] == ["150 kg", "103 g", "8 mg"]
    assert scale_bar(1.3 * AU_KM) == (AU_KM, "1 AU")
    assert scale_bar(7300.0) == (5000.0, "5,000 km")
    assert scale_bar(0.3)[1] == "200 m"
    assert format_countdown(700 * 86400.0) == "T \N{MINUS SIGN} 700 days"
    assert format_countdown(1.25) == "T \N{MINUS SIGN} 1.2 s"


def synthetic_clones(n=300):
    rng = np.random.default_rng(1)
    a = 2.73 + 0.05 * rng.standard_normal(n)
    return mf.OrbitSamples(
        a_au=a,
        eccentricity=0.661 + 0.12 * (a - 2.73),
        inclination_deg=0.6 + 0.1 * rng.standard_normal(n),
        raan_deg=np.full(n, 296.4),
        argp_deg=np.full(n, 211.7),
        offsets=np.zeros((n, 3)),
    )


def test_source_region_figure_with_clones():
    render(plot_source_region([OrbitSolution("Model", BROWN_LIKE)], samples=synthetic_clones()))


def test_orbit_samples_figure():
    render(plot_orbit_samples(synthetic_clones(), [OrbitSolution("Model", BROWN_LIKE), OrbitSolution("Reference", BROWN_LIKE, 0.05)]))
