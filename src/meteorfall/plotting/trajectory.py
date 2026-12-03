"""Atmospheric-flight figure: the fragment tree of one simulated fall.

A :class:`~meteorfall.simulation.FragmentRecord` keeps only the start and
end state of each fragment, so :func:`reintegrate_fragments` integrates
every record again from its start state to its recorded end time with the
same equations of motion. The breakup event is switched off (the child
strengths are not stored); stopping at the recorded end time reproduces the
breakup instead. The paths are for drawing, not for analysis.
"""

from collections.abc import Sequence
from dataclasses import dataclass

from matplotlib.collections import LineCollection
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, NullLocator, ScalarFormatter
import numpy as np
from scipy.integrate import solve_ivp

from ..cases import FallObservation
from ..dynamics import FragmentDynamics
from ..geodesy import ecef_to_lla_array
from ..simulation import FallResult, Outcome
from ..strewn_field import TrackFrame
from .style import (
    LIGHT,
    Theme,
    add_header,
    header_height_ratios,
    mass_axis_formatter,
    mass_norm,
    new_figure,
    reference_line_style,
    theme_context,
)

UNBREAKABLE_STRENGTH_PA = 1e15
"""Strength used when re-integrating: the breakup event never fires."""

MIN_COLOUR_MASS_KG = 1e-3
"""Lightest mass of the colour scale; lighter fragments take its colour."""

TIME_TICKS_S = (0, 2, 4, 6, 8, 10, 30, 100, 300, 1000)


@dataclass(frozen=True)
class FragmentPath:
    """Sampled flight of one fragment.

    Attributes:
        fragment_id (str): Lineage id of the fragment.
        time_s (np.ndarray): Times since the first trajectory point [s], shape (n,).
        position_ecef_m (np.ndarray): ECEF positions [m], shape (n, 3).
        mass_kg (np.ndarray): Mass [kg], shape (n,).
        outcome (Outcome): How the flight of the fragment ended.
    """

    fragment_id: str
    time_s: np.ndarray
    position_ecef_m: np.ndarray
    mass_kg: np.ndarray
    outcome: Outcome


def reintegrate_fragments(
    result: FallResult, dynamics: FragmentDynamics, samples_per_fragment: int = 60
) -> list[FragmentPath]:
    """Sampled paths of all fragments of a simulated fall.

    Args:
        result (FallResult): Simulated fall.
        dynamics (FragmentDynamics): The equations of motion used for the fall.
        samples_per_fragment (int): Samples per fragment uniform in time, added
            to the solver steps.

    Returns:
        list[FragmentPath]: One path per record, in record order; each ends
        exactly at the recorded end state.
    """
    settings = dynamics.settings
    paths = []
    for record in result.records:
        times = np.array([record.start_time_s, record.end_time_s])
        states = np.stack([record.start_state, record.end_state], axis=1)
        if record.end_time_s > record.start_time_s:
            fragment_dynamics = dynamics.with_drag_factor(record.drag_factor)
            solution = solve_ivp(
                fragment_dynamics.rhs,
                (record.start_time_s, record.end_time_s),
                record.start_state,
                method="RK45",
                rtol=settings.relative_tolerance,
                atol=settings.absolute_tolerance,
                events=fragment_dynamics.events(UNBREAKABLE_STRENGTH_PA),
                dense_output=True,
            )
            # Solver steps resolve the fast deceleration; the uniform samples the slow dark flight.
            times = np.union1d(solution.t, np.linspace(record.start_time_s, solution.t[-1], samples_per_fragment))
            states = solution.sol(times)
            times[-1], states[:, -1] = record.end_time_s, record.end_state
        paths.append(FragmentPath(record.fragment_id, times, states[:3].T, states[6], record.outcome))
    return paths


def plot_atmospheric_trajectory(
    paths: Sequence[FragmentPath],
    observation: FallObservation,
    frame: TrackFrame,
    observation_label: str = "Observed luminous trajectory",
    theme: Theme = LIGHT,
    note: str = "",
) -> Figure:
    """Height against along-track distance and against time for a fragment tree.

    Args:
        paths (Sequence[FragmentPath]): Fragment paths of one fall.
        observation (FallObservation): Observed trajectory, drawn for reference.
        frame (TrackFrame): Ground frame for the along-track distance.
        observation_label (str): Legend label of the observed trajectory.
        theme (Theme): Colours.
        note (str): Which run and configuration this is; replaces the line on re-integration.

    Returns:
        Figure: The figure.
    """
    tracks = [_track_coordinates(path, frame) for path in paths]
    norm = mass_norm(np.array([path.mass_kg[0] for path in paths if path.mass_kg[0] >= MIN_COLOUR_MASS_KG]))
    colormap = theme.mass_colormap()
    breakups = [(path, track) for path, track in zip(paths, tracks) if path.outcome is Outcome.BREAKUP]
    n_ground = sum(path.outcome is Outcome.GROUND for path in paths)

    width, height = 7.5, 7.2
    with theme_context(theme):
        figure = new_figure(width, height)
        grid = figure.add_gridspec(
            3, 2, height_ratios=header_height_ratios(height, 0.55, [1.0, 1.0]), width_ratios=[1.0, 0.025]
        )
        add_header(
            figure,
            grid[0, :],
            "Atmospheric flight of one simulated fall",
            f"{len(paths)} fragments, {len(breakups)} breakups, {n_ground} fragments reach the ground. "
            "Line colour: fragment mass; dots: breakups.\n"
            + (note or "Paths re-integrated from the fragment records for drawing."),
            theme,
        )
        along_axes = figure.add_subplot(grid[1, 0])
        time_axes = figure.add_subplot(grid[2, 0], sharey=along_axes)
        colorbar_axes = figure.add_subplot(grid[1:, 1])

        start_along, _ = frame.to_track(np.array([observation.start_lat_deg]), np.array([observation.start_lon_deg]))
        along_axes.plot(
            [start_along[0], 0.0], [observation.start_height_m / 1e3, observation.end_height_m / 1e3],
            zorder=2, **reference_line_style(theme),
        )  # fmt: skip
        for axes, horizontal in ((along_axes, 0), (time_axes, 1)):
            segments, masses = [], []
            for path, track in zip(paths, tracks):
                xy = np.column_stack([track[horizontal], track[2]])
                segments.extend(np.stack([xy[:-1], xy[1:]], axis=1))
                masses.extend(path.mass_kg[:-1])
            order = np.argsort(masses)
            lines = LineCollection(
                np.asarray(segments)[order], array=np.asarray(masses)[order], cmap=colormap, norm=norm,
                linewidths=1.0, capstyle="round", zorder=3,
            )  # fmt: skip
            axes.add_collection(lines)
            if breakups:
                axes.scatter(
                    [track[horizontal][-1] for _, track in breakups], [track[2][-1] for _, track in breakups],
                    s=12.0, color=theme.ink, edgecolors=theme.surface, linewidths=0.6, zorder=4,
                )  # fmt: skip
            axes.autoscale_view()
            axes.set_ylabel("Height [km]")
        along_axes.set_ylim(bottom=0.0)

        along_axes.set_xlabel("Along track [km], direction of flight \N{RIGHTWARDS ARROW}")
        along_axes.set_title("Height against distance along the track")
        along_axes.legend(
            handles=[
                Line2D([], [], label=observation_label, **reference_line_style(theme)),
                Line2D([], [], color=theme.model, linewidth=1.0, label="Model fragments"),
                Line2D([], [], linestyle="", marker="o", markersize=4.0, color=theme.ink,
                       markeredgecolor=theme.surface, label="Breakup"),  # fmt: skip
            ],
            loc="upper right",
        )
        time_axes.set_xscale("symlog", linthresh=10.0, linscale=1.5)
        time_axes.set_xlim(left=0.0)
        time_axes.xaxis.set_major_locator(FixedLocator(TIME_TICKS_S))
        time_axes.xaxis.set_minor_locator(NullLocator())
        time_axes.xaxis.set_major_formatter(ScalarFormatter())
        time_axes.set_xlabel("Time after the first observed point [s] (linear to 10 s, logarithmic after)")
        time_axes.set_title("Height against time")

        colorbar = figure.colorbar(lines, cax=colorbar_axes)
        colorbar.set_label("Fragment mass")
        colorbar.ax.yaxis.set_major_formatter(mass_axis_formatter())
        colorbar.outline.set_visible(False)
    return figure


def _track_coordinates(path: FragmentPath, frame: TrackFrame) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Along-track distance [km], time [s] and height [km] of a path."""
    lla = ecef_to_lla_array(path.position_ecef_m)
    along, _ = frame.to_track(lla[:, 0], lla[:, 1])
    return along, path.time_s, lla[:, 2] / 1e3
