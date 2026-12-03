"""Strewn-field figure: model ground fragments against the recovered meteorites.

Both are drawn in the track frame of :class:`~meteorfall.strewn_field.TrackFrame`
(along-track positive in the direction of flight, cross-track positive to
the left), with the ground projection of the luminous trajectory. A second
panel shows mass against along-track position, the main signature of a
mass-sorted strewn field.
"""

from collections.abc import Sequence
from typing import TYPE_CHECKING

from matplotlib.axes import Axes
from matplotlib.colors import LightSource
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
import numpy as np

from ..cases import FallObservation, RecoveredMeteorite
from ..simulation import FallResult
from ..strewn_field import TrackFrame
if TYPE_CHECKING:
    from ..terrain import TerrainGrid
from .style import (
    LIGHT,
    Theme,
    add_header,
    format_mass,
    header_height_ratios,
    mass_axis_formatter,
    mass_norm,
    new_figure,
    theme_context,
)

RECOVERY_SIZE_KEYS_KG = (1e-3, 1e-2, 1e-1)
"""Masses shown in the size key of the recovered meteorites."""

FIGURE_WIDTH_IN = 7.5
MAP_AXES_WIDTH_IN = FIGURE_WIDTH_IN - 1.6  # figure width minus the y labels and the colour bar


def recovery_marker_size(mass_kg: np.ndarray) -> np.ndarray:
    """Marker area [pt^2] growing with log mass, from 10 mg (small) to 1 kg (large)."""
    decades = np.clip(np.log10(np.asarray(mass_kg) / 1e-5), 0.0, 5.0)
    return 14.0 + 22.0 * decades


def plot_strewn_field(
    results: Sequence[FallResult],
    recoveries: Sequence[RecoveredMeteorite],
    observation: FallObservation,
    frame: TrackFrame,
    model_min_mass_kg: float | None = None,
    recoveries_label: str = "Recovered meteorites",
    theme: Theme = LIGHT,
    note: str = "",
    terrain: "TerrainGrid | None" = None,
) -> Figure:
    """Map of the ground fragments of a Monte Carlo set and mass against along-track position.

    Args:
        results (Sequence[FallResult]): Simulated falls; their ground fragments are pooled.
        recoveries (Sequence[RecoveredMeteorite]): Recovered meteorites.
        observation (FallObservation): Observed trajectory, for its ground projection.
        frame (TrackFrame): Ground frame of the plot.
        model_min_mass_kg (float | None): Mass below which the model drops
            fragments; drawn as a reference line in the mass panel.
        recoveries_label (str): Legend label of the recoveries, e.g. with their source.
        theme (Theme): Colours.
        note (str): Model configuration, shown after the number of runs.
        terrain (TerrainGrid | None): Ground heights; drawn under the map as
            shaded relief with contours above sea level.

    Returns:
        Figure: The figure.
    """
    impact_points = [result.impact_points for result in results]
    points = np.concatenate(impact_points) if impact_points else np.empty((0, 2))
    model_mass = np.concatenate([result.impact_masses for result in results]) if results else np.empty(0)
    model_along, model_cross = frame.to_track(points[:, 0], points[:, 1])
    recovered_mass = np.array([meteorite.mass_kg for meteorite in recoveries])
    recovered_along, recovered_cross = frame.to_track(
        np.array([meteorite.lat_deg for meteorite in recoveries]), np.array([meteorite.lon_deg for meteorite in recoveries])
    )

    along_all = np.concatenate([model_along, recovered_along, [0.0]])
    cross_all = np.concatenate([model_cross, recovered_cross, [0.0]])
    along_pad = max(0.05 * np.ptp(along_all), 0.5)
    along_limits = (along_all.min() - along_pad, along_all.max() + along_pad)
    cross_span = max(1.25 * np.ptp(cross_all), 2.0)
    map_height = float(np.clip(1.08 * MAP_AXES_WIDTH_IN * cross_span / np.ptp(along_limits), 1.4, 3.6))
    mass_height, header_height = 2.6, 0.6
    height = header_height + map_height + mass_height + 0.95

    with theme_context(theme):
        figure = new_figure(FIGURE_WIDTH_IN, height)
        grid = figure.add_gridspec(
            3,
            2,
            height_ratios=header_height_ratios(height, header_height, [map_height + 0.45, mass_height + 0.5]),
            width_ratios=[1.0, 0.025],
        )
        add_header(
            figure,
            grid[0, :],
            "Strewn field: model fragments and recovered meteorites",
            f"{len(results)} model runs{f' ({note})' if note else ''}, {len(model_mass)} ground fragments; "
            f"{len(recoveries)} recovered meteorites.\n"
            "Track frame: origin below the end of the luminous trajectory, x along the flight azimuth "
            f"{frame.azimuth_deg:.0f}\N{DEGREE SIGN}.",
            theme,
        )
        mass_axes = figure.add_subplot(grid[2, 0])
        map_axes = figure.add_subplot(grid[1, 0], sharex=mass_axes)
        colorbar_axes = figure.add_subplot(grid[1, 1])

        model_points = _draw_map(
            map_axes, model_along, model_cross, model_mass, recovered_along, recovered_cross, recovered_mass,
            observation, frame, along_limits, recoveries_label, theme,
        )  # fmt: skip
        if terrain is not None:
            cross_middle = 0.5 * (cross_all.min() + cross_all.max())
            _draw_terrain(map_axes, terrain, frame, along_limits, (cross_middle - cross_span, cross_middle + cross_span), theme)
        colorbar = figure.colorbar(model_points, cax=colorbar_axes)
        colorbar.set_label("Model fragment mass")
        colorbar.ax.yaxis.set_major_formatter(mass_axis_formatter())
        colorbar.outline.set_visible(False)

        mass_axes.scatter(model_along, model_mass, s=6.0, color=theme.model, alpha=0.45, linewidths=0.0,
                          label=f"Model fragments ({len(results)} runs)", zorder=3)  # fmt: skip
        mass_axes.scatter(recovered_along, recovered_mass, s=36.0, marker="D", color=theme.observed,
                          edgecolors=theme.surface, linewidths=1.0, label=recoveries_label, zorder=4)  # fmt: skip
        if model_min_mass_kg is not None:
            mass_axes.axhline(model_min_mass_kg, color=theme.ink_secondary, linewidth=0.75, zorder=2)
            mass_axes.annotate(
                f"model drops fragments below {format_mass(model_min_mass_kg)}",
                xy=(along_limits[0], model_min_mass_kg), xytext=(4.0, -3.0), textcoords="offset points",
                ha="left", va="top", color=theme.ink_secondary, fontsize=8.0,
            )  # fmt: skip
        mass_axes.set_yscale("log")
        mass_axes.yaxis.set_major_formatter(mass_axis_formatter())
        mass_axes.set_xlim(*along_limits)
        mass_axes.set_xlabel("Along track [km], direction of flight \N{RIGHTWARDS ARROW}")
        mass_axes.set_ylabel("Mass")
        mass_axes.set_title("Mass sorting along the track")
        mass_axes.legend(loc="upper left")
    return figure


def _contour_step(span_m: float) -> float:
    """Contour interval giving at most about 8 lines over ``span_m``."""
    for step in (2.0, 5.0, 10.0, 20.0, 25.0, 50.0, 100.0, 200.0, 250.0, 500.0):
        if span_m / step <= 8:
            return step
    return 1000.0


def _draw_terrain(
    axes: Axes,
    terrain: "TerrainGrid",
    frame: TrackFrame,
    along_limits: tuple[float, float],
    cross_limits: tuple[float, float],
    theme: Theme,
) -> None:
    """Shaded relief and height contours (above sea level) under the map, resampled on the track frame."""
    along = np.linspace(*along_limits, 400)
    cross = np.linspace(*cross_limits, max(60, int(400 * np.ptp(cross_limits) / np.ptp(along_limits))))
    along_grid, cross_grid = np.meshgrid(along, cross)
    lat, lon = frame.to_lat_lon(along_grid, cross_grid)
    above_sea = terrain.heights_at(lat, lon) - terrain.geoid_height_m
    shade = LightSource(azdeg=315.0, altdeg=40.0).hillshade(
        above_sea, vert_exag=3.0, dx=1000.0 * (along[1] - along[0]), dy=1000.0 * (cross[1] - cross[0])
    )
    autoscale = axes.get_autoscale_on()
    axes.autoscale(False)
    axes.imshow(shade, extent=(*along_limits, *cross_limits), origin="lower", cmap="Greys_r", vmin=-0.9, vmax=1.2,
                alpha=0.45, aspect="auto", interpolation="bilinear", zorder=0, rasterized=True)  # fmt: skip
    step = _contour_step(float(np.ptp(above_sea)))
    levels = np.arange(np.ceil(above_sea.min() / step) * step, above_sea.max(), step)
    if levels.size:
        contours = axes.contour(along_grid, cross_grid, above_sea, levels=levels, colors=theme.ink_secondary,
                                linewidths=0.35, alpha=0.45, zorder=1)  # fmt: skip
        axes.clabel(contours, levels=levels[::2], fontsize=6.0, fmt="%.0f m", inline=True, inline_spacing=2)
    axes.autoscale(autoscale)
    axes.set_title(f"Ground map (terrain: contours every {step:.0f} m above sea level)")


def _draw_map(
    axes: Axes,
    model_along: np.ndarray,
    model_cross: np.ndarray,
    model_mass: np.ndarray,
    recovered_along: np.ndarray,
    recovered_cross: np.ndarray,
    recovered_mass: np.ndarray,
    observation: FallObservation,
    frame: TrackFrame,
    along_limits: tuple[float, float],
    recoveries_label: str,
    theme: Theme,
):
    """Ground map panel; returns the model scatter for the colour bar."""
    track_along, track_cross = frame.to_track(
        np.array([observation.start_lat_deg, observation.end_lat_deg]),
        np.array([observation.start_lon_deg, observation.end_lon_deg]),
    )
    axes.plot(track_along, track_cross, color=theme.ink, linewidth=1.5, zorder=2)
    axes.annotate(
        "",
        xy=(track_along[1], track_cross[1]),
        xytext=(track_along[1] - 0.04 * np.ptp(along_limits), track_cross[1]),
        arrowprops={"arrowstyle": "-|>", "color": theme.ink, "linewidth": 1.5, "shrinkA": 0, "shrinkB": 0},
        zorder=2,
    )
    axes.annotate(
        f"Luminous trajectory, ground projection (ends at {observation.end_height_m / 1e3:.1f} km)",
        xy=(along_limits[0], 0.0), xytext=(4.0, 4.0), textcoords="offset points",
        color=theme.ink, fontsize=8.0, va="bottom",
    )  # fmt: skip
    order = np.argsort(model_mass)  # heavy fragments on top
    model_points = axes.scatter(
        model_along[order], model_cross[order], c=model_mass[order], cmap=theme.mass_colormap(),
        norm=mass_norm(model_mass if len(model_mass) else recovered_mass), s=7.0, linewidths=0.0, alpha=0.85, zorder=3,
    )  # fmt: skip
    axes.scatter(
        recovered_along, recovered_cross, s=recovery_marker_size(recovered_mass), marker="D",
        color=theme.observed, edgecolors=theme.surface, linewidths=1.0, zorder=4,
    )  # fmt: skip
    axes.set_aspect("equal", adjustable="datalim")
    axes.set_ylabel("Cross track [km], left +")
    axes.tick_params(labelbottom=False)
    axes.set_title("Ground map")
    size_key = [
        Line2D([], [], linestyle="", marker="D", markersize=np.sqrt(recovery_marker_size(mass)), color=theme.observed,
               markeredgecolor=theme.surface, label=format_mass(mass))  # fmt: skip
        for mass in RECOVERY_SIZE_KEYS_KG
    ]
    legend = axes.legend(handles=size_key, title=recoveries_label, loc="lower right", ncols=3, alignment="left",
                         handletextpad=0.2, columnspacing=1.0)  # fmt: skip
    legend.get_title().set_color(theme.ink_secondary)
    legend.get_title().set_fontsize(8.0)
    return model_points
