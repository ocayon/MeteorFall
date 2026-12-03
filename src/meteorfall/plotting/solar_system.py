"""Heliocentric orbit figure: the meteoroid orbit among the inner planets and Jupiter.

A top-down view of the J2000 ecliptic and a side view (height above the
ecliptic against x) that shows the inclination. The meteoroid orbits are
drawn as fixed Keplerian ellipses from their elements (two-body, for
display); the planet orbits are sampled from the JPL ephemeris.
"""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from datetime import datetime
import math

from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.patches import PathPatch
from matplotlib.path import Path
import numpy as np

from ..constants import AU_KM
from ..kepler import KeplerianElements, positions_at_true_anomalies
from .style import (
    LIGHT,
    Theme,
    add_header,
    halo,
    header_height_ratios,
    new_figure,
    reference_line_style,
    theme_context,
)

MAIN_BELT_AU = (2.1, 3.3)
"""Inner and outer edge of the main asteroid belt [AU]."""


@dataclass(frozen=True)
class OrbitSolution:
    """An orbit to draw, with its label and optional one-sigma uncertainties.

    Attributes:
        label (str): Legend label.
        elements (KeplerianElements): Heliocentric ecliptic J2000 elements.
        sigma_a_au (float): Uncertainty of the semi-major axis [AU].
        sigma_e (float): Uncertainty of the eccentricity.
        sigma_i_deg (float): Uncertainty of the inclination [deg].
    """

    label: str
    elements: KeplerianElements
    sigma_a_au: float = 0.0
    sigma_e: float = 0.0
    sigma_i_deg: float = 0.0

    @property
    def a_au(self) -> float:
        """Semi-major axis [AU]."""
        return self.elements.semi_major_axis_km / AU_KM

    @property
    def perihelion_au(self) -> float:
        """Perihelion distance q [AU]."""
        return self.a_au * (1.0 - self.elements.eccentricity)

    @property
    def aphelion_au(self) -> float:
        """Aphelion distance Q [AU]."""
        return self.a_au * (1.0 + self.elements.eccentricity)

    @property
    def inclination_deg(self) -> float:
        """Inclination [deg]."""
        return math.degrees(self.elements.inclination_rad)


def orbit_line_styles(theme: Theme, n_orbits: int) -> list[dict]:
    """Line styles of up to two orbits: the model as a solid line, the reference as a band under it."""
    if n_orbits > 2:
        raise ValueError(f"at most two orbits can be drawn (model and reference), got {n_orbits}")
    return [{"color": theme.model, "linewidth": 1.5, "zorder": 5}, {**reference_line_style(theme), "zorder": 4}][
        :n_orbits
    ]


def orbit_summary(orbit: OrbitSolution) -> str:
    """One-line element summary, e.g. for a subtitle."""
    return (
        f"{orbit.label}: a = {orbit.a_au:.2f} AU, e = {orbit.elements.eccentricity:.3f}, "
        f"i = {orbit.inclination_deg:.2f}\N{DEGREE SIGN}"
    )


def plot_heliocentric_orbit(
    orbits: Sequence[OrbitSolution],
    planet_tracks: Mapping[str, np.ndarray],
    planet_positions: Mapping[str, np.ndarray],
    epoch_utc: datetime,
    theme: Theme = LIGHT,
) -> Figure:
    """Top-down and side view of the meteoroid orbits with the planets at the impact epoch.

    Args:
        orbits (Sequence[OrbitSolution]): One or two orbits; the first is the
            model (solid line, slot 1 colour), the second a reference (band in
            the slot 2 colour, under the model line).
        planet_tracks (Mapping[str, np.ndarray]): Heliocentric ecliptic
            positions [km] over one orbit, shape (n, 3), by planet name.
            "Earth" is highlighted.
        planet_positions (Mapping[str, np.ndarray]): Heliocentric ecliptic
            positions [km] at the impact epoch, by planet name.
        epoch_utc (datetime): Impact epoch, for the labels.
        theme (Theme): Colours.

    Returns:
        Figure: The figure.
    """
    styles = orbit_line_styles(theme, len(orbits))
    anomalies = np.linspace(0.0, 2.0 * math.pi, 721)
    orbit_paths = [positions_at_true_anomalies(orbit.elements, anomalies) / AU_KM for orbit in orbits]
    tracks = {name: track / AU_KM for name, track in planet_tracks.items()}
    positions = {name: position / AU_KM for name, position in planet_positions.items()}
    extent = 1.06 * max(np.abs(np.concatenate([*orbit_paths, *tracks.values()])[:, :2]).max(), MAIN_BELT_AU[1])
    z_extent = 1.25 * np.abs(np.concatenate([*orbit_paths, *tracks.values()])[:, 2]).max()

    width, top_height, side_height, header_height = 7.0, 6.75, 2.05, 0.75
    height = header_height + top_height + side_height
    with theme_context(theme):
        figure = new_figure(width, height)
        grid = figure.add_gridspec(3, 1, height_ratios=header_height_ratios(height, header_height, [top_height, side_height]))
        add_header(
            figure,
            grid[0],
            "Pre-encounter orbit of the meteoroid",
            "Heliocentric, J2000 ecliptic; meteoroid orbits drawn as fixed two-body ellipses, planets from the "
            "JPL ephemeris.\n" + "\n".join(orbit_summary(orbit) for orbit in orbits),
            theme,
        )
        top = figure.add_subplot(grid[1])
        side = figure.add_subplot(grid[2], sharex=top)

        _draw_main_belt(top, theme)
        for name, track in tracks.items():
            is_earth = name == "Earth"
            for axes, vertical in ((top, 1), (side, 2)):
                axes.plot(track[:, 0], track[:, vertical], color=theme.ink_secondary,
                          linewidth=1.0 if is_earth else 0.75, alpha=1.0 if is_earth else 0.7, zorder=2)  # fmt: skip
        for name, position in positions.items():
            is_earth = name == "Earth"
            top.scatter(*position[:2], s=64.0 if is_earth else 20.0, color=theme.earth if is_earth else theme.ink_secondary,
                        edgecolors=theme.surface, linewidths=1.5, zorder=6)  # fmt: skip
            label = f"Earth at impact\n{epoch_utc:%Y-%m-%d}" if is_earth else name
            _label_radially(top, position[:2], label, theme.ink if is_earth else theme.ink_secondary, theme)
        top.scatter(0.0, 0.0, s=90.0, color=theme.sun, edgecolors=theme.surface, linewidths=1.5, zorder=6)
        top.annotate("Sun", (0.0, 0.0), xytext=(7.0, -7.0), textcoords="offset points", color=theme.ink_secondary,
                     fontsize=8.0, va="top", path_effects=halo(theme), zorder=7)  # fmt: skip

        for orbit, path, style in zip(orbits, orbit_paths, styles):
            top.plot(path[:, 0], path[:, 1], label=orbit.label, **style)
            side.plot(path[:, 0], path[:, 2], **style)
        _direction_arrow(top, orbits[0].elements, styles[0]["color"])

        # Equal aspect through the y limits only, so the top view keeps the x scale it shares with the side view;
        # the panel is taller than wide, so the y range only grows.
        top.set_aspect("equal", adjustable="datalim")
        top.set_xlim(-extent, extent)
        top.set_ylabel("y [AU]")
        top.tick_params(labelbottom=False)
        top.set_title("Top view of the ecliptic (x towards the vernal equinox)")
        top.legend(loc="upper right")

        side.axhline(0.0, color=theme.axis, linewidth=0.75, zorder=1)
        side.set_ylim(-z_extent, z_extent)
        side.set_xlabel("x [AU]")
        side.set_ylabel("z [AU]")
        side.set_title("Side view: height above the ecliptic (vertical scale stretched)")
    return figure


def _draw_main_belt(axes: Axes, theme: Theme) -> None:
    """Annulus between the main-belt edges, with its name."""
    angles = np.linspace(0.0, 2.0 * math.pi, 361)
    inner, outer = MAIN_BELT_AU
    ring = np.concatenate([np.column_stack([outer * np.cos(angles), outer * np.sin(angles)]),
                           np.column_stack([inner * np.cos(angles[::-1]), inner * np.sin(angles[::-1])])])  # fmt: skip
    codes = np.full(len(ring), Path.LINETO)
    codes[[0, len(angles)]] = Path.MOVETO
    axes.add_patch(PathPatch(Path(ring, codes), facecolor=theme.context_fill, edgecolor="none", zorder=0))
    label_angle = math.radians(135.0)
    middle = 0.5 * (inner + outer)
    axes.text(middle * math.cos(label_angle), middle * math.sin(label_angle), "Main belt", rotation=45.0,
              ha="center", va="center", color=theme.ink_secondary, fontsize=8.0, zorder=1)  # fmt: skip


def _label_radially(axes: Axes, position: np.ndarray, text: str, colour: str, theme: Theme) -> None:
    """Label a point just outside it, on the side away from the Sun."""
    direction = position / max(np.linalg.norm(position), 1e-12)
    offset = 9.0 * direction
    axes.annotate(text, position, xytext=tuple(offset), textcoords="offset points", color=colour, fontsize=8.0,
                  ha="left" if direction[0] >= 0 else "right", va="bottom" if direction[1] >= 0 else "top",
                  path_effects=halo(theme), zorder=7)  # fmt: skip


def _direction_arrow(axes: Axes, elements: KeplerianElements, colour: str) -> None:
    """Arrowhead on the orbit at aphelion, pointing in the direction of motion."""
    before, after = positions_at_true_anomalies(elements, np.array([math.pi - 0.02, math.pi + 0.02])) / AU_KM
    axes.annotate("", xy=tuple(after[:2]), xytext=tuple(before[:2]),
                  arrowprops={"arrowstyle": "-|>", "color": colour, "linewidth": 1.5, "mutation_scale": 14}, zorder=5)  # fmt: skip
