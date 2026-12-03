"""Source-region context: (a, e) and (a, i) diagrams with resonances and NEO boundaries.

The diagrams place the orbit among the main-belt escape routes (Jupiter
mean-motion resonances and the nu6 secular resonance), the near-Earth
object groups (CNEOS definitions) and the Tisserand parameter with respect
to Jupiter. Values and definitions follow ``docs/source_region.md``.
"""

from collections.abc import Sequence
import math

from matplotlib.axes import Axes
from matplotlib.figure import Figure
import numpy as np

from .solar_system import MAIN_BELT_AU, OrbitSolution
from .style import LIGHT, Theme, add_header, header_height_ratios, new_figure, theme_context

JUPITER_A_AU = 5.2026
"""Semi-major axis of Jupiter [AU], for the Tisserand parameter."""

JUPITER_RESONANCES_AU = {"4:1": 2.065, "3:1": 2.501, "5:2": 2.824, "7:3": 2.957, "2:1": 3.277}
"""Jupiter mean-motion resonances, a = a_J (p/q)^(2/3) [AU]."""

NU6_AU = 2.1
"""Approximate location of the nu6 secular resonance at low inclination [AU]."""

APOLLO_AMOR_Q_AU = 1.017
AMOR_OUTER_Q_AU = 1.3
ATEN_ATIRA_Q_AU = 0.983

SEMI_MAJOR_AXIS_RANGE_AU = (0.5, 4.5)


def tisserand_jupiter(a_au: np.ndarray, eccentricity: np.ndarray, inclination_rad: np.ndarray) -> np.ndarray:
    """Tisserand parameter with respect to Jupiter, T_J = a_J/a + 2 cos i sqrt(a/a_J (1 - e^2))."""
    return JUPITER_A_AU / a_au + 2.0 * np.cos(inclination_rad) * np.sqrt(a_au / JUPITER_A_AU * (1.0 - eccentricity**2))


def tisserand_eccentricity(a_au: np.ndarray, tisserand: float = 3.0) -> np.ndarray:
    """Eccentricity at which T_J equals ``tisserand`` for i = 0 (NaN where there is none)."""
    root = (tisserand - JUPITER_A_AU / a_au) / 2.0
    one_minus_e2 = root**2 * JUPITER_A_AU / a_au
    valid = (root >= 0.0) & (one_minus_e2 <= 1.0)
    return np.where(valid, np.sqrt(np.clip(1.0 - one_minus_e2, 0.0, 1.0)), np.nan)


def plot_source_region(orbits: Sequence[OrbitSolution], theme: Theme = LIGHT) -> Figure:
    """(a, e) and (a, i) diagrams with resonances, NEO boundaries and T_J = 3.

    Args:
        orbits (Sequence[OrbitSolution]): One or two orbits; the first is the
            model (small circle, slot 1 colour), the second a reference (larger
            diamond under it, slot 2), with error bars from its uncertainties.
        theme (Theme): Colours.

    Returns:
        Figure: The figure.
    """
    if len(orbits) > 2:
        raise ValueError(f"at most two orbits can be drawn (model and reference), got {len(orbits)}")
    # The model is a small circle on top of the larger reference diamond, so both stay visible when they coincide.
    markers = [
        {"marker": "o", "s": 40.0, "color": theme.model, "zorder": 7},
        {"marker": "D", "s": 90.0, "color": theme.observed, "zorder": 6},
    ]
    max_inclination = max(orbit.inclination_deg + orbit.sigma_i_deg for orbit in orbits)
    width, height = 7.5, 4.9
    with theme_context(theme):
        figure = new_figure(width, height)
        grid = figure.add_gridspec(2, 2, height_ratios=header_height_ratios(height, 0.45, [1.0]))
        add_header(
            figure,
            grid[0, :],
            "Orbit in the context of the asteroid belt and the near-Earth objects",
            "Jupiter mean-motion resonances and \N{GREEK SMALL LETTER NU}6 bound the main-belt escape routes; "
            "NEO groups after CNEOS; T\N{LATIN SUBSCRIPT SMALL LETTER J}: Tisserand parameter.",
            theme,
        )
        eccentricity_axes = figure.add_subplot(grid[1, 0])
        inclination_axes = figure.add_subplot(grid[1, 1], sharex=eccentricity_axes)

        for axes, top in ((eccentricity_axes, 1.0), (inclination_axes, max(2.0, 2.0 * max_inclination))):
            _draw_resonances(axes, top, theme)
            axes.set_ylim(0.0, top)
        _draw_neo_boundaries(eccentricity_axes, theme)

        for orbit, marker in zip(orbits, markers):
            tisserand = float(tisserand_jupiter(orbit.a_au, orbit.elements.eccentricity, orbit.elements.inclination_rad))
            label = f"{orbit.label} (T\N{LATIN SUBSCRIPT SMALL LETTER J} = {tisserand:.2f})"
            for axes, value, sigma in (
                (eccentricity_axes, orbit.elements.eccentricity, orbit.sigma_e),
                (inclination_axes, orbit.inclination_deg, orbit.sigma_i_deg),
            ):
                axes.errorbar(orbit.a_au, value, xerr=orbit.sigma_a_au or None, yerr=sigma or None,
                              color=marker["color"], elinewidth=1.0, capsize=0.0, linestyle="", zorder=5)  # fmt: skip
                axes.scatter(orbit.a_au, value, edgecolors=theme.surface, linewidths=1.5, label=label, **marker)

        eccentricity_axes.set_xlim(*SEMI_MAJOR_AXIS_RANGE_AU)
        eccentricity_axes.set_xlabel("Semi-major axis a [AU]")
        eccentricity_axes.set_ylabel("Eccentricity e")
        eccentricity_axes.set_title("Eccentricity")
        inclination_axes.set_xlabel("Semi-major axis a [AU]")
        inclination_axes.set_ylabel("Inclination i [\N{DEGREE SIGN}]")
        inclination_axes.set_title("Inclination")
        handles, labels = inclination_axes.get_legend_handles_labels()
        figure.legend(handles, labels, loc="outside lower center", ncols=len(orbits))
    return figure


def _draw_resonances(axes: Axes, top: float, theme: Theme) -> None:
    """Main-belt band, Jupiter resonances and nu6, labelled along the top edge."""
    axes.axvspan(*MAIN_BELT_AU, color=theme.context_fill, linewidth=0.0, zorder=0)
    axes.text(0.5 * sum(MAIN_BELT_AU), 0.03 * top, "Main belt", ha="center", va="bottom", color=theme.ink_secondary,
              fontsize=7.5, zorder=1)  # fmt: skip
    for name, a_au in JUPITER_RESONANCES_AU.items():
        axes.axvline(a_au, color=theme.ink_secondary, linewidth=0.75, zorder=1)
        axes.text(a_au, top, name, rotation=90.0, ha="right", va="top", color=theme.ink_secondary, fontsize=7.5,
                  zorder=1)  # fmt: skip
    axes.text(NU6_AU, 0.5 * top, "\N{GREEK SMALL LETTER NU}6 (low i)", rotation=90.0, ha="left", va="center",
              color=theme.ink_secondary, fontsize=7.5, zorder=1)  # fmt: skip


def _draw_neo_boundaries(axes: Axes, theme: Theme) -> None:
    """Perihelion and aphelion boundaries of the NEO groups and the T_J = 3 curve (i = 0)."""
    a = np.linspace(*SEMI_MAJOR_AXIS_RANGE_AU, 400)
    above_one = a[a > 1.0]
    below_one = a[a < 1.0]
    curves = [
        (above_one, 1.0 - APOLLO_AMOR_Q_AU / above_one, theme.ink, "-", f"q = {APOLLO_AMOR_Q_AU} AU", 3.55),
        (above_one, 1.0 - AMOR_OUTER_Q_AU / above_one, theme.ink_secondary, "-", f"q = {AMOR_OUTER_Q_AU} AU", 3.55),
        (below_one, ATEN_ATIRA_Q_AU / below_one - 1.0, theme.ink, "-", f"Q = {ATEN_ATIRA_Q_AU} AU", 0.72),
        (a, tisserand_eccentricity(a), theme.ink, "--", "Tⱼ = 3 (i = 0)", 3.9),
    ]
    for x, e, colour, style, label, label_a in curves:
        axes.plot(x, e, color=colour, linestyle=style, linewidth=1.0, zorder=2)
        (e_before, e_at, e_after) = np.interp([label_a - 0.05, label_a, label_a + 0.05], x, e)
        axes.text(label_a, e_at + 0.012, label, rotation=math.degrees(math.atan2(e_after - e_before, 0.1)),
                  transform_rotates_text=True, rotation_mode="anchor", ha="center", va="bottom", color=colour,
                  fontsize=7.5, zorder=3)  # fmt: skip
    axes.axvline(1.0, color=theme.ink_secondary, linewidth=0.75, zorder=1)
    for name, a_au, e in (("Apollo", 3.75, 0.93), ("Amor", 4.25, 0.727), ("Aten", 0.8, 0.85), ("Atira", 0.62, 0.1)):
        axes.text(a_au, e, name, ha="center", va="center", color=theme.ink, fontsize=8.0, fontweight="bold", zorder=3)
