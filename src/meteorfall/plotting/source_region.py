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

from ..orbit import OrbitSamples
from ..source_region import (
    AMOR_PERIHELION_LIMIT_AU,
    EARTH_APHELION_AU,
    EARTH_PERIHELION_AU,
    JUPITER_RESONANCES_AU,
    NU6_LOW_INCLINATION_AU,
    tisserand_eccentricity,
    tisserand_jupiter,
)
from .solar_system import MAIN_BELT_AU, OrbitSolution
from .style import LIGHT, Theme, add_header, header_height_ratios, new_figure, theme_context

SEMI_MAJOR_AXIS_RANGE_AU = (0.5, 4.5)

CLONE_STYLE = {"s": 2.0, "alpha": 0.12, "linewidths": 0.0, "rasterized": True, "zorder": 4}
"""Monte Carlo clones: small translucent dots in the model colour."""

CLONE_LABEL = "Model clones"


def plot_source_region(
    orbits: Sequence[OrbitSolution], theme: Theme = LIGHT, samples: OrbitSamples | None = None
) -> Figure:
    """(a, e) and (a, i) diagrams with resonances, NEO boundaries and T_J = 3.

    Args:
        orbits (Sequence[OrbitSolution]): One or two orbits; the first is the
            model (small circle, slot 1 colour), the second a reference (larger
            diamond under it, slot 2), with error bars from its uncertainties.
        theme (Theme): Colours.
        samples (OrbitSamples | None): Monte Carlo clones of the model orbit,
            drawn as a cloud in the model colour.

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
        if samples is not None:
            _draw_clones(eccentricity_axes, inclination_axes, samples, theme)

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
        _add_legend(figure, inclination_axes)
    return figure


def plot_orbit_samples(samples: OrbitSamples, orbits: Sequence[OrbitSolution], theme: Theme = LIGHT) -> Figure:
    """Close-up of the Monte Carlo clones in (a, e) and (a, i), with T_J = 3 and the resonances on either side.

    Args:
        samples (OrbitSamples): Monte Carlo clones of the model orbit.
        orbits (Sequence[OrbitSolution]): Model and, optionally, a reference
            orbit with its uncertainties (as in :func:`plot_source_region`).
        theme (Theme): Colours.

    Returns:
        Figure: The figure.
    """
    region = samples.source_region()
    median_a = float(np.median(samples.a_au))
    bracketing = [
        max((a for a in JUPITER_RESONANCES_AU.values() if a < median_a), default=median_a),
        min((a for a in JUPITER_RESONANCES_AU.values() if a > median_a), default=median_a),
    ]
    a_range = _padded_range(samples.a_au, [orbit.a_au for orbit in orbits] + bracketing, pad=0.08)
    e_range = _padded_range(samples.eccentricity, [orbit.elements.eccentricity for orbit in orbits])
    i_range = _padded_range(samples.inclination_deg, [orbit.inclination_deg for orbit in orbits])
    width, height = 7.5, 4.6
    with theme_context(theme):
        figure = new_figure(width, height)
        grid = figure.add_gridspec(2, 2, height_ratios=header_height_ratios(height, 0.55, [1.0]))
        add_header(
            figure,
            grid[0, :],
            "Orbit uncertainty from the trajectory errors",
            f"{region.n_orbits} clones of the observed trajectory; "
            f"T\N{LATIN SUBSCRIPT SMALL LETTER J} = {region.tisserand_median:.3f} \N{PLUS-MINUS SIGN} "
            f"{region.tisserand_std:.3f}, {100.0 * region.fraction_comet_like:.0f}% of the clones below 3 "
            "(Jupiter-family-comet side).",
            theme,
        )
        eccentricity_axes = figure.add_subplot(grid[1, 0])
        inclination_axes = figure.add_subplot(grid[1, 1], sharex=eccentricity_axes)
        for axes in (eccentricity_axes, inclination_axes):
            for name, a_au in JUPITER_RESONANCES_AU.items():
                if a_range[0] < a_au < a_range[1]:
                    axes.axvline(a_au, color=theme.ink_secondary, linewidth=0.75, zorder=1)
                    axes.annotate(f"{name} resonance", (a_au, 1.0), xycoords=("data", "axes fraction"),
                                  xytext=(-3.0, -3.0), textcoords="offset points", rotation=90.0, ha="right",
                                  va="top", color=theme.ink_secondary, fontsize=7.5)  # fmt: skip
        a_line = np.linspace(*a_range, 200)
        eccentricity_axes.plot(a_line, tisserand_eccentricity(a_line), color=theme.ink, linestyle="--", linewidth=1.0,
                               zorder=2, label="T\N{LATIN SUBSCRIPT SMALL LETTER J} = 3 (i = 0)")  # fmt: skip
        _draw_clones(eccentricity_axes, inclination_axes, samples, theme)
        markers = [
            {"marker": "o", "s": 40.0, "color": theme.model, "zorder": 7},
            {"marker": "D", "s": 90.0, "color": theme.observed, "zorder": 6},
        ]
        for orbit, marker in zip(orbits, markers):
            for axes, value, sigma in (
                (eccentricity_axes, orbit.elements.eccentricity, orbit.sigma_e),
                (inclination_axes, orbit.inclination_deg, orbit.sigma_i_deg),
            ):
                axes.errorbar(orbit.a_au, value, xerr=orbit.sigma_a_au or None, yerr=sigma or None,
                              color=marker["color"], elinewidth=1.0, capsize=0.0, linestyle="", zorder=5)  # fmt: skip
                axes.scatter(orbit.a_au, value, edgecolors=theme.surface, linewidths=1.5, label=orbit.label, **marker)
        eccentricity_axes.set_xlim(*a_range)
        eccentricity_axes.set_ylim(*e_range)
        inclination_axes.set_ylim(*i_range)
        eccentricity_axes.set_xlabel("Semi-major axis a [AU]")
        eccentricity_axes.set_ylabel("Eccentricity e")
        eccentricity_axes.set_title("Eccentricity")
        inclination_axes.set_xlabel("Semi-major axis a [AU]")
        inclination_axes.set_ylabel("Inclination i [\N{DEGREE SIGN}]")
        inclination_axes.set_title("Inclination")
        _add_legend(figure, eccentricity_axes)
    return figure


def _draw_clones(eccentricity_axes: Axes, inclination_axes: Axes, samples: OrbitSamples, theme: Theme) -> None:
    """Monte Carlo clones as a cloud in both panels."""
    label = f"{CLONE_LABEL} (n = {samples.a_au.size})"
    eccentricity_axes.scatter(samples.a_au, samples.eccentricity, color=theme.model, label=label, **CLONE_STYLE)
    inclination_axes.scatter(samples.a_au, samples.inclination_deg, color=theme.model, label=label, **CLONE_STYLE)


def _add_legend(figure: Figure, axes: Axes) -> None:
    """Legend below the panels from the entries of ``axes``; the clone marker drawn opaque and larger."""
    handles, labels = axes.get_legend_handles_labels()
    legend = figure.legend(handles, labels, loc="outside lower center", ncols=len(labels))
    for handle, label in zip(legend.legend_handles, labels):
        if label.startswith(CLONE_LABEL):
            handle.set_alpha(0.7)
            handle.set_sizes([16.0])


def _padded_range(values: np.ndarray, extra: Sequence[float], pad: float = 0.15) -> tuple[float, float]:
    """Range of the 0.5-99.5 percentiles of ``values`` and the ``extra`` points, padded on both sides."""
    low = min(float(np.percentile(values, 0.5)), *extra)
    high = max(float(np.percentile(values, 99.5)), *extra)
    margin = pad * (high - low)
    return low - margin, high + margin


def _draw_resonances(axes: Axes, top: float, theme: Theme) -> None:
    """Main-belt band, Jupiter resonances and nu6, labelled along the top edge."""
    axes.axvspan(*MAIN_BELT_AU, color=theme.context_fill, linewidth=0.0, zorder=0)
    axes.text(0.5 * sum(MAIN_BELT_AU), 0.03 * top, "Main belt", ha="center", va="bottom", color=theme.ink_secondary,
              fontsize=7.5, zorder=1)  # fmt: skip
    for name, a_au in JUPITER_RESONANCES_AU.items():
        axes.axvline(a_au, color=theme.ink_secondary, linewidth=0.75, zorder=1)
        axes.text(a_au, top, name, rotation=90.0, ha="right", va="top", color=theme.ink_secondary, fontsize=7.5,
                  zorder=1)  # fmt: skip
    axes.text(NU6_LOW_INCLINATION_AU, 0.5 * top, "\N{GREEK SMALL LETTER NU}6 (low i)", rotation=90.0, ha="left", va="center",
              color=theme.ink_secondary, fontsize=7.5, zorder=1)  # fmt: skip


def _draw_neo_boundaries(axes: Axes, theme: Theme) -> None:
    """Perihelion and aphelion boundaries of the NEO groups and the T_J = 3 curve (i = 0)."""
    a = np.linspace(*SEMI_MAJOR_AXIS_RANGE_AU, 400)
    above_one = a[a > 1.0]
    below_one = a[a < 1.0]
    curves = [
        (above_one, 1.0 - EARTH_APHELION_AU / above_one, theme.ink, "-", f"q = {EARTH_APHELION_AU} AU", 3.55),
        (above_one, 1.0 - AMOR_PERIHELION_LIMIT_AU / above_one, theme.ink_secondary, "-", f"q = {AMOR_PERIHELION_LIMIT_AU} AU", 3.55),
        (below_one, EARTH_PERIHELION_AU / below_one - 1.0, theme.ink, "-", f"Q = {EARTH_PERIHELION_AU} AU", 0.72),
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
