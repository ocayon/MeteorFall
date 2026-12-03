"""Colours, type and axes styling shared by the MeteorFall figures.

The palette is the validated reference palette of the data-visualisation
guidelines the figures follow: categorical slot 1 (blue) marks model
results, slot 2 (orange) marks observations and published values, slot 3
(aqua) is the Earth, and magnitudes (fragment mass) use the one-hue blue
ramp. Context such as planets and resonances is drawn in the secondary ink
so the data stays the loudest element. Static figures use the light theme,
the animation the dark one.
"""

from contextlib import AbstractContextManager
from dataclasses import dataclass

import matplotlib as mpl
from matplotlib import font_manager, patheffects
from matplotlib.axes import Axes
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from matplotlib.figure import Figure
from matplotlib.gridspec import SubplotSpec
import numpy as np

BLUE_RAMP = (
    "#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced", "#338ced",
    "#257de0", "#2370cd", "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e",
)  # fmt: skip
"""Sequential blue ramp, steps 100 to 700."""

PREFERRED_FONTS = ("Segoe UI", "Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans")
"""System sans-serif faces, in order of preference."""


def installed_sans_serif_fonts() -> list[str]:
    """The first installed preferred face, then DejaVu Sans (shipped with matplotlib) for missing glyphs.

    A concrete family, rather than the generic ``sans-serif``, keeps the
    choice when the figure is drawn outside :func:`theme_context`.
    """
    installed = {font.name for font in font_manager.fontManager.ttflist}
    first = next((name for name in PREFERRED_FONTS if name in installed), "DejaVu Sans")
    return list(dict.fromkeys([first, "DejaVu Sans"]))


@dataclass(frozen=True)
class Theme:
    """Colours of one rendering mode.

    Attributes:
        surface (str): Chart surface.
        ink (str): Primary text and reference marks.
        ink_secondary (str): Axis labels, ticks, legends and context lines.
        grid (str): Gridlines.
        axis (str): Axis lines.
        context_fill (str): Faint fill for context regions (main belt).
        model (str): Model results (categorical slot 1).
        observed (str): Observations and published values (slot 2).
        earth (str): The Earth (slot 3).
        sun (str): The Sun (slot 4).
        mass_ramp (tuple[str, ...]): Sequential ramp for fragment mass, low to high.
    """

    surface: str
    ink: str
    ink_secondary: str
    grid: str
    axis: str
    context_fill: str
    model: str
    observed: str
    earth: str
    sun: str
    mass_ramp: tuple[str, ...]

    def mass_colormap(self) -> LinearSegmentedColormap:
        """Colormap for log fragment mass, from the surface-near end of the ramp to the far end."""
        return LinearSegmentedColormap.from_list("fragment_mass", self.mass_ramp)

    def rc_params(self) -> dict:
        """Matplotlib settings for this theme."""
        return {
            "font.family": installed_sans_serif_fonts(),
            "font.size": 9.0,
            "axes.titlesize": 10.0,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "axes.titlecolor": self.ink,
            "axes.labelsize": 9.0,
            "axes.labelcolor": self.ink_secondary,
            "axes.facecolor": self.surface,
            "axes.edgecolor": self.axis,
            "axes.linewidth": 0.75,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "axes.axisbelow": True,
            "grid.color": self.grid,
            "grid.linewidth": 0.75,
            "grid.linestyle": "-",
            "xtick.color": self.axis,
            "ytick.color": self.axis,
            "xtick.labelcolor": self.ink_secondary,
            "ytick.labelcolor": self.ink_secondary,
            "xtick.labelsize": 8.0,
            "ytick.labelsize": 8.0,
            "legend.frameon": False,
            "legend.fontsize": 8.0,
            "legend.labelcolor": self.ink_secondary,
            "figure.facecolor": self.surface,
            "savefig.facecolor": self.surface,
            "lines.linewidth": 1.5,
            "lines.solid_capstyle": "round",
            "lines.solid_joinstyle": "round",
            "mathtext.default": "regular",
        }


LIGHT = Theme(
    surface="#ffffff",
    ink="#191919",
    ink_secondary="#666666",
    grid="#e7e7e7",
    axis="#c2c2c2",
    context_fill="#efefef",
    model="#257de0",
    observed="#f47230",
    earth="#00b894",
    sun="#f2a600",
    mass_ramp=BLUE_RAMP[2:],
)
"""Light theme for the static figures."""

DARK = Theme(
    surface="#0b0b0b",
    ink="#efefef",
    ink_secondary="#9c9c9c",
    grid="#303030",
    axis="#474747",
    context_fill="#191919",
    model="#338ced",
    observed="#e76624",
    earth="#00a888",
    sun="#d28e05",
    mass_ramp=BLUE_RAMP[6::-1],
)
"""Dark theme for the animation; the mass ramp runs from step 400 to the lightest step, away from the surface."""


def reference_line_style(theme: Theme) -> dict:
    """Line style of an observed or published reference drawn under a model line: a wide translucent band."""
    return {"color": theme.observed, "linewidth": 4.0, "alpha": 0.45, "solid_capstyle": "round"}


def halo(theme: Theme) -> list[patheffects.AbstractPathEffect]:
    """Surface-coloured outline that keeps a text label legible where it crosses lines."""
    return [patheffects.withStroke(linewidth=2.5, foreground=theme.surface)]


def theme_context(theme: Theme) -> AbstractContextManager:
    """Context in which the matplotlib settings of ``theme`` apply; create every artist inside it."""
    return mpl.rc_context(theme.rc_params())


def new_figure(width_in: float, height_in: float, layout: str | None = "constrained") -> Figure:
    """Figure with an Agg canvas, independent of pyplot (call inside :func:`theme_context`)."""
    figure = Figure(figsize=(width_in, height_in), layout=layout)
    FigureCanvasAgg(figure)
    return figure


def mass_norm(mass_kg: np.ndarray) -> LogNorm:
    """Logarithmic colour normalisation over the range of the given masses (at least one decade)."""
    mass = np.asarray(mass_kg, dtype=float)
    positive = mass[mass > 0.0]
    low, high = (positive.min(), positive.max()) if positive.size else (1e-3, 1.0)
    return LogNorm(low, max(high, 10.0 * low))


def format_mass(mass_kg: float) -> str:
    """Short mass label in mg, g or kg, with three significant figures and no exponent."""
    if mass_kg >= 1.0:
        value, unit = mass_kg, "kg"
    elif mass_kg >= 1e-3:
        value, unit = mass_kg * 1e3, "g"
    else:
        value, unit = mass_kg * 1e6, "mg"
    return f"{float(f'{value:.3g}'):,g} {unit}"


def mass_axis_formatter() -> mpl.ticker.FuncFormatter:
    """Tick formatter for an axis in kilograms that prints mg, g or kg."""
    return mpl.ticker.FuncFormatter(lambda value, _: format_mass(value) if value > 0 else "")


def add_header(figure: Figure, spec: SubplotSpec, title: str, subtitle: str, theme: Theme) -> Axes:
    """Title and secondary-ink subtitle in a text-only axes, so the layout engine reserves their space.

    Args:
        figure (Figure): Figure to draw in.
        spec (SubplotSpec): Grid cell of the header, usually the full top row.
        title (str): Title, primary ink.
        subtitle (str): One or two lines of context, secondary ink.
        theme (Theme): Colours.

    Returns:
        Axes: The header axes (axis switched off).
    """
    header = figure.add_subplot(spec)
    header.set_axis_off()
    header.text(0.0, 1.0, title, transform=header.transAxes, va="top", ha="left", color=theme.ink,
                fontsize=11.0, fontweight="bold")  # fmt: skip
    header.text(0.0, 0.0, subtitle, transform=header.transAxes, va="bottom", ha="left", color=theme.ink_secondary,
                fontsize=8.5, linespacing=1.4)  # fmt: skip
    return header


def header_height_ratios(figure_height_in: float, header_height_in: float, panel_ratios: list[float]) -> list[float]:
    """Gridspec height ratios that give the header row a fixed height in inches."""
    panels_height = figure_height_in - header_height_in
    return [header_height_in] + [panels_height * r / sum(panel_ratios) for r in panel_ratios]
