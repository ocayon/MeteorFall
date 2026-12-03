"""Figures and animation of MeteorFall results (matplotlib only).

Every plotting function takes its data as arguments and returns a
matplotlib ``Figure`` (or ``FuncAnimation``); the only computation here is
the geometry needed for drawing. ``scripts/make_figures.py`` builds the
full set for any fall in ``data/``; ``docs/plotting.md`` describes it.
"""

from .approach import ApproachAnimator, ApproachScene, Stage, Storyboard, animate_approach, build_approach_scene
from .solar_system import OrbitSolution, plot_heliocentric_orbit
from .source_region import plot_orbit_samples, plot_source_region
from .strewn import plot_strewn_field
from .trajectory import FragmentPath, plot_atmospheric_trajectory, reintegrate_fragments

__all__ = [
    "ApproachAnimator",
    "ApproachScene",
    "FragmentPath",
    "OrbitSolution",
    "Stage",
    "Storyboard",
    "animate_approach",
    "build_approach_scene",
    "plot_atmospheric_trajectory",
    "plot_heliocentric_orbit",
    "plot_orbit_samples",
    "plot_source_region",
    "plot_strewn_field",
    "reintegrate_fragments",
]
