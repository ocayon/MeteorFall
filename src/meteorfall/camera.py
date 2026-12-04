"""Calibration of a camera: from pixels to directions on the sky (issue #30, step 2).

**The model.** The camera looks along an optical axis (azimuth, altitude) and is turned about it by a roll angle. A
direction at angle theta from the axis lands at a distance r = f (theta + k1 theta^3 + k2 theta^5) from the principal
point (cx, cy). This one form covers all-sky and fisheye lenses (r close to f theta) and ordinary lenses (f tan
theta is close to the odd polynomial up to about 50 deg off axis). The columns are scaled by an aspect ratio, for
images resized without keeping it (the Nyrölä still of the Ådalen fireball: about 1.12). Up to nine parameters,
fewer when there are few points (:data:`PARAMETER_SETS`).

**The reference points** are stars, or landmarks whose direction a person reads from a map. A person names a few
stars and clicks near them; :func:`snap_to_star` moves each click onto the star's centroid, :func:`fit_camera`
fits the model, :func:`add_catalogue_stars` finds further catalogue stars where the fit puts them, and the fit is
repeated. :func:`assess_calibration` says whether the result can be used and, if not, what to do.

Directions are apparent (refracted), as the camera sees them. For a fireball, which is inside the atmosphere,
the refraction is smaller than for a star; this matters close to the horizon and is left to the triangulation.
"""

from dataclasses import asdict, dataclass, field
from pathlib import Path
import json

import numpy as np
from scipy import ndimage
from scipy.optimize import least_squares

from .geodesy import enu_to_ecef_vector, lla_to_ecef

PARAMETER_SETS = (
    (4, ("az0_deg", "alt0_deg", "roll_deg", "f_px")),
    (5, ("az0_deg", "alt0_deg", "roll_deg", "f_px", "k1")),
    (7, ("az0_deg", "alt0_deg", "roll_deg", "f_px", "k1", "cx_px", "cy_px")),
    (10, ("az0_deg", "alt0_deg", "roll_deg", "f_px", "k1", "cx_px", "cy_px", "aspect")),
    (14, ("az0_deg", "alt0_deg", "roll_deg", "f_px", "k1", "k2", "cx_px", "cy_px", "aspect")),
)
"""(least number of points, parameters fitted): more parameters as more points are known."""


@dataclass(frozen=True)
class CameraModel:
    """A calibrated camera (see the module docstring for the projection).

    Attributes:
        az0_deg (float): Azimuth of the optical axis, from north through east [deg].
        alt0_deg (float): Altitude of the optical axis [deg].
        roll_deg (float): Rotation of the image about the axis [deg].
        f_px (float): Scale [px per radian near the axis].
        k1 (float): Cubic distortion.
        k2 (float): Fifth-order distortion.
        cx_px (float): Principal point, column [px].
        cy_px (float): Principal point, row [px].
        aspect (float): Scale of the columns relative to the rows.
        width_px (int): Image width [px].
        height_px (int): Image height [px].
    """

    az0_deg: float
    alt0_deg: float
    roll_deg: float
    f_px: float
    k1: float = 0.0
    k2: float = 0.0
    cx_px: float = 0.0
    cy_px: float = 0.0
    aspect: float = 1.0
    width_px: int = 0
    height_px: int = 0

    def _axes(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        az0, alt0, roll = np.radians([self.az0_deg, self.alt0_deg, self.roll_deg])
        axis = _enu(az0, alt0)
        right0 = np.array([np.cos(az0), -np.sin(az0), 0.0])
        up0 = np.cross(right0, axis)
        right = np.cos(roll) * right0 + np.sin(roll) * up0
        up = -np.sin(roll) * right0 + np.cos(roll) * up0
        return axis, right, up

    def pixel(self, az_deg, alt_deg) -> tuple[np.ndarray, np.ndarray]:
        """Pixel (column, row) of directions (azimuth, altitude) [deg]."""
        axis, right, up = self._axes()
        e = _enu(np.radians(az_deg), np.radians(alt_deg))
        a, b, c = e @ right, e @ up, e @ axis
        h = np.hypot(a, b)
        theta = np.arctan2(h, c)
        r = self.f_px * (theta + self.k1 * theta**3 + self.k2 * theta**5)
        with np.errstate(invalid="ignore", divide="ignore"):
            ca, sb = np.where(h > 0, a / h, 0.0), np.where(h > 0, b / h, 0.0)
        return self.cx_px + self.aspect * r * ca, self.cy_px - r * sb

    def direction(self, x_px, y_px) -> tuple[np.ndarray, np.ndarray]:
        """Direction (azimuth, altitude) [deg] of pixels (column, row)."""
        axis, right, up = self._axes()
        dx = (np.asarray(x_px, dtype=float) - self.cx_px) / self.aspect
        dy = self.cy_px - np.asarray(y_px, dtype=float)
        r = np.hypot(dx, dy)
        theta = r / self.f_px
        for _ in range(30):  # Newton on f (t + k1 t^3 + k2 t^5) = r
            value = self.f_px * (theta + self.k1 * theta**3 + self.k2 * theta**5) - r
            slope = self.f_px * (1 + 3 * self.k1 * theta**2 + 5 * self.k2 * theta**4)
            theta = theta - value / slope
        with np.errstate(invalid="ignore", divide="ignore"):
            ca, sb = np.where(r > 0, dx / r, 0.0), np.where(r > 0, dy / r, 0.0)
        e = (np.cos(theta)[..., None] * axis + np.sin(theta)[..., None] * (ca[..., None] * right + sb[..., None] * up))
        az = np.degrees(np.arctan2(e[..., 0], e[..., 1])) % 360.0
        alt = np.degrees(np.arcsin(np.clip(e[..., 2], -1.0, 1.0)))
        return az, alt

    def scale_deg_per_px(self) -> float:
        """Angular size of a pixel near the axis [deg]."""
        return float(np.degrees(1.0 / self.f_px))

    def to_json(self, path: str | Path, **extra) -> None:
        """Write the model (and any extra entries, e.g. the site and the points used) as JSON."""
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        Path(path).write_text(json.dumps({"camera": asdict(self), **extra}, indent=1, default=_jsonable),
                              encoding="utf-8")

    @staticmethod
    def from_json(path: str | Path) -> "CameraModel":
        return CameraModel(**json.loads(Path(path).read_text(encoding="utf-8"))["camera"])


def _jsonable(value):
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, np.ndarray):
        return value.tolist()
    return str(value)


def _enu(az, alt) -> np.ndarray:
    """Unit vectors (east, north, up) of azimuths and altitudes [rad]; shape (..., 3)."""
    az, alt = np.asarray(az, dtype=float), np.asarray(alt, dtype=float)
    return np.stack([np.cos(alt) * np.sin(az), np.cos(alt) * np.cos(az), np.sin(alt)], axis=-1)


@dataclass(frozen=True)
class ReferencePoint:
    """A point with a known direction: a star, or a landmark read from a map.

    Attributes:
        label (str): Name, e.g. "Capella" or "church tower".
        x_px (float): Column [px].
        y_px (float): Row [px].
        az_deg (float): Azimuth [deg].
        alt_deg (float): Altitude [deg] (apparent, with refraction).
        source (str): "picked" (by a person) or "catalogue" (found by the fit).
        vmag (float): Magnitude of a star (nan for a landmark).
    """

    label: str
    x_px: float
    y_px: float
    az_deg: float
    alt_deg: float
    source: str = "picked"
    vmag: float = float("nan")


@dataclass(frozen=True)
class CalibrationResult:
    """A fitted camera and how well it fits.

    Attributes:
        model (CameraModel): The camera.
        points (tuple[ReferencePoint, ...]): Points used in the fit.
        residuals_px (np.ndarray): Distance between each point and where the model puts it [px].
        rejected (tuple[tuple[ReferencePoint, float], ...]): Points left out as outliers, with their residual [px].
        parameters (tuple[str, ...]): Parameters fitted (the others kept at their start values).
    """

    model: CameraModel
    points: tuple[ReferencePoint, ...]
    residuals_px: np.ndarray
    rejected: tuple[tuple[ReferencePoint, float], ...] = field(default_factory=tuple)
    parameters: tuple[str, ...] = ()

    @property
    def rms_px(self) -> float:
        return float(np.sqrt(np.mean(self.residuals_px**2))) if len(self.residuals_px) else float("nan")


def _parameters_for(n_points: int) -> tuple[str, ...]:
    chosen = ()
    for least, names in PARAMETER_SETS:
        if n_points >= least:
            chosen = names
    return chosen


def _residuals(values, names, base: CameraModel, x, y, az, alt) -> np.ndarray:
    model = CameraModel(**{**asdict(base), **dict(zip(names, values))})
    px, py = model.pixel(az, alt)
    return np.concatenate([px - x, py - y])


def fit_camera(points: list[ReferencePoint], width_px: int, height_px: int, start: CameraModel | None = None,
               parameters: tuple[str, ...] | None = None) -> CalibrationResult:
    """Fit the camera model to reference points.

    Without a start, the pointing, roll and scale are searched on a grid (every 30 deg in azimuth, four altitudes,
    every 45 deg in roll, four fields of view), the 30 best starts are refined, and the best fit is kept. The loss
    is robust (soft L1 with a 2 px scale), so one wrong point does not pull the fit far.

    Args:
        points (list[ReferencePoint]): At least four points.
        width_px (int): Image width [px].
        height_px (int): Image height [px].
        start (CameraModel | None): Start values (e.g. a previous fit).
        parameters (tuple[str, ...] | None): Parameters to fit; by default as many as the points allow.

    Returns:
        CalibrationResult: The fit and its residuals.
    """
    if len(points) < 4:
        raise ValueError(f"at least 4 reference points are needed, {len(points)} given")
    x = np.array([p.x_px for p in points])
    y = np.array([p.y_px for p in points])
    az = np.array([p.az_deg for p in points])
    alt = np.array([p.alt_deg for p in points])
    names = parameters or _parameters_for(len(points))
    if start is None:
        starts = _grid_starts(x, y, az, alt, width_px, height_px)
    else:
        starts = [start]
    best = None
    for guess in starts:
        solution = least_squares(_residuals, [getattr(guess, n) for n in names], args=(names, guess, x, y, az, alt),
                                 loss="soft_l1", f_scale=2.0, x_scale="jac", max_nfev=400)
        if best is None or solution.cost < best[0].cost:
            best = (solution, guess)
    solution, guess = best
    model = CameraModel(**{**asdict(guess), **dict(zip(names, solution.x))})
    model = _canonical(model)
    px, py = model.pixel(az, alt)
    return CalibrationResult(model, tuple(points), np.hypot(px - x, py - y), (), tuple(names))


def _canonical(model: CameraModel) -> CameraModel:
    values = asdict(model)
    values["az0_deg"] %= 360.0
    values["roll_deg"] = (values["roll_deg"] + 180.0) % 360.0 - 180.0
    return CameraModel(**values)


def _grid_starts(x, y, az, alt, width_px, height_px, keep: int = 30) -> list[CameraModel]:
    diagonal = np.hypot(width_px, height_px)
    names = ("az0_deg", "alt0_deg", "roll_deg", "f_px")
    scored = []
    for fov in (40.0, 90.0, 150.0, 200.0):
        f = (diagonal / 2.0) / np.radians(fov / 2.0)
        for az0 in range(0, 360, 30):
            for alt0 in (5.0, 30.0, 60.0, 89.0):
                for roll in range(-180, 180, 45):
                    guess = CameraModel(az0, alt0, roll, f, cx_px=width_px / 2.0, cy_px=height_px / 2.0,
                                        width_px=width_px, height_px=height_px)
                    r = _residuals([getattr(guess, n) for n in names], names, guess, x, y, az, alt)
                    scored.append((float(np.sum(np.log1p(r**2 / 50.0**2))), guess))
    scored.sort(key=lambda item: item[0])
    refined = []
    for _, guess in scored[:keep]:
        solution = least_squares(_residuals, [getattr(guess, n) for n in names], args=(names, guess, x, y, az, alt),
                                 loss="soft_l1", f_scale=10.0, x_scale="jac", max_nfev=200)
        refined.append((solution.cost, CameraModel(**{**asdict(guess), **dict(zip(names, solution.x))})))
    refined.sort(key=lambda item: item[0])
    return [model for _, model in refined[:5]]


def fit_with_rejection(points: list[ReferencePoint], width_px: int, height_px: int,
                       start: CameraModel | None = None, threshold_px: float = 5.0,
                       sigma: float = 3.0) -> CalibrationResult:
    """Fit, then leave out the worst point if it is farther than max(threshold, sigma x robust spread) from the
    fit, and fit again, until none is left out. The spread is 1.48 times the median residual, which wrong points do
    not inflate as they inflate the RMS. Rejected points are reported so that a person can check them."""
    kept = list(points)
    rejected: list[tuple[ReferencePoint, float]] = []
    result = fit_camera(kept, width_px, height_px, start)
    while True:
        limit = max(threshold_px, sigma * 1.4826 * float(np.median(result.residuals_px)))
        worst = int(np.argmax(result.residuals_px))
        if result.residuals_px[worst] <= limit or len(kept) <= 4:
            break
        rejected.append((kept[worst], float(result.residuals_px[worst])))
        del kept[worst]
        result = fit_camera(kept, width_px, height_px, result.model)
    return CalibrationResult(result.model, result.points, result.residuals_px, tuple(rejected), result.parameters)


def star_image(image: np.ndarray) -> tuple[np.ndarray, float]:
    """Image with the background removed, for finding stars (difference of Gaussians), and its robust noise."""
    image = np.asarray(image, dtype=np.float32)
    high = ndimage.gaussian_filter(image, 1.0) - ndimage.gaussian_filter(image, 6.0)
    sample = high[::2, ::2]
    noise = float(1.4826 * np.median(np.abs(sample - np.median(sample)))) or 1.0
    return high, noise


def snap_to_star(high: np.ndarray, noise: float, x_px: float, y_px: float, radius_px: float = 12.0,
                 min_snr: float = 5.0) -> tuple[float, float, float] | None:
    """The centroid of the brightest point source within a radius of a click, or None if there is none.

    Args:
        high (np.ndarray): Image from :func:`star_image`.
        noise (float): Its noise.
        x_px (float): Click, column [px].
        y_px (float): Click, row [px].
        radius_px (float): Search radius [px].
        min_snr (float): Least peak over noise.

    Returns:
        tuple[float, float, float] | None: Column, row [px] and peak signal-to-noise ratio.
    """
    rows, cols = high.shape
    r = int(np.ceil(radius_px))
    r0, r1 = max(0, int(round(y_px)) - r), min(rows, int(round(y_px)) + r + 1)
    c0, c1 = max(0, int(round(x_px)) - r), min(cols, int(round(x_px)) + r + 1)
    if r0 >= r1 or c0 >= c1:
        return None
    yy, xx = np.mgrid[r0:r1, c0:c1]
    window = np.where((xx - x_px) ** 2 + (yy - y_px) ** 2 <= radius_px**2, high[r0:r1, c0:c1], -np.inf)
    peak = np.unravel_index(int(np.argmax(window)), window.shape)
    if window[peak] < min_snr * noise:
        return None
    py, px = peak[0] + r0, peak[1] + c0
    w0, w1 = max(0, py - 3), min(rows, py + 4)
    v0, v1 = max(0, px - 3), min(cols, px + 4)
    weight = np.clip(high[w0:w1, v0:v1], 0.0, None)
    wy, wx = np.mgrid[w0:w1, v0:v1]
    total = weight.sum()
    return float((weight * wx).sum() / total), float((weight * wy).sum() / total), float(high[py, px] / noise)


def add_catalogue_stars(result: CalibrationResult, high: np.ndarray, noise: float, labels: list[str],
                        az_deg: np.ndarray, alt_deg: np.ndarray, vmag: np.ndarray, max_vmag: float = 4.5,
                        min_alt_deg: float = 3.0, mask: np.ndarray | None = None, min_snr: float = 6.0,
                        rounds: int = 3) -> CalibrationResult:
    """Find further catalogue stars where the fit puts them, and fit again with them.

    For each star brighter than ``max_vmag`` and above ``min_alt_deg`` that the model places inside the image (and
    outside the mask), the brightest point source within a small radius (3 x RMS, between 3 and 6 px) is taken as
    the star. Stars whose search areas overlap are skipped (ambiguous). The fit is repeated with outlier rejection,
    for a few rounds. A round is kept only if the fit does not get worse (median residual up by less than half and
    below 2 px), so wrong matches cannot drag the fit away; otherwise the previous fit is returned.

    Args:
        result (CalibrationResult): Fit from the picked points.
        high (np.ndarray): Image from :func:`star_image`.
        noise (float): Its noise.
        labels (list[str]): Star names.
        az_deg (np.ndarray): Their apparent azimuths [deg].
        alt_deg (np.ndarray): Their apparent altitudes [deg].
        vmag (np.ndarray): Their magnitudes.
        max_vmag (float): Faintest star tried.
        min_alt_deg (float): Lowest star tried [deg].
        mask (np.ndarray | None): Pixels where no star is looked for (True), e.g. a burned-in grid or the ground.
        min_snr (float): Least peak signal-to-noise ratio of a star.
        rounds (int): Rounds of finding stars and fitting.

    Returns:
        CalibrationResult: The new fit; its points are the picked ones and those found.
    """
    picked = [p for p in result.points if p.source == "picked"] + [p for p, _ in result.rejected
                                                                    if p.source == "picked"]
    current = result
    for _ in range(rounds):
        model = current.model
        candidates = np.flatnonzero((vmag <= max_vmag) & (alt_deg >= min_alt_deg))
        px, py = model.pixel(az_deg[candidates], alt_deg[candidates])
        radius = float(np.clip(3.0 * current.rms_px, 3.0, 6.0))
        inside = (px >= radius) & (px < model.width_px - radius) & (py >= radius) & (py < model.height_px - radius)
        candidates, px, py = candidates[inside], px[inside], py[inside]
        taken = {p.label for p in picked}
        found = []
        for i, (cx, cy) in enumerate(zip(px, py)):
            if labels[candidates[i]] in taken:
                continue
            if mask is not None and mask[int(cy), int(cx)]:
                continue
            others = np.hypot(px - cx, py - cy)
            if np.sum(others < 2.0 * radius) > 1:
                continue
            hit = snap_to_star(high, noise, cx, cy, radius, min_snr)
            if hit is not None:
                j = candidates[i]
                found.append(ReferencePoint(labels[j], hit[0], hit[1], float(az_deg[j]), float(alt_deg[j]),
                                            "catalogue", float(vmag[j])))
        trial = fit_with_rejection(picked + found, model.width_px, model.height_px, model)
        before, after = np.median(current.residuals_px), np.median(trial.residuals_px)
        if after > max(2.0, 1.5 * before) or len(trial.points) <= len(current.points):
            break
        current = trial
    return current


@dataclass(frozen=True)
class Verdict:
    """Whether a step worked, and what to do if not.

    Attributes:
        status (str): "ok" (use it), "check" (usable, but look at the warnings) or "failed".
        summary (str): One line on the result.
        actions (tuple[str, ...]): What the person should do, most important first.
    """

    status: str
    summary: str
    actions: tuple[str, ...] = ()

    def report(self) -> str:
        head = {"ok": "OK", "check": "CHECK", "failed": "FAILED"}[self.status]
        lines = [f"[{head}] {self.summary}"]
        lines += [f"  -> {action}" for action in self.actions]
        return "\n".join(lines)


def assess_calibration(result: CalibrationResult, region_px: np.ndarray | None = None,
                       suggestions: list[str] | None = None) -> Verdict:
    """Judge a calibration and say what to do.

    Args:
        result (CalibrationResult): The fit.
        region_px (np.ndarray | None): Pixels (n, 2) where the fireball is, to check that the stars surround it.
        suggestions (list[str] | None): Names of bright stars near the fireball, to suggest picking.

    Returns:
        Verdict: The judgement.
    """
    scale_arcmin = 60.0 * result.model.scale_deg_per_px()
    rms = result.rms_px
    summary = (f"{len(result.points)} stars, RMS {rms:.2f} px ({rms * scale_arcmin:.1f} arcmin); "
               f"parameters fitted: {', '.join(result.parameters)}")
    actions = []
    status = "ok"
    bad_picks = [(p, r) for p, r in result.rejected if p.source == "picked"]
    for point, residual in bad_picks:
        status = "check"
        actions.append(f"'{point.label}' is {residual:.0f} px from where the fit puts it: probably the wrong star or a "
                       f"misclick. Re-pick it, or remove it from the stars file.")
    if len(result.points) < 6:
        status = "check" if status == "ok" else status
        actions.append(f"Only {len(result.points)} stars: pick a few more, spread over the image (corners and "
                       f"edges matter most for the lens distortion).")
    if rms > 3.0:
        status = "failed"
        actions.insert(0, "The fit is poor (RMS above 3 px). Check the picked stars' names; if the image is "
                          "distorted at the edges, pick stars there too.")
    if region_px is not None and len(region_px) and len(result.points) >= 3:
        xy = np.array([(p.x_px, p.y_px) for p in result.points])
        centre = xy.mean(axis=0)
        reach = np.max(np.hypot(*(xy - centre).T))
        distance = np.hypot(*(np.asarray(region_px, dtype=float) - centre).T)
        nearest = np.min(np.hypot(xy[:, None, 0] - region_px[None, :, 0], xy[:, None, 1] - region_px[None, :, 1]),
                         axis=0)
        if np.any(distance > reach) or np.median(nearest) > 0.25 * np.hypot(result.model.width_px,
                                                                              result.model.height_px):
            status = "check" if status == "ok" else status
            hint = f" Stars near it: {', '.join(suggestions)}." if suggestions else ""
            actions.append("The fireball lies outside the area the stars cover, so its directions are extrapolated. "
                           "Pick stars close to the fireball's track if any are visible." + hint)
    return Verdict(status, summary, tuple(actions))


def offsets_from_trajectory(site_lat_deg: float, site_lon_deg: float, site_h_m: float, az_deg, alt_deg,
                            begin_llh: tuple[float, float, float], end_llh: tuple[float, float, float]):
    """How far observed directions are from a reference trajectory, seen from the site.

    Args:
        site_lat_deg (float): Site latitude [deg].
        site_lon_deg (float): Site longitude [deg].
        site_h_m (float): Site height [m].
        az_deg: Observed azimuths [deg].
        alt_deg: Observed altitudes [deg].
        begin_llh (tuple[float, float, float]): A point of the reference trajectory (lat, lon [deg], h [m]).
        end_llh (tuple[float, float, float]): Another point of it.

    Returns:
        tuple[np.ndarray, np.ndarray, np.ndarray]: Angle of each direction from the plane through the site and the
        trajectory [deg] (positive on one side); height of the trajectory point closest to each line of sight
        [m]; distance between the two there [m].
    """
    site = lla_to_ecef(site_lat_deg, site_lon_deg, site_h_m)
    p1, p2 = lla_to_ecef(*begin_llh), lla_to_ecef(*end_llh)
    normal = np.cross(p1 - site, p2 - site)
    normal /= np.linalg.norm(normal)
    e = _enu(np.radians(az_deg), np.radians(alt_deg)).reshape(-1, 3)
    u = np.array([enu_to_ecef_vector(*v, site_lat_deg, site_lon_deg) for v in e])
    offset = np.degrees(np.arcsin(np.clip(u @ normal, -1.0, 1.0)))
    d = (p2 - p1) / np.linalg.norm(p2 - p1)
    heights, misses = [], []
    from .geodesy import ecef_to_lla
    for ray in u:
        w0 = site - p1
        a, b, c = ray @ ray, ray @ d, d @ d
        dd, ee = ray @ w0, d @ w0
        denom = a * c - b * b
        t = (b * ee - c * dd) / denom
        s = (a * ee - b * dd) / denom
        on_ray, on_line = site + t * ray, p1 + s * d
        heights.append(ecef_to_lla(*on_line)[2])
        misses.append(float(np.linalg.norm(on_ray - on_line)))
    return offset, np.array(heights), np.array(misses)
