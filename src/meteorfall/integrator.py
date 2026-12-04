"""Compiled integration of one fragment (numba).

The same algorithm as ``scipy.integrate.solve_ivp(method="RK45", events=...)``
applied to :class:`~meteorfall.dynamics.FragmentDynamics`, compiled with numba:

* Dormand-Prince 5(4) with SciPy's coefficients, RMS error norm, step-size
  control (safety 0.9, factors 0.2-10) and initial step selection;
* terminal events (ground, minimum mass, breakup) detected by a sign change
  over an accepted step and located on the 4th-order dense output with
  Brent's method (``xtol = rtol = 4 eps``), as SciPy does;
* one non-terminal event, the speed dropping below the luminous speed, located
  the same way and recorded (``direction = -1``, first crossing only);
* optionally, the dense output of every step while the fragment is luminous
  (its track), for diagnostics such as the light curve.

Results agree with the SciPy path to round-off; ``FragmentDynamics`` remains
the readable reference and is used by the tests to check this module.
"""

from dataclasses import dataclass
import math
from typing import TYPE_CHECKING

import numba
import numpy as np
from scipy.integrate import RK45

from .atmosphere import AtmosphereTable
from .cases import MeteoroidProperties
from .constants import GAMMA_AIR, GM_EARTH, OMEGA_EARTH, R_AIR, WGS84_A, WGS84_F
from .dynamics import DRAG_GAMMA, DRAG_MACH
from .wind import WindProfile

if TYPE_CHECKING:
    from .dynamics import FragmentDynamics
    from .terrain import TerrainGrid

# Outcome codes returned by the compiled integrator
GROUND, ABLATED, BREAKUP, TIMEOUT, STEP_TOO_SMALL = 0, 1, 2, 3, -1
_LUMINOUS_EVENT = 4  # index of the (non-terminal) luminous-speed event in ``_event``

_C = np.ascontiguousarray(RK45.C, dtype=np.float64)
_A = np.ascontiguousarray(RK45.A, dtype=np.float64)
_B = np.ascontiguousarray(RK45.B, dtype=np.float64)
_E = np.ascontiguousarray(RK45.E, dtype=np.float64)
_P = np.ascontiguousarray(RK45.P, dtype=np.float64)
_ERROR_EXPONENT = -1.0 / (RK45.error_estimator_order + 1.0)
_SAFETY, _MIN_FACTOR, _MAX_FACTOR = 0.9, 0.2, 10.0
_EPS = float(np.finfo(float).eps)

_A_WGS = WGS84_A
_B_WGS = WGS84_A * (1.0 - WGS84_F)
_E2 = WGS84_F * (2.0 - WGS84_F)
_EP2 = (_A_WGS * _A_WGS - _B_WGS * _B_WGS) / (_B_WGS * _B_WGS)

# Indices into the parameter vector
(_H0, _DH, _Z0, _DZ, _ZTOP, _K, _SIGMA, _GROUND, _MIN_MASS, _STRENGTH, _TRIGGER,
 _TERRAIN_ON, _TLAT0, _TDLAT, _TLON0, _TDLON, _LUMINOUS, _TAPER) = range(18)  # fmt: skip
_N_PARAMS = 18
_N_EVENTS = 4  # terminal: ground, minimum mass, breakup (pressure), breakup (height trigger)


@numba.njit(cache=True)
def _geodetic_height(x, y, z):
    """Height above the WGS 84 ellipsoid (Heikkinen 1982), as :func:`geodesy.ecef_to_lla`."""
    p2 = x * x + y * y
    p = math.sqrt(p2)
    z2 = z * z
    f_ = 54.0 * _B_WGS * _B_WGS * z2
    g = p2 + (1.0 - _E2) * z2 - _E2 * (_A_WGS * _A_WGS - _B_WGS * _B_WGS)
    c = _E2 * _E2 * f_ * p2 / (g * g * g)
    s = (1.0 + c + math.sqrt(c * c + 2.0 * c)) ** (1.0 / 3.0)
    k = s + 1.0 + 1.0 / s
    pp = f_ / (3.0 * k * k * g * g)
    q = math.sqrt(1.0 + 2.0 * _E2 * _E2 * pp)
    r0 = -pp * _E2 * p / (1.0 + q) + math.sqrt(
        0.5 * _A_WGS * _A_WGS * (1.0 + 1.0 / q) - pp * (1.0 - _E2) * z2 / (q * (1.0 + q)) - 0.5 * pp * p2
    )
    t = p - _E2 * r0
    u = math.sqrt(t * t + z2)
    v = math.sqrt(t * t + (1.0 - _E2) * z2)
    return u * (1.0 - _B_WGS * _B_WGS / (_A_WGS * v))


@numba.njit(cache=True)
def _geodetic_lat_lon_height(x, y, z):
    """Latitude [deg], longitude [deg] and height [m] (Heikkinen 1982, as :func:`geodesy.ecef_to_lla`)."""
    p2 = x * x + y * y
    p = math.sqrt(p2)
    z2 = z * z
    f_ = 54.0 * _B_WGS * _B_WGS * z2
    g = p2 + (1.0 - _E2) * z2 - _E2 * (_A_WGS * _A_WGS - _B_WGS * _B_WGS)
    c = _E2 * _E2 * f_ * p2 / (g * g * g)
    s = (1.0 + c + math.sqrt(c * c + 2.0 * c)) ** (1.0 / 3.0)
    k = s + 1.0 + 1.0 / s
    pp = f_ / (3.0 * k * k * g * g)
    q = math.sqrt(1.0 + 2.0 * _E2 * _E2 * pp)
    r0 = -pp * _E2 * p / (1.0 + q) + math.sqrt(
        0.5 * _A_WGS * _A_WGS * (1.0 + 1.0 / q) - pp * (1.0 - _E2) * z2 / (q * (1.0 + q)) - 0.5 * pp * p2
    )
    t = p - _E2 * r0
    u = math.sqrt(t * t + z2)
    v = math.sqrt(t * t + (1.0 - _E2) * z2)
    z0 = _B_WGS * _B_WGS * z / (_A_WGS * v)
    height = u * (1.0 - _B_WGS * _B_WGS / (_A_WGS * v))
    return math.degrees(math.atan2(z + _EP2 * z0, p)), math.degrees(math.atan2(y, x)), height


@numba.njit(cache=True)
def _terrain_height(lat, lon, params, terrain):
    """Bilinear ground height, clamped at the grid edges (as ``terrain.terrain_height``)."""
    n_lat, n_lon = terrain.shape
    s = min(max((lat - params[_TLAT0]) / params[_TDLAT], 0.0), n_lat - 1.0)
    u = min(max((lon - params[_TLON0]) / params[_TDLON], 0.0), n_lon - 1.0)
    i = min(int(s), n_lat - 2)
    j = min(int(u), n_lon - 2)
    a = s - i
    b = u - j
    return (
        (1 - a) * (1 - b) * terrain[i, j]
        + (1 - a) * b * terrain[i, j + 1]
        + a * (1 - b) * terrain[i + 1, j]
        + a * b * terrain[i + 1, j + 1]
    )


@numba.njit(cache=True)
def _density(h, params, log_rho):
    """Log-linear interpolation in the atmosphere table (as ``AtmosphereTable.density``)."""
    s = (h - params[_H0]) / params[_DH]
    if s <= 0.0:
        i = 0
        w = s
    else:
        i = int(s)
        if i >= log_rho.shape[0] - 1:
            i = log_rho.shape[0] - 2
        w = s - i
    return math.exp(log_rho[i] + w * (log_rho[i + 1] - log_rho[i]))


_DRAG_MACH = np.array(DRAG_MACH)
_DRAG_GAMMA = np.array(DRAG_GAMMA)


@numba.njit(cache=True)
def _temperature(h, params, temperature):
    """Linear interpolation in the atmosphere table (as ``AtmosphereTable.temperature_at``)."""
    s = (h - params[_H0]) / params[_DH]
    if s <= 0.0:
        i = 0
        w = s
    else:
        i = int(s)
        if i >= temperature.shape[0] - 1:
            i = temperature.shape[0] - 2
        w = s - i
    return temperature[i] + w * (temperature[i + 1] - temperature[i])


@numba.njit(cache=True)
def _drag_factor(mach):
    """Gamma(M) / Gamma(4) (as ``dynamics.drag_factor``)."""
    if mach >= _DRAG_MACH[-1]:
        return 1.0
    return np.interp(mach, _DRAG_MACH, _DRAG_GAMMA) / _DRAG_GAMMA[-1]


@numba.njit(cache=True)
def _wind(h, params, wind):
    """Wind in ECEF axes at height h (as ``WindProfile.velocity_at``, with its taper above the top)."""
    if h < params[_Z0]:
        return 0.0, 0.0, 0.0
    if h >= params[_ZTOP]:
        above = h - params[_ZTOP]
        if above >= params[_TAPER]:
            return 0.0, 0.0, 0.0
        scale = 1.0 - above / params[_TAPER]
        n = wind.shape[0] - 1
        return wind[n, 0] * scale, wind[n, 1] * scale, wind[n, 2] * scale
    position = (h - params[_Z0]) / params[_DZ]
    i = int(position)
    w = position - i
    return (
        wind[i, 0] + w * (wind[i + 1, 0] - wind[i, 0]),
        wind[i, 1] + w * (wind[i + 1, 1] - wind[i, 1]),
        wind[i, 2] + w * (wind[i + 1, 2] - wind[i, 2]),
    )


@numba.njit(cache=True)
def _rhs(y, out, params, log_rho, temperature, wind):
    """Time derivative of [x, y, z, vx, vy, vz, m] (as ``FragmentDynamics.rhs``)."""
    x, yy, z, vx, vy, vz, m = y[0], y[1], y[2], y[3], y[4], y[5], y[6]
    r = math.sqrt(x * x + yy * yy + z * z)
    height = _geodetic_height(x, yy, z)
    rho = _density(height, params, log_rho)
    wx, wy, wz = _wind(height, params, wind)
    ux, uy, uz = vx - wx, vy - wy, vz - wz
    air_speed = math.sqrt(ux * ux + uy * uy + uz * uz)
    k = params[_K]
    cube_root_mass = math.copysign(abs(m) ** (1.0 / 3.0), m)
    mach = air_speed / math.sqrt(GAMMA_AIR * R_AIR * _temperature(height, params, temperature))
    drag = rho * k * _drag_factor(mach) * air_speed / cube_root_mass
    gravity = GM_EARTH / (r * r * r)
    omega = OMEGA_EARTH
    out[0] = vx
    out[1] = vy
    out[2] = vz
    out[3] = -drag * ux - gravity * x + 2.0 * omega * vy + omega * omega * x
    out[4] = -drag * uy - gravity * yy - 2.0 * omega * vx + omega * omega * yy
    out[5] = -drag * uz - gravity * z
    out[6] = -k * params[_SIGMA] * abs(m) ** (2.0 / 3.0) * rho * air_speed**3


@numba.njit(cache=True)
def _event(index, y, params, log_rho, wind, terrain):
    """Event functions: 0 ground, 1 minimum mass, 2 breakup by pressure, 3 breakup by height
    (as ``FragmentDynamics.events``), 4 luminous speed (as ``FragmentDynamics.luminous_event``)."""
    if index == _LUMINOUS_EVENT:
        return math.sqrt(y[3] * y[3] + y[4] * y[4] + y[5] * y[5]) - params[_LUMINOUS]
    if index == GROUND:
        if params[_TERRAIN_ON] > 0.5:
            lat, lon, height = _geodetic_lat_lon_height(y[0], y[1], y[2])
            return height - _terrain_height(lat, lon, params, terrain)
        return _geodetic_height(y[0], y[1], y[2]) - params[_GROUND]
    if index == ABLATED:
        return y[6] - params[_MIN_MASS]
    if index == 3:
        return _geodetic_height(y[0], y[1], y[2]) - params[_TRIGGER]
    height = _geodetic_height(y[0], y[1], y[2])
    wx, wy, wz = _wind(height, params, wind)
    ux, uy, uz = y[3] - wx, y[4] - wy, y[5] - wz
    return params[_STRENGTH] - _density(height, params, log_rho) * (ux * ux + uy * uy + uz * uz)


@numba.njit(cache=True)
def _rms(x):
    return math.sqrt(np.sum(x * x) / x.shape[0])


@numba.njit(cache=True)
def _dense(t, t_old, h, y_old, Q, out):
    """SciPy ``RkDenseOutput``: y_old + h * Q @ [x, x^2, x^3, x^4], x = (t - t_old) / h."""
    x = (t - t_old) / h
    p1 = x
    p2 = p1 * x
    p3 = p2 * x
    p4 = p3 * x
    for j in range(out.shape[0]):
        out[j] = y_old[j] + h * (Q[j, 0] * p1 + Q[j, 1] * p2 + Q[j, 2] * p3 + Q[j, 3] * p4)


@numba.njit(cache=True)
def _event_on_dense(index, t, t_old, h, y_old, Q, work, params, log_rho, wind, terrain):
    _dense(t, t_old, h, y_old, Q, work)
    return _event(index, work, params, log_rho, wind, terrain)


@numba.njit(cache=True)
def _brentq(index, xa, xb, t_old, h, y_old, Q, work, params, log_rho, wind, terrain):
    """Root of an event on the dense output: port of SciPy's ``brentq`` (xtol = rtol = 4 eps)."""
    xtol = 4.0 * _EPS
    rtol = 4.0 * _EPS
    xpre, xcur = xa, xb
    xblk, fblk, spre, scur = 0.0, 0.0, 0.0, 0.0
    fpre = _event_on_dense(index, xpre, t_old, h, y_old, Q, work, params, log_rho, wind, terrain)
    fcur = _event_on_dense(index, xcur, t_old, h, y_old, Q, work, params, log_rho, wind, terrain)
    if fpre == 0.0:
        return xpre
    if fcur == 0.0:
        return xcur
    for _ in range(100):
        if fpre != 0.0 and fcur != 0.0 and (fpre < 0.0) != (fcur < 0.0):
            xblk, fblk = xpre, fpre
            spre = scur = xcur - xpre
        if abs(fblk) < abs(fcur):
            xpre, xcur, xblk = xcur, xblk, xcur
            fpre, fcur, fblk = fcur, fblk, fcur
        delta = (xtol + rtol * abs(xcur)) / 2.0
        sbis = (xblk - xcur) / 2.0
        if fcur == 0.0 or abs(sbis) < delta:
            return xcur
        if abs(spre) > delta and abs(fcur) < abs(fpre):
            if xpre == xblk:
                stry = -fcur * (xcur - xpre) / (fcur - fpre)
            else:
                dpre = (fpre - fcur) / (xpre - xcur)
                dblk = (fblk - fcur) / (xblk - xcur)
                stry = -fcur * (fblk * dblk - fpre * dpre) / (dblk * dpre * (fblk - fpre))
            if 2.0 * abs(stry) < min(abs(spre), 3.0 * abs(sbis) - delta):
                spre, scur = scur, stry
            else:
                spre, scur = sbis, sbis
        else:
            spre, scur = sbis, sbis
        xpre, fpre = xcur, fcur
        if abs(scur) > delta:
            xcur += scur
        else:
            xcur += delta if sbis > 0.0 else -delta
        fcur = _event_on_dense(index, xcur, t_old, h, y_old, Q, work, params, log_rho, wind, terrain)
    return xcur


@numba.njit(cache=True)
def _dense_coefficients(K, Q):
    """SciPy ``RK45._dense_output_impl``: Q = K.T @ P."""
    for j in range(Q.shape[0]):
        for c in range(Q.shape[1]):
            acc = 0.0
            for q in range(K.shape[0]):
                acc += K[q, j] * _P[q, c]
            Q[j, c] = acc


@numba.njit(cache=True)
def _integrate(t0, y0, t_bound, rtol, atol, params, log_rho, temperature, wind, terrain, record_track):
    """Integrate until the first terminal event or ``t_bound``.

    Returns:
        (outcome, t_end, y_end, n_steps, t_luminous, y_luminous, track_t, track_h, track_y, track_q):
        the luminous-speed crossing (NaN and zeros if none before the end) and, with ``record_track``,
        the start time, length, start state and dense-output coefficients of every step taken while
        the fragment was faster than the luminous speed (empty otherwise).
    """
    n = y0.shape[0]
    n_stages = _B.shape[0]
    K = np.zeros((n_stages + 1, n))
    y = y0.copy()
    t = t0
    work = np.zeros(n)
    y_new = np.zeros(n)
    n_coefficients = _P.shape[1]

    t_luminous = np.nan
    y_luminous = np.zeros(n)
    g_luminous = _event(_LUMINOUS_EVENT, y, params, log_rho, wind, terrain)
    luminous = g_luminous > 0.0  # still to cross the luminous speed
    capacity = 64 if (record_track and luminous) else 0
    track_t = np.zeros(capacity)
    track_h = np.zeros(capacity)
    track_y = np.zeros((capacity, n))
    track_q = np.zeros((capacity, n, n_coefficients))
    n_track = 0

    _rhs(y, K[0], params, log_rho, temperature, wind)
    f = K[0].copy()

    # Initial step (SciPy select_initial_step, order = error estimator order = 4)
    interval = abs(t_bound - t0)
    scale = atol + np.abs(y) * rtol
    d0 = _rms(y / scale)
    d1 = _rms(f / scale)
    h0 = 1e-6 if (d0 < 1e-5 or d1 < 1e-5) else 0.01 * d0 / d1
    h0 = min(h0, interval)
    y1 = y + h0 * f
    f1 = np.zeros(n)
    _rhs(y1, f1, params, log_rho, temperature, wind)
    d2 = _rms((f1 - f) / scale) / h0
    if d1 <= 1e-15 and d2 <= 1e-15:
        h1 = max(1e-6, h0 * 1e-3)
    else:
        h1 = (0.01 / max(d1, d2)) ** (1.0 / 5.0)
    h_abs = min(100.0 * h0, h1, interval)

    g = np.zeros(_N_EVENTS)
    g_new = np.zeros(_N_EVENTS)
    for e in range(_N_EVENTS):
        g[e] = _event(e, y, params, log_rho, wind, terrain)
    if g[BREAKUP] <= 0.0 or g[3] <= 0.0:  # born past its strength or below its trigger height: breaks at once (#11)
        return (BREAKUP, t0, y.copy(), 0, t_luminous, y_luminous, track_t[:0].copy(), track_h[:0].copy(),
                track_y[:0].copy(), track_q[:0].copy())  # fmt: skip

    n_steps = 0
    while t < t_bound:
        min_step = 10.0 * abs(np.nextafter(t, np.inf) - t)
        if h_abs < min_step:
            h_abs = min_step
        rejected = False
        while True:
            if h_abs < min_step:
                return (STEP_TOO_SMALL, t, y, n_steps, t_luminous, y_luminous, track_t[:n_track].copy(),
                        track_h[:n_track].copy(), track_y[:n_track].copy(), track_q[:n_track].copy())  # fmt: skip
            t_new = t + h_abs
            if t_new - t_bound > 0.0:
                t_new = t_bound
            h = t_new - t
            h_abs = abs(h)

            K[0, :] = f
            for s in range(1, n_stages):
                for j in range(n):
                    acc = 0.0
                    for q in range(s):
                        acc += K[q, j] * _A[s, q]
                    work[j] = y[j] + acc * h
                _rhs(work, K[s], params, log_rho, temperature, wind)
            for j in range(n):
                acc = 0.0
                for q in range(n_stages):
                    acc += K[q, j] * _B[q]
                y_new[j] = y[j] + h * acc
            _rhs(y_new, K[n_stages], params, log_rho, temperature, wind)

            error_sum = 0.0
            for j in range(n):
                err = 0.0
                for q in range(n_stages + 1):
                    err += K[q, j] * _E[q]
                sc = atol + max(abs(y[j]), abs(y_new[j])) * rtol
                ratio = err * h / sc
                error_sum += ratio * ratio
            error_norm = math.sqrt(error_sum / n)

            if error_norm < 1.0:
                if error_norm == 0.0:
                    factor = _MAX_FACTOR
                else:
                    factor = min(_MAX_FACTOR, _SAFETY * error_norm**_ERROR_EXPONENT)
                if rejected:
                    factor = min(1.0, factor)
                h_abs *= factor
                break
            h_abs *= max(_MIN_FACTOR, _SAFETY * error_norm**_ERROR_EXPONENT)
            rejected = True

        n_steps += 1
        y_old = y
        t_old = t
        f = K[n_stages].copy()
        y = y_new.copy()
        t = t_new

        # Events: sign change over the step, earliest root wins (terminal)
        first_event = -1
        first_root = 0.0
        Q = np.zeros((n, n_coefficients))
        dense_ready = False
        if luminous and record_track:
            _dense_coefficients(K, Q)
            dense_ready = True
            if n_track == capacity:
                capacity *= 2
                track_t = _grow(track_t, capacity)
                track_h = _grow(track_h, capacity)
                track_y = _grow(track_y, capacity)
                track_q = _grow(track_q, capacity)
            track_t[n_track] = t_old
            track_h[n_track] = h
            track_y[n_track] = y_old
            track_q[n_track] = Q
            n_track += 1
        for e in range(_N_EVENTS):
            g_new[e] = _event(e, y, params, log_rho, wind, terrain)
            up = g[e] <= 0.0 and g_new[e] >= 0.0
            down = g[e] >= 0.0 and g_new[e] <= 0.0
            if down or (up and e < BREAKUP):  # breakups only as the pressure rises or the height falls (#11)
                if not dense_ready:
                    _dense_coefficients(K, Q)
                    dense_ready = True
                root = _brentq(e, t_old, t, t_old, h, y_old, Q, work, params, log_rho, wind, terrain)
                if first_event < 0 or root < first_root:
                    first_event = e
                    first_root = root
            g[e] = g_new[e]
        if luminous:
            g_luminous_new = _event(_LUMINOUS_EVENT, y, params, log_rho, wind, terrain)
            if g_luminous >= 0.0 and g_luminous_new <= 0.0:  # direction -1, as the SciPy event
                if not dense_ready:
                    _dense_coefficients(K, Q)
                    dense_ready = True
                root = _brentq(_LUMINOUS_EVENT, t_old, t, t_old, h, y_old, Q, work, params, log_rho, wind, terrain)
                if first_event < 0 or root < first_root:  # SciPy drops events after a terminal one
                    t_luminous = root
                    _dense(root, t_old, h, y_old, Q, y_luminous)
                luminous = False
            g_luminous = g_luminous_new
        if first_event >= 0:
            y_end = np.zeros(n)
            _dense(first_root, t_old, h, y_old, Q, y_end)
            outcome = BREAKUP if first_event == 3 else first_event
            return (outcome, first_root, y_end, n_steps, t_luminous, y_luminous,
                    track_t[:n_track].copy(), track_h[:n_track].copy(), track_y[:n_track].copy(),
                    track_q[:n_track].copy())  # fmt: skip
    return (TIMEOUT, t, y, n_steps, t_luminous, y_luminous, track_t[:n_track].copy(), track_h[:n_track].copy(),
            track_y[:n_track].copy(), track_q[:n_track].copy())  # fmt: skip


@numba.njit(cache=True)
def _grow(array, capacity):
    """A copy of ``array`` with room for ``capacity`` rows."""
    shape = (capacity,) + array.shape[1:]
    grown = np.zeros(shape)
    grown[: array.shape[0]] = array
    return grown


@numba.njit(cache=True)
def _heights(states):
    """Heights above the ellipsoid of the states (columns of ``states``) [m]."""
    heights = np.zeros(states.shape[1])
    for k in range(states.shape[1]):
        heights[k] = _geodetic_height(states[0, k], states[1, k], states[2, k])
    return heights


def geodetic_heights(states: np.ndarray) -> np.ndarray:
    """Heights above the WGS 84 ellipsoid of states or positions, shape (>=3, k) [m]."""
    return _heights(np.ascontiguousarray(states, dtype=np.float64))


@numba.njit(cache=True)
def _rates(states, params, log_rho, temperature, wind):
    """Time derivatives of the states (columns of ``states``, shape (7, k))."""
    rates = np.zeros_like(states)
    y = np.zeros(states.shape[0])
    out = np.zeros(states.shape[0])
    for k in range(states.shape[1]):
        for j in range(states.shape[0]):
            y[j] = states[j, k]
        _rhs(y, out, params, log_rho, temperature, wind)
        for j in range(states.shape[0]):
            rates[j, k] = out[j]
    return rates


@dataclass(frozen=True)
class CompiledFragmentModel:
    """Arrays and parameters of the compiled right-hand side for one fall.

    Attributes:
        params (np.ndarray): Scalar parameters (atmosphere and wind grids,
            K, sigma, ground height, minimum mass; strength set per call).
        log_rho (np.ndarray): Natural log of the tabulated air density.
        temperature (np.ndarray): Tabulated air temperature [K] (for the Mach number).
        wind (np.ndarray): Wind velocity on the profile grid, shape (n, 3) [m/s].
        terrain (np.ndarray): Ground heights of the terrain grid [m] (unused when
            the ground is flat).
        relative_tolerance (float): ``rtol``.
        absolute_tolerance (float): ``atol``.
        max_flight_time_s (float): Integration window of each fragment [s].
    """

    params: np.ndarray
    log_rho: np.ndarray
    temperature: np.ndarray
    wind: np.ndarray
    terrain: np.ndarray
    relative_tolerance: float
    absolute_tolerance: float
    max_flight_time_s: float

    @classmethod
    def from_dynamics(cls, dynamics: "FragmentDynamics") -> "CompiledFragmentModel":
        """The compiled model of the same equations as ``dynamics``."""
        settings = dynamics.settings
        return cls.build(
            dynamics.properties,
            dynamics.atmosphere,
            dynamics.wind,
            dynamics.ground_height_m,
            settings.relative_tolerance,
            settings.absolute_tolerance,
            settings.max_flight_time_s,
            settings.min_fragment_mass_kg,
            dynamics.terrain,
            settings.luminous_speed_m_s,
        )

    @classmethod
    def build(
        cls,
        properties: MeteoroidProperties,
        atmosphere: AtmosphereTable,
        wind: WindProfile,
        ground_height_m: float,
        relative_tolerance: float,
        absolute_tolerance: float,
        max_flight_time_s: float,
        min_fragment_mass_kg: float,
        terrain: "TerrainGrid | None" = None,
        luminous_speed_m_s: float = 3000.0,
    ) -> "CompiledFragmentModel":
        """Pack the model into arrays for the compiled integrator (flat ground without ``terrain``)."""
        altitude = np.asarray(wind.altitude_m, dtype=np.float64)
        params = np.zeros(_N_PARAMS)
        params[_LUMINOUS] = luminous_speed_m_s
        params[_H0] = atmosphere.h0
        params[_DH] = atmosphere.dh
        params[_Z0] = altitude[0]
        params[_DZ] = altitude[1] - altitude[0]
        params[_ZTOP] = altitude[-1]
        params[_TAPER] = wind.taper_m
        params[_K] = properties.shape_density_coefficient
        params[_SIGMA] = properties.ablation_coefficient
        params[_GROUND] = ground_height_m
        params[_MIN_MASS] = min_fragment_mass_kg
        heights = np.zeros((2, 2))
        if terrain is not None:
            params[_TERRAIN_ON] = 1.0
            params[_TLAT0], params[_TDLAT], params[_TLON0], params[_TDLON] = terrain.grid_parameters
            heights = terrain.height_m
        return cls(
            params=params,
            log_rho=np.ascontiguousarray(atmosphere.log_rho, dtype=np.float64),
            temperature=np.ascontiguousarray(atmosphere.temperature, dtype=np.float64),
            wind=np.ascontiguousarray(wind.velocity_ecef, dtype=np.float64),
            terrain=np.ascontiguousarray(heights, dtype=np.float64),
            relative_tolerance=relative_tolerance,
            absolute_tolerance=absolute_tolerance,
            max_flight_time_s=max_flight_time_s,
        )

    def integrate(
        self,
        time_s: float,
        state: np.ndarray,
        strength_pa: float,
        drag_factor: float = 1.0,
        trigger_height_m: float = -math.inf,
        record_track: bool = False,
        mass_loss_coefficient: float | None = None,
    ) -> "Integration":
        """Integrate one fragment until its first terminal event.

        Args:
            time_s (float): Start time [s].
            state (np.ndarray): Start state [x, y, z, vx, vy, vz, m], ECEF.
            strength_pa (float): Breakup dynamic pressure of the fragment [Pa].
            drag_factor (float): Factor on K for this fragment (shape).
            trigger_height_m (float): Height below which the fragment breaks up
                whatever its dynamic pressure [m] (-inf: no height trigger).
            record_track (bool): Keep the dense output of the steps taken while
                the fragment is faster than the luminous speed.
            mass_loss_coefficient (float | None): sigma + eta of this fragment
                [s^2/m^2]; None for the meteoroid's sigma.

        Returns:
            Integration: Outcome, end, luminous-speed crossing and track.
        """
        params = self.params.copy()
        params[_STRENGTH] = strength_pa
        params[_K] *= drag_factor
        params[_TRIGGER] = trigger_height_m
        if mass_loss_coefficient is not None:
            params[_SIGMA] = mass_loss_coefficient
        outcome, t_end, y_end, n_steps, t_luminous, y_luminous, *track = _integrate(
            float(time_s),
            np.ascontiguousarray(state, dtype=np.float64),
            float(time_s) + self.max_flight_time_s,
            self.relative_tolerance,
            self.absolute_tolerance,
            params,
            self.log_rho,
            self.temperature,
            self.wind,
            self.terrain,
            record_track,
        )
        crossed = not math.isnan(t_luminous)
        return Integration(
            outcome=int(outcome),
            end_time_s=float(t_end),
            end_state=y_end,
            n_steps=int(n_steps),
            luminous_end_time_s=float(t_luminous),
            luminous_end_state=y_luminous if crossed else None,
            track=Track(*track) if record_track and len(track[0]) else None,
        )

    @property
    def ablation_coefficient(self) -> float:
        """The meteoroid's sigma [s^2/m^2]."""
        return float(self.params[_SIGMA])

    def drag_accelerations(self, states: np.ndarray, drag_factor: float = 1.0) -> np.ndarray:
        """Acceleration by the air alone, shape (3, k) [m/s^2]: the rates without gravity, Coriolis and centrifugal
        terms. Its work is what the meteor radiates (Ceplecha & ReVelle 2005); gravity's is not (issue #10)."""
        states = np.ascontiguousarray(states, dtype=np.float64)
        x, y, z, vx, vy, vz = states[:6]
        gravity = GM_EARTH / np.sqrt(x * x + y * y + z * z) ** 3
        other = np.array([
            -gravity * x + 2.0 * OMEGA_EARTH * vy + OMEGA_EARTH**2 * x,
            -gravity * y - 2.0 * OMEGA_EARTH * vx + OMEGA_EARTH**2 * y,
            -gravity * z,
        ])  # as in _rhs
        return self.rates(states, drag_factor)[3:6] - other

    def rates(
        self, states: np.ndarray, drag_factor: float = 1.0, mass_loss_coefficient: float | None = None
    ) -> np.ndarray:
        """Time derivatives of states, shape (7, k), for a fragment with a factor on K and its own sigma + eta
        [s^2/m^2] (None: the meteoroid's sigma)."""
        params = self.params.copy()
        params[_K] *= drag_factor
        if mass_loss_coefficient is not None:
            params[_SIGMA] = mass_loss_coefficient
        states = np.ascontiguousarray(states, dtype=np.float64)
        return _rates(states, params, self.log_rho, self.temperature, self.wind)


@dataclass(frozen=True)
class Track:
    """Dense output of the solver steps of one fragment while it was faster than the luminous speed.

    Each step is SciPy's 4th-order RK45 interpolant: y(t) = y0 + h * Q @ [x, x^2, x^3, x^4], x = (t - t0) / h.

    Attributes:
        step_start_s (np.ndarray): Start time of each step, t0 [s], shape (n,).
        step_length_s (np.ndarray): Length of each step, h [s], shape (n,).
        step_state (np.ndarray): State at the start of each step, y0, shape (n, 7).
        coefficients (np.ndarray): Interpolation coefficients Q, shape (n, 7, 4).
    """

    step_start_s: np.ndarray
    step_length_s: np.ndarray
    step_state: np.ndarray
    coefficients: np.ndarray

    @property
    def end_s(self) -> float:
        """End time of the last step [s] (may extend past the fragment's end)."""
        return float(self.step_start_s[-1] + self.step_length_s[-1])

    def states(self, times: np.ndarray) -> np.ndarray:
        """States at the given times, shape (7, k); times within the track."""
        times = np.asarray(times, dtype=float)
        step = np.clip(np.searchsorted(self.step_start_s, times, side="right") - 1, 0, len(self.step_start_s) - 1)
        h = self.step_length_s[step]
        x = (times - self.step_start_s[step]) / h
        powers = np.stack([x, x * x, x**3, x**4], axis=-1)  # (k, 4)
        increments = np.einsum("kjc,kc->kj", self.coefficients[step], powers)
        return (self.step_state[step] + h[:, None] * increments).T


@dataclass(frozen=True)
class Integration:
    """Result of one fragment integration.

    Attributes:
        outcome (int): GROUND, ABLATED, BREAKUP, TIMEOUT or STEP_TOO_SMALL.
        end_time_s (float): End time [s].
        end_state (np.ndarray): End state, ECEF.
        n_steps (int): Accepted solver steps.
        luminous_end_time_s (float): When the speed dropped below the luminous
            speed [s]; NaN if it did not before the end.
        luminous_end_state (np.ndarray | None): State then.
        track (Track | None): Dense output while luminous, when recorded.
    """

    outcome: int
    end_time_s: float
    end_state: np.ndarray
    n_steps: int
    luminous_end_time_s: float = math.nan
    luminous_end_state: np.ndarray | None = None
    track: Track | None = None
