"""Pure numeric helpers for the radiation section (no IO / case state).

Extracted so the shortwave/SEB compute can be tested and reused apart from
the IO/subprocess/netCDF orchestration in RadiationSection.
"""
from __future__ import annotations

import warnings

import numpy as np


def interp_makima(x: np.ndarray, y: np.ndarray, x_new: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x_new = np.asarray(x_new, dtype=float)

    if x.size < 2:
        raise ValueError("Need at least two points for interpolation")
    if np.any(np.diff(x) <= 0):
        raise ValueError("x must be strictly increasing for interpolation")

    if x.size == 2:
        # Modified Akima needs >=3 points for its slope estimates; with exactly
        # two it degenerates to linear interpolation (extrapolated on both sides).
        slope = (y[1] - y[0]) / (x[1] - x[0])
        return y[0] + slope * (x_new - x[0])

    m = np.diff(y) / np.diff(x)
    m1 = 2.0 * m[0] - m[1]
    m2 = 2.0 * m1 - m[0]
    m_end1 = 2.0 * m[-1] - m[-2]
    m_end2 = 2.0 * m_end1 - m[-1]
    m_ext = np.concatenate(([m2, m1], m, [m_end1, m_end2]))

    d = np.zeros_like(x)
    for i in range(x.size):
        w1 = abs(m_ext[i + 3] - m_ext[i + 2]) + abs(m_ext[i + 3] + m_ext[i + 2]) * 0.5
        w2 = abs(m_ext[i + 1] - m_ext[i]) + abs(m_ext[i + 1] + m_ext[i]) * 0.5
        if w1 + w2 > 0.0:
            d[i] = (w1 * m_ext[i + 1] + w2 * m_ext[i + 2]) / (w1 + w2)
        else:
            d[i] = 0.5 * (m_ext[i + 1] + m_ext[i + 2])

    idx = np.searchsorted(x, x_new, side="right") - 1
    idx = np.clip(idx, 0, x.size - 2)
    x0 = x[idx]
    x1 = x[idx + 1]
    y0 = y[idx]
    y1 = y[idx + 1]
    d0 = d[idx]
    d1 = d[idx + 1]
    h = x1 - x0
    t = (x_new - x0) / h

    t2 = t * t
    t3 = t2 * t
    h00 = 2.0 * t3 - 3.0 * t2 + 1.0
    h10 = t3 - 2.0 * t2 + t
    h01 = -2.0 * t3 + 3.0 * t2
    h11 = t3 - t2

    return h00 * y0 + h10 * h * d0 + h01 * y1 + h11 * h * d1

# Convergence of the facet radiation exchange, common to shortwave (here) and
# longwave (calclw in src/modEB.f90, rad_rtol/rad_atol): the error of the
# returned irradiance is below RAD_ATOL + RAD_RTOL*|irradiance| on every facet.
RAD_RTOL = 1.0e-3
RAD_ATOL = 0.1  # W/m^2
# most passes over which the reflection iteration must contract (calclw too)
RAD_MAX_STEPS = 16
# passes after which the iteration stops with a warning (calclw: radmaxiter)
RAD_MAX_ITER = 100


def incident_with_reflections(
    source: np.ndarray,
    vf,
    reflectivity: np.ndarray,
    rtol: float = RAD_RTOL,
    atol: float = RAD_ATOL,
    max_iter: int = RAD_MAX_ITER,
) -> np.ndarray:
    """Irradiance ``x = source + F @ (reflectivity*x)`` on grey, diffuse facets.

    ``source`` is what arrives without facet reflections (sun and sky for
    shortwave; sky and facet emission for longwave), ``F[n, m]`` the view factor
    from facet n to facet m. Solved by Jacobi iteration ``x <- source + M x``
    with ``M = F diag(reflectivity)``. With ``rho_p = max_n (M^p 1)_n < 1`` for
    the smallest ``p <= RAD_MAX_STEPS``, the error after a pass is at most
    ``rho_p/(1-rho_p)`` times the largest change over the last ``p`` passes;
    ``p = 1`` except where a facet without sky sees only perfect reflectors.
    Iteration stops when that bound is below ``atol + rtol*|x|`` on every
    facet, the criterion shared with calclw in src/modEB.f90. Raises
    ``RuntimeError`` when the reflections do not decay within ``RAD_MAX_STEPS``
    passes (``rho_p >= 1``, e.g. mirrors that see only each other). If the
    criterion is not met in ``max_iter`` passes, the last iterate is returned
    with a warning giving the remaining error bound and the facet where the
    change is largest.
    """
    source = np.asarray(source, dtype=float)
    reflectivity = np.asarray(reflectivity, dtype=float)
    if source.shape != reflectivity.shape:
        raise ValueError("source and reflectivity must have matching shapes")
    if rtol < 0.0 or atol < 0.0 or (rtol == 0.0 and atol == 0.0):
        raise ValueError("rtol and atol must be >= 0 and not both zero")
    if max_iter <= 0:
        raise ValueError("max_iter must be > 0")
    if source.size == 0:
        return source.copy()

    def reflect(w: np.ndarray) -> np.ndarray:
        return np.asarray(vf @ (reflectivity * w)).ravel()

    w = np.ones_like(reflectivity)
    for steps in range(1, RAD_MAX_STEPS + 1):
        w = reflect(w)
        rho = float(np.max(w))
        if rho < 1.0:
            break
    else:
        raise RuntimeError(
            f"Facet reflections do not decay (facet {int(np.argmax(w))} keeps a "
            f"fraction {rho:.5f} after {RAD_MAX_STEPS} reflections): perfect "
            "reflectors that see no sky or absorbers"
        )

    x = source
    x_check = x
    bound = np.inf
    worst = 0
    for it in range(1, max_iter + 1):
        x = source + reflect(x)
        if it % steps:
            continue
        diff = np.abs(x - x_check)
        worst = int(np.argmax(diff))
        x_check = x
        bound = rho / (1.0 - rho) * float(diff[worst])
        if bound <= atol + rtol * float(np.min(np.abs(x))):
            return x
    warnings.warn(
        f"Facet reflections not converged after {max_iter} iterations: error bound "
        f"{bound:.3g} W/m^2 (criterion {atol:g} W/m^2 + {rtol:g} relative), largest "
        f"change on facet {worst}",
        RuntimeWarning,
        stacklevel=2,
    )
    return x


def incident_shortwave(
    sdir: np.ndarray,
    dsky: float,
    vf,
    svf: np.ndarray,
    albedo: np.ndarray,
    rtol: float = RAD_RTOL,
    atol: float = RAD_ATOL,
    max_iter: int = RAD_MAX_ITER,
) -> np.ndarray:
    """Incident shortwave K_down on facets, including all facet reflections:
    ``K_down = sdir + dsky*svf + F @ (albedo*K_down)``; see
    :func:`incident_with_reflections`."""
    sdir = np.asarray(sdir, dtype=float)
    svf = np.asarray(svf, dtype=float)
    albedo = np.asarray(albedo, dtype=float)
    if sdir.shape != svf.shape or sdir.shape != albedo.shape:
        raise ValueError("sdir, svf, and albedo must have matching shapes")
    return incident_with_reflections(
        sdir + dsky * svf, vf, albedo, rtol=rtol, atol=atol, max_iter=max_iter
    )


def net_shortwave_reflections(
    sdir: np.ndarray,
    dsky: float,
    vf,
    svf: np.ndarray,
    albedo: np.ndarray,
    rtol: float = RAD_RTOL,
    atol: float = RAD_ATOL,
    max_iter: int = RAD_MAX_ITER,
) -> np.ndarray:
    """Net (absorbed) shortwave ``(1-albedo)*K_down`` including all reflections.

    See :func:`incident_shortwave`. Every reflected bounce is followed until the
    remaining error is within ``atol + rtol*K_down``; earlier versions stopped
    once one bounce added less than 1 % and dropped the shortwave still in
    flight (uDALES #445).
    """
    albedo = np.asarray(albedo, dtype=float)
    kdown = incident_shortwave(sdir, dsky, vf, svf, albedo, rtol=rtol, atol=atol, max_iter=max_iter)
    return (1.0 - albedo) * kdown


def net_shortwave_nonscattering(
    sdir: np.ndarray, dsky: float, fss: np.ndarray, albedo: np.ndarray
) -> np.ndarray:
    """Net shortwave without reflections: ``(1 - albedo) * (sdir + dsky*fss)``."""
    return (1.0 - np.asarray(albedo)) * (np.asarray(sdir) + dsky * np.asarray(fss))
