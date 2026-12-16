"""Geometric free-water on-axis profile of an annular array, without MATLAB.

The same model as the 'geometric' entry of the Calibration page (fit_transducer_model.m with
EvaluateOnly and no prior): each ring is driven with unit gain and the phase k*d_i that steers
it to the aim point, d_i the distance from the ring's mid-radius point on the bowl to the aim
(steering_path_lengths.m); the on-axis pressure is the Rayleigh integral over each ring
(axial_transfer_matrix.m, 'rayleigh', 32-point Gauss-Legendre in the bowl radius).
Depths: z_ep from the exit plane, z_bowl = z_ep + (curv_radius - dist_geom_ep) from the apex.
"""

from __future__ import annotations

import math
from functools import lru_cache

import numpy as np

C_WATER = 1500.0        # [m/s], fit_transducer_model.m o.CWater
RHO_WATER = 994.0       # [kg/m^3], o.Rho (scales the profile only)


def _num(v) -> float | None:
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        return None
    return float(v) if math.isfinite(v) else None


def _list(v) -> list[float] | None:
    if isinstance(v, (int, float)) and not isinstance(v, bool):
        v = [v]
    if not isinstance(v, (list, tuple)) or not v:
        return None
    try:
        out = [float(x) for x in v]
    except (TypeError, ValueError):
        return None
    return out if all(math.isfinite(x) for x in out) else None


def annular_geometry(tx: dict) -> dict | None:
    """{'R', 'id', 'od', 'ep', 'f', 'weight'} [mm, Hz] of an effective annular transducer dict,
    or None when it is not a curved annular array with complete ring geometry."""
    if not isinstance(tx, dict) or tx.get("type") != "annular":
        return None
    ann = tx.get("annular") or {}
    R, f = _num(ann.get("curv_radius_mm")), _num(tx.get("freq_hz"))
    i_d, o_d = _list(ann.get("elem_id_mm")), _list(ann.get("elem_od_mm"))
    if R is None or f is None or f <= 0 or i_d is None or o_d is None or len(i_d) != len(o_d):
        return None
    if max(o_d) / 2 >= R or any(a >= b for a, b in zip(i_d, o_d)):
        return None
    ep = _num(ann.get("dist_geom_ep_mm"))
    if ep is None:                                   # exit plane at the rim (validate_annular_transducer.m)
        ep = math.sqrt(R ** 2 - (max(o_d) / 2) ** 2)
    w = _list(ann.get("elem_weight"))
    if w is not None and len(w) != len(o_d):
        w = None
    return {"R": R, "id": i_d, "od": o_d, "ep": ep, "f": f, "weight": w}


@lru_cache(maxsize=1)
def _gauss_legendre(n: int = 32) -> tuple[np.ndarray, np.ndarray]:
    x, w = np.polynomial.legendre.leggauss(n)
    return x, w


def transfer_matrix(geom: dict, z_bowl_mm: np.ndarray, c: float = C_WATER,
                    rho: float = RHO_WATER) -> np.ndarray:
    """On-axis pressure per unit drive of each ring [n_z x n_rings] (axial_transfer_matrix.m,
    'rayleigh')."""
    R = geom["R"] * 1e-3
    a = np.asarray(geom["id"]) * 1e-3 / 2
    b = np.asarray(geom["od"]) * 1e-3 / 2
    k = 2 * np.pi * geom["f"] / c
    z = np.asarray(z_bowl_mm, float).reshape(-1, 1) * 1e-3
    xi, wi = _gauss_legendre(32)
    H = np.zeros((z.shape[0], len(a)), complex)
    for i in range(len(a)):
        rho_s = 0.5 * (b[i] - a[i]) * xi + 0.5 * (b[i] + a[i])
        dw = 0.5 * (b[i] - a[i]) * wi
        z_s = R - np.sqrt(np.maximum(R ** 2 - rho_s ** 2, 0))
        r = np.sqrt(rho_s ** 2 + (z - z_s) ** 2)
        dS = 2 * np.pi * rho_s * R / np.sqrt(R ** 2 - rho_s ** 2)
        kern = (1j * k / (2 * np.pi)) * np.exp(-1j * k * r) / r * dS
        H[:, i] = rho * c * (kern @ dw)
    if geom.get("weight") is not None:
        H = H * np.asarray(geom["weight"])[None, :]
    return H


def steering_path_lengths(geom: dict, depth_ep_mm: float) -> np.ndarray:
    """Distance [m] from each ring's mid-radius point on the bowl to the aim on the axis at
    depth_ep_mm from the exit plane (steering_path_lengths.m)."""
    R = geom["R"]
    r_mid = (np.asarray(geom["id"]) / 2 + np.asarray(geom["od"]) / 2) / 2
    z_t = (depth_ep_mm - geom["ep"]) / 1000
    ex = r_mid / 1000
    ez = -np.sqrt(R ** 2 - r_mid ** 2) / 1000
    return np.sqrt(ex ** 2 + (ez - z_t) ** 2)


def geometric_phases(geom: dict, depth_ep_mm: float, c: float = C_WATER) -> np.ndarray:
    """Absolute drive phases [rad] k*d_i of the geometric steering to depth_ep_mm."""
    return 2 * np.pi * geom["f"] / c * steering_path_lengths(geom, depth_ep_mm)


def geometric_profile(tx: dict, depth_ep_mm: float, c: float = C_WATER,
                      z_ep_mm: np.ndarray | None = None) -> dict | None:
    """{'z_ep', 'I' (intensity normalised to its peak), 'focus_ep', 'model': 'geometric'} of the
    effective transducer tx steered to depth_ep_mm, or None without annular geometry or depth."""
    geom = annular_geometry(tx)
    depth = _num(depth_ep_mm)
    if geom is None or depth is None or depth <= 0 or _num(c) is None or c <= 0:
        return None
    offset = geom["R"] - geom["ep"]
    if z_ep_mm is None:
        z_ep_mm = np.arange(0.5, max(2.0 * depth, depth + 60.0, geom["ep"] + 40.0) + 1e-9, 0.25)
    z_ep = np.asarray(z_ep_mm, float)
    H = transfer_matrix(geom, z_ep + offset, c)
    p = np.abs(H @ np.exp(1j * geometric_phases(geom, depth, c)))
    I = p ** 2
    peak = float(np.nanmax(I)) if I.size else 0.0
    if not peak > 0:
        return None
    I = I / peak
    return {"z_ep": z_ep, "I": I, "focus_ep": flhm_centre(z_ep, I), "model": "geometric"}


def flhm_centre(z: np.ndarray, I: np.ndarray) -> float:
    """Centre [same unit as z] of the half-maximum interval around the peak of I, with linear
    interpolation at both crossings; nan when the profile does not fall below half on both sides."""
    z, I = np.asarray(z, float), np.asarray(I, float)
    if I.size < 3 or not np.isfinite(I).any():
        return float("nan")
    i = int(np.nanargmax(I))
    half = I[i] / 2
    lo = np.nonzero(I[:i] < half)[0]
    hi = np.nonzero(I[i:] < half)[0]
    if not lo.size or not hi.size:
        return float("nan")
    a, b = lo[-1], i + hi[0]
    za = z[a] + (half - I[a]) * (z[a + 1] - z[a]) / (I[a + 1] - I[a])
    zb = z[b - 1] + (half - I[b - 1]) * (z[b] - z[b - 1]) / (I[b] - I[b - 1])
    return float((za + zb) / 2)
