"""Live-view data frames (simulation.live_view), drawn in the Nexus theme.

A data frame is a 2D plane of the field written by live_view.m ('data'), run_jwave_sim.py,
or bb_progress.py: <name>.f32 (little-endian float32) and <name>.json describing it
(quantity, units, label, spacing_mm, shape, order 'F' or 'C', min, max, markers as 0-based
plane indices, data: the .f32 file name, optional transducer: aperture_mm, inner_mm, roc_mm
from live_view('transducer')). The plane's first axis is drawn across, its second (the beam
axis in PRESTUS grids) downwards, in mm. With a transducer geometry, the transducer is drawn
as its bowl in the plane (transducer_outline): apex at markers.trans, facing markers.focus;
without one, as a marker. Beside a temperature field, the peak
temperature over the run (progress.RunProgress.temperature: the hottest voxel of the grid,
not split by tissue) is drawn as a curve.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from PyQt6.QtGui import QPalette
from PyQt6.QtWidgets import QVBoxLayout, QWidget

from . import style
from .mpl_theme import ThemedCanvas

MARKERS = {"trans": ("^", "transducer"), "focus": ("x", "focus")}
MIN_SPAN = {"temperature": 0.1}      # colour scale of a near-uniform field (°C): no offset notation


def transducer_outline(apex, focus, geom: dict) -> list[np.ndarray]:
    """The transducer's cut through the plane, simplified to the bowl's arc (or a flat
    face): [(n, 2) mm points], two pieces when the bowl has a central hole. apex: the bowl
    apex [mm]; focus: a point on the beam axis [mm] (None: the axis points down the plane);
    geom: aperture_mm, inner_mm (0: none), roc_mm (0: flat). [] when the aperture is unknown.
    An axis that leaves the plane is drawn as projected onto it."""
    try:
        d = float(geom.get("aperture_mm") or 0)
        inner = float(geom.get("inner_mm") or 0)
        r = float(geom.get("roc_mm") or 0)
    except (TypeError, ValueError, AttributeError):
        return []
    if not d > 0:
        return []
    a = np.asarray(apex, dtype=float)
    u = np.asarray(focus, dtype=float) - a if focus is not None else np.array([0.0, 1.0])
    if not np.linalg.norm(u) > 0:
        u = np.array([0.0, 1.0])
    u = u / np.linalg.norm(u)
    v = np.array([-u[1], u[0]])
    pieces = []
    if r > 0 and d / 2 <= r:                             # a spherical cap: the arc in the plane
        c = a + r * u
        t_out, t_in = np.arcsin(d / 2 / r), np.arcsin(min(inner, d) / 2 / r)
        for lo, hi in ((t_in, t_out), (-t_out, -t_in)) if t_in > 0 else ((-t_out, t_out),):
            t = np.linspace(lo, hi, 61)                   # odd: the apex is a point
            pieces.append(c - r * (np.cos(t)[:, None] * u + np.sin(t)[:, None] * v))
    else:                                                # flat face through the apex
        for lo, hi in ((inner / 2, d / 2), (-d / 2, -inner / 2)) if inner > 0 else ((-d / 2, d / 2),):
            pieces.append(a + np.linspace(lo, hi, 3)[:, None] * v)
    return pieces


def load_frame(json_path: str) -> tuple[dict, np.ndarray] | None:
    """(description, plane) of a data frame; None while it is incomplete or unreadable."""
    try:
        meta = json.loads(Path(json_path).read_text(encoding="utf-8"))
        raw = Path(json_path).with_name(str(meta["data"]))
        shape = tuple(int(n) for n in meta["shape"])
        data = np.fromfile(raw, dtype="<f4")
        if data.size != int(np.prod(shape)):
            return None                         # replaced while reading: the next one will do
        return meta, data.reshape(shape, order="F" if meta.get("order") == "F" else "C")
    except (OSError, ValueError, KeyError, TypeError):
        return None


class FieldCanvas(QWidget):
    """One data frame (and, for temperature, the peak temperature over time)."""

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        v = QVBoxLayout(self)
        v.setContentsMargins(0, 0, 0, 0)
        self.figure = Figure(figsize=(6, 6), layout="constrained")
        self.canvas = ThemedCanvas(self.figure, export_name="live_view")
        v.addWidget(self.canvas)

    def draw_frame(self, meta: dict, plane: np.ndarray, curve: list | None = None) -> None:
        fig = self.figure
        fig.clear()
        # the page's own background (Qt's window colour, as around the tab), not a theme role:
        # mpl_theme leaves it alone (role False)
        fig.set_facecolor(self.palette().color(QPalette.ColorRole.Window).name())
        fig.patch._nexus_bg = False
        has_curve = bool(curve) and meta.get("quantity") == "temperature"
        if has_curve:                                   # the field keeps the full height; the
            gs = fig.add_gridspec(1, 2, width_ratios=[3, 2], wspace=0.15)   # curve sits beside it
            ax, axc = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
            axc.set_facecolor(style.active()["surface"])
            axc.set_box_aspect(0.75)
            axc.set_anchor("C")
        else:
            ax, axc = fig.add_subplot(111), None
        dx, dz = (list(meta.get("spacing_mm") or [1.0, 1.0]) + [1.0, 1.0])[:2]
        nx, nz = plane.shape[0], plane.shape[1] if plane.ndim > 1 else 1
        img = np.atleast_2d(plane).T                     # 2nd axis downwards
        vmin, vmax = float(np.nanmin(img)), float(np.nanmax(img))
        clim = meta.get("clim")
        if isinstance(clim, (list, tuple)) and len(clim) == 2 and clim[0] < clim[1]:
            vmin, vmax = float(clim[0]), float(clim[1])   # fixed scale: frames comparable over time
        span = MIN_SPAN.get(meta.get("quantity"), 0.0)
        if vmax - vmin < span:                            # near-uniform (the start of heating)
            vmax = vmin + span
        if meta.get("quantity") == "temperature":
            cmap = "inferno"
        elif vmin < 0 < vmax:                             # signed pressure: symmetric scale
            cmap, m = "RdBu_r", max(abs(vmin), abs(vmax))
            vmin, vmax = -m, m
        else:
            cmap = "viridis"
        im = ax.imshow(img, cmap=cmap, vmin=vmin, vmax=vmax, origin="upper", aspect="equal",
                       extent=(0, nx * dx, nz * dz, 0), interpolation="nearest")
        ax.set_anchor("C")
        ax.set_xlabel("mm")
        ax.set_ylabel("mm (depth)")
        units = meta.get("units") or ""
        label = f"{str(meta.get('quantity') or '').capitalize()}" + (f" [{units}]" if units else "")
        cax = ax.inset_axes([1.04, 0.0, 0.035, 1.0])    # attached to the field, whatever its size
        from matplotlib.ticker import ScalarFormatter
        cb = fig.colorbar(im, cax=cax, label=label)
        fmt = ScalarFormatter(useOffset=False)            # '37.0', not '1e-5 + 3.7e1'
        fmt.set_powerlimits((-3, 4))
        cb.formatter = fmt
        cb.update_ticks()
        markers = meta.get("markers") or {}
        mm = {k: ((p[0] + 0.5) * dx, (p[1] + 0.5) * dz) for k, p in markers.items()
              if isinstance(p, (list, tuple)) and len(p) >= 2}
        bowl = transducer_outline(mm["trans"], mm.get("focus"), meta.get("transducer") or {}) \
            if "trans" in mm else []
        from matplotlib import patheffects
        edge = [patheffects.withStroke(linewidth=6.5, foreground="#000000")]
        if bowl:
            for i, piece in enumerate(bowl):
                ax.plot(piece[:, 0], piece[:, 1], color="#ffffff", linewidth=4, solid_capstyle="butt",
                        path_effects=edge, label="transducer" if i == 0 else None)
        for key, (marker, name) in MARKERS.items():
            if key in mm and not (key == "trans" and bowl):
                line = marker == "x"                      # a line marker: white, outlined in black
                ax.plot(*mm[key], marker, color="#ffffff", markersize=9, linestyle="none", label=name,
                        markeredgecolor="#ffffff" if line else "#000000", markeredgewidth=2 if line else 1,
                        path_effects=[patheffects.withStroke(linewidth=4, foreground="#000000")] if line else None)
        ax.set_xlim(0, nx * dx)                           # the bowl may reach past the grid
        ax.set_ylim(nz * dz, 0)
        if mm:
            ax.legend(loc="lower right", fontsize=8, framealpha=0.7)
        if axc is not None:
            xs = [c[0] for c in curve]
            ys = [c[1] for c in curve]
            axc.plot(xs, ys, color="#D55E00", linewidth=1.5)
            axc.set_xlabel("simulated time [s]" if curve[-1][2] else "progress [%]")
            kind = curve[-1][3]
            axc.set_ylabel("peak [°C]" if kind == "Tmax" else "max now [°C]")
        self.canvas.draw_idle()
