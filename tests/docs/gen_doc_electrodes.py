#!/usr/bin/env python3
"""Write the 10-10 electrode-position figure of doc_placement_plantus_pipeline.md.

Draws the positions of the SimNIBS cap EEG10-10_UI_Jurak_2007 (MNI space), the
cap placement.plantus.avoid_electrodes reads by default. SimNIBS built its 76
positions on the MNI template skin with the "UI" 10-10 procedure of Jurcak,
Tsuzuki & Dan (2007), NeuroImage 34(4):1600-1611,
https://doi.org/10.1016/j.neuroimage.2006.09.024; the fiducials come from
Cutini et al. (2011). charm warps the same cap to each subject's scalp
(m2m_sub-XXX/eeg_positions/).

Left panel: top view, nose up (azimuthal projection about the head's vertical
axis; the solid circle is the 7/8 ring, the dashed circle the 9/10 ring, which
lies lower on the head). Right panel: right side of the head (positions with
x > 5 mm and the midline), with the zone of radius RADIUS_MM around each
example position. The example set (EXAMPLE) is the temporal list given in
config_default.yaml.

Needs numpy and matplotlib. The cap files ship with SimNIBS
(simnibs/resources/ElectrodeCaps_MNI) and are not part of PRESTUS.

Usage (from the PRESTUS root):
    python tests/docs/gen_doc_electrodes.py <simnibs>/resources/ElectrodeCaps_MNI
Writes doc/assets/figures/fig_EEG-10-10-positions_diagram.svg.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, Ellipse, Polygon  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "doc" / "assets" / "figures" / "fig_EEG-10-10-positions_diagram.svg"
CAP = "EEG10-10_UI_Jurak_2007.csv"
EXAMPLE = {"F7", "FT7", "T7", "FT9", "T9", "F8", "FT8", "T8", "FT10", "T10"}
RADIUS_MM = 15.0  # placement.plantus.avoid_electrodes_radius_mm default
FIDUCIALS = {"Nz", "Iz", "LPA", "RPA"}

RED = "#c62828"
GREY = "#7a7a7a"
INK = "#222222"

plt.rcParams.update({
    "svg.fonttype": "none",          # text stays text
    "svg.hashsalt": "prestus-docs",  # stable ids between runs
    "font.family": "sans-serif",
    "font.sans-serif": ["Roboto", "Helvetica Neue", "Arial", "DejaVu Sans"],
})


def read_cap(path: Path) -> dict[str, np.ndarray]:
    """{name: xyz} from a SimNIBS cap file ('Type,x,y,z,Name' rows)."""
    pts = {}
    for line in path.read_text().splitlines():
        row = [c.strip() for c in line.split(",")]
        if len(row) >= 5 and row[-1]:
            try:
                pts[row[-1]] = np.array([float(v) for v in row[1:4]])
            except ValueError:
                continue
    return pts


def top_view(ax, P):
    names = [k for k in P if k not in FIDUCIALS and k != "reference"]
    X = np.array([P[k] for k in names])
    # centre: sphere fit, lowered to the height of the 7/8 ring
    A = np.c_[2 * X, np.ones(len(X))]
    c = np.linalg.lstsq(A, (X ** 2).sum(1), rcond=None)[0][:3]
    ring78 = ["Fpz", "Fp1", "Fp2", "AF7", "AF8", "F7", "F8", "FT7", "FT8", "T7", "T8",
              "TP7", "TP8", "P7", "P8", "PO7", "PO8", "O1", "O2", "Oz"]
    c[2] = np.mean([P[k][2] for k in ring78])

    def angles(p):
        v = p - c
        return np.arccos(np.clip(v[2] / np.linalg.norm(v), -1, 1)), np.arctan2(v[1], v[0])

    theta_ring = np.mean([angles(P[k])[0] for k in ring78])

    def xy(p):
        theta, phi = angles(p)
        r = theta / theta_ring
        return r * np.cos(phi), r * np.sin(phi)

    ax.add_patch(Circle((0, 0), 1.0, fill=False, lw=1.4, color=INK))
    ax.add_patch(Polygon([[-0.09, 0.995], [0, 1.11], [0.09, 0.995]], closed=False,
                         fill=False, lw=1.4, color=INK))
    for s in (-1, 1):
        ax.add_patch(Ellipse((s * 1.035, -0.17), 0.07, 0.25, fill=False, lw=1.4, color=INK))
    r910 = np.mean([np.hypot(*xy(P[k])) for k in ["F9", "F10", "T9", "T10", "P9", "P10"]])
    ax.add_patch(Circle((0, 0), r910, fill=False, lw=0.8, ls=(0, (4, 4)), color=GREY))
    for k in names:
        x, y = xy(P[k])
        hit = k in EXAMPLE
        ax.plot(x, y, "o", ms=6.5 if hit else 4, color=RED if hit else GREY, zorder=3)
        offset = (0, -10) if k == "Fpz" else (0, 4.5)  # clear of the nose
        ax.annotate(k, (x, y), xytext=offset, textcoords="offset points", ha="center",
                    fontsize=9 if hit else 7.5, color=RED if hit else INK,
                    fontweight="bold" if hit else "normal", zorder=4)
    ax.text(0, 1.14, "nose", ha="center", va="bottom", fontsize=9, color=INK)
    ax.text(-1.08, -0.17, "left", ha="right", va="center", fontsize=9, color=INK)
    ax.text(1.08, -0.17, "right", ha="left", va="center", fontsize=9, color=INK)
    ax.set_xlim(-1.42, 1.42)
    ax.set_ylim(-1.32, 1.28)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("Top view (nose up)", fontsize=11, color=INK)


def side_view(ax, P):
    mid = ["Nz", "Fpz", "AFz", "Fz", "FCz", "Cz", "CPz", "Pz", "POz", "Oz", "Iz"]
    ring8 = ["Fpz", "Fp2", "AF8", "F8", "FT8", "T8", "TP8", "P8", "PO8", "O2", "Oz"]
    ring10 = ["Nz", "F10", "FT10", "T10", "TP10", "P10", "PO10", "Iz"]

    def yz(names):
        return np.array([[P[k][1], P[k][2]] for k in names])

    m = yz(mid)
    ax.plot(m[:, 0], m[:, 1], "-", lw=1.4, color=INK, zorder=1)
    # ring labels below the line, between the 3rd and 4th positions from the back
    for ring, label in ((ring8, "8 ring"), (ring10, "10 ring")):
        r = yz(ring)
        ax.plot(r[:, 0], r[:, 1], "--", lw=0.8, color=GREY, zorder=1)
        y, z = (r[-3] + r[-4]) / 2
        ax.text(y, z - 6, label, fontsize=8.5, color=GREY, ha="center", va="top")

    rpa = P["RPA"]
    ax.add_patch(Ellipse((rpa[1] - 21, rpa[2] + 8), 30, 62, fill=True, fc="#eee4d6",
                         ec=INK, lw=1.1, zorder=0))
    ax.text(rpa[1] - 21, rpa[2] + 22, "ear", ha="center", fontsize=8.5, color=INK)
    for k, text, offset, ha in (("RPA", "RPA", (8, -16), "left"),
                                ("Nz", "Nz (nasion)", (6, -16), "left"),
                                ("Iz", "Iz (inion)", (-6, -16), "right")):
        ax.plot(P[k][1], P[k][2], "s", ms=4.5, color=INK, zorder=3)
        ax.annotate(text, (P[k][1], P[k][2]), xytext=offset, textcoords="offset points",
                    fontsize=8.5, color=INK, ha=ha)

    for k in [k for k in P if P[k][0] > 5 and k not in FIDUCIALS and k != "reference"]:
        y, z = P[k][1], P[k][2]
        hit = k in EXAMPLE
        if hit:
            ax.add_patch(Circle((y, z), RADIUS_MM, fill=True, fc=RED, alpha=0.13, ec=RED,
                                lw=0.7, zorder=1))
        ax.plot(y, z, "o", ms=6.5 if hit else 4, color=RED if hit else GREY, zorder=3)
        # T10 sits on RPA's arrow: label it to the right
        offset, ha = ((6, 2), "left") if k == "T10" else ((0, 4.5), "center")
        ax.annotate(k, (y, z), xytext=offset, textcoords="offset points", ha=ha,
                    fontsize=9 if hit else 7.5, color=RED if hit else INK,
                    fontweight="bold" if hit else "normal", zorder=4)
    # midline labels outside the outline, clear of the even-numbered labels
    centre = m.mean(axis=0)
    for k in mid[1:-1]:
        y, z = P[k][1], P[k][2]
        out = np.array([y, z]) - centre
        out = 9 * out / np.linalg.norm(out)
        ax.plot(y, z, "o", ms=3.5, color=GREY, zorder=3)
        ax.annotate(k, (y, z), xytext=tuple(out), textcoords="offset points",
                    ha="left" if out[0] > 3 else "right" if out[0] < -3 else "center",
                    va="center", fontsize=8.5, color=GREY)

    d = np.linalg.norm(P["T8"] - rpa)
    ax.annotate("", xy=(P["T8"][1], P["T8"][2] - 3), xytext=(rpa[1], rpa[2] + 3),
                arrowprops=dict(arrowstyle="<->", color=RED, lw=0.9))
    ax.text(rpa[1] + 3, (rpa[2] + P["T8"][2]) / 2, f"{d:.0f} mm", color=RED,
            fontsize=8.5, va="center")
    ax.set_aspect("equal")
    ax.set_xlim(-125, 120)
    ax.set_ylim(-75, 110)
    ax.set_xlabel("back  ←  MNI y (mm)  →  front", fontsize=8.5, color=INK)
    ax.set_yticks([])
    ax.tick_params(labelsize=8)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.set_title(f"Right side (face to the right), {RADIUS_MM:g} mm zones", fontsize=11,
                 color=INK)


def main() -> int:
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    cap_dir = Path(sys.argv[1])
    P = read_cap(cap_dir / CAP)
    missing = sorted(EXAMPLE - P.keys())
    if missing or not FIDUCIALS <= P.keys():
        print(f"{cap_dir / CAP}: missing {missing or sorted(FIDUCIALS - P.keys())}")
        return 1
    fig, (ax_top, ax_side) = plt.subplots(
        1, 2, figsize=(11.5, 5.4), gridspec_kw={"width_ratios": [1.0, 1.15]})
    top_view(ax_top, P)
    side_view(ax_side, P)
    fig.tight_layout(w_pad=1.5)
    fig.savefig(OUT, format="svg", bbox_inches="tight", pad_inches=0.05,
                metadata={"Date": None, "Creator": None})
    print(f"wrote {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
