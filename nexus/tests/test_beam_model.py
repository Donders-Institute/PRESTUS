"""Geometric free-water on-axis profile (beam_model): every shipped annular device, the steering
phases by hand, the Rayleigh sum against k-Wave's O'Neil formula, and what yields no profile."""

import math

import numpy as np
import pytest

from prestus_nexus import beam_model as bm
from prestus_nexus.equipment import EquipmentLibrary
from prestus_nexus.model import ConfigModel


@pytest.fixture(scope="module")
def library(prestus_root):
    return EquipmentLibrary(prestus_root)


def _effective(schema, library, serial):
    m = ConfigModel(schema, library)
    m.set("transducer.serial", serial)
    return m.effective_transducers()[0]


def _annular_devices(schema, library):
    out = []
    for serial, dev in library.devices.items():
        if dev.type != "annular" or dev.deprecated or dev.excluded:
            continue
        tx = _effective(schema, library, serial)
        g = bm.annular_geometry(tx)
        if g is not None:
            out.append((serial, tx, g))
    return out


def _oneil(R, D, f, c, z):
    """k-Wave focusedBowlONeil, complex on-axis pressure for unit rho*c*velocity."""
    k = 2 * np.pi * f / c
    h = R - np.sqrt(R ** 2 - (D / 2) ** 2)
    B = np.sqrt((z - h) ** 2 + (D / 2) ** 2)
    return 2 / (1 - z / R) * np.sin(k * (B - z) / 2) * 1j * np.exp(-1j * k * (B + z) / 2)


def test_every_shipped_annular_device_focuses_near_its_setting(schema, library):
    devices = _annular_devices(schema, library)
    assert len(devices) >= 5                                # CTX, IS_PCD, DPX, ... entries
    for serial, tx, g in devices:
        if len(g["od"]) < 2:                                 # one ring does not steer
            z = np.arange(1.0, 2 * g["ep"], 0.5)
            a, b = (bm.geometric_profile(tx, f * g["ep"], z_ep_mm=z) for f in (0.6, 1.0))
            assert np.allclose(a["I"], b["I"]), serial
            continue
        for frac in (0.6, 0.8, 1.0):
            depth = frac * g["ep"]
            prof = bm.geometric_profile(tx, depth)
            assert prof is not None, serial
            assert np.isclose(np.max(prof["I"]), 1.0)
            assert prof["model"] == "geometric"
            # geometric steering puts the FLHM centre before the setting (pre-focal shift of
            # weakly focused bowls), never past it and not in the near field
            fc = prof["focus_ep"]
            assert math.isfinite(fc), (serial, depth)
            assert 0.3 * depth < fc < depth + 5, (serial, depth, fc)


def test_deeper_setting_moves_the_focus_deeper(schema, library):
    for serial, tx, g in _annular_devices(schema, library):
        if len(g["od"]) < 2:
            continue                                        # one ring cannot steer
        centres = [bm.geometric_profile(tx, f * g["ep"])["focus_ep"] for f in (0.5, 0.75, 1.0)]
        assert centres[0] < centres[1] < centres[2], (serial, centres)


def test_steering_phases_by_hand():
    g = {"R": 100.0, "id": [0.0, 30.0], "od": [28.0, 60.0], "ep": 92.0, "f": 500e3, "weight": None}
    depth = 60.0
    ph = bm.geometric_phases(g, depth, c=1500.0)
    k = 2 * math.pi * 500e3 / 1500.0
    for i, (a, b) in enumerate(zip(g["id"], g["od"])):
        r_mid = (a / 2 + b / 2) / 2                         # mid-radius of the ring [mm]
        ring = np.array([r_mid, -math.sqrt(100.0 ** 2 - r_mid ** 2)])   # from the centre of curvature
        aim = np.array([0.0, depth - 92.0])                 # on the axis, relative to the natural focus
        assert ph[i] == pytest.approx(k * np.linalg.norm(ring - aim) / 1000, rel=1e-12)


def test_rayleigh_sum_matches_oneil(schema, library):
    serial, tx, g = _annular_devices(schema, library)[0]
    depth = 0.8 * g["ep"]
    prof = bm.geometric_profile(tx, depth)
    z_b = (prof["z_ep"] + g["R"] - g["ep"]) * 1e-3
    ph = bm.geometric_phases(g, depth)
    p = sum((_oneil(g["R"] * 1e-3, g["od"][i] * 1e-3, g["f"], bm.C_WATER, z_b)
             - (_oneil(g["R"] * 1e-3, g["id"][i] * 1e-3, g["f"], bm.C_WATER, z_b) if g["id"][i] > 0 else 0))
            * np.exp(1j * ph[i]) for i in range(len(ph)))
    I = np.abs(p) ** 2
    far = prof["z_ep"] > 10
    assert np.max(np.abs(prof["I"][far] - I[far] / I.max())) < 1e-3


def test_unsteered_bowl_peaks_before_its_geometric_focus():
    """All rings in phase: one bowl, whose on-axis peak lies before the centre of curvature."""
    g = {"R": 64.0, "id": [0.0], "od": [64.0], "ep": 55.0, "f": 500e3, "weight": None}
    z = np.arange(1.0, 120.0, 0.25)
    I = np.abs(bm.transfer_matrix(g, z + g["R"] - g["ep"]).sum(1)) ** 2
    assert 0.7 * g["ep"] < z[np.argmax(I)] < g["ep"]


@pytest.mark.parametrize("tx", [
    {},
    {"type": "matrix", "matrix": {"curv_radius_mm": 60}, "freq_hz": 5e5},
    {"type": "annular", "freq_hz": 5e5, "annular": {"curv_radius_mm": 60, "elem_id_mm": [0],
                                                     "elem_od_mm": []}},
    {"type": "annular", "freq_hz": 5e5, "annular": {"curv_radius_mm": 60, "elem_id_mm": [0, 30],
                                                     "elem_od_mm": [28]}},
    {"type": "annular", "freq_hz": [], "annular": {"curv_radius_mm": 60, "elem_id_mm": [0],
                                                    "elem_od_mm": [40]}},
    {"type": "annular", "freq_hz": 5e5, "annular": {"curv_radius_mm": 15, "elem_id_mm": [0],
                                                     "elem_od_mm": [40]}},       # rim beyond the sphere
])
def test_no_profile_without_usable_annular_geometry(tx):
    assert bm.geometric_profile(tx, 50.0) is None


def test_no_profile_without_a_focal_depth(schema, library):
    serial, tx, _ = _annular_devices(schema, library)[0]
    for depth in (None, [], 0, -5, float("nan")):
        assert bm.geometric_profile(tx, depth) is None
