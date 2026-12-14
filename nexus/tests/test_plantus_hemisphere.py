"""placement.plantus.hemisphere in functions/neuronav/plantus_common.py: the midline plane
from the SimNIBS fiducials, the side rule, the margin, and the refusals. The head is a
synthetic one, rotated and shifted so the plane cannot lean on the image axes."""

import importlib.util

import numpy as np
import pytest

FIDS = {"Nz": [0.0, 90.0, 0.0], "Iz": [0.0, -100.0, 0.0],      # nasion, inion
        "LPA": [-75.0, -5.0, -8.0], "RPA": [75.0, -5.0, -8.0]}   # ears, subject left/right


@pytest.fixture(scope="module")
def pc(prestus_root):
    spec = importlib.util.spec_from_file_location(
        "plantus_common", prestus_root / "functions" / "neuronav" / "plantus_common.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def rotation(deg_z, deg_x):
    z, x = np.radians(deg_z), np.radians(deg_x)
    rz = np.array([[np.cos(z), -np.sin(z), 0], [np.sin(z), np.cos(z), 0], [0, 0, 1]])
    rx = np.array([[1, 0, 0], [0, np.cos(x), -np.sin(x)], [0, np.sin(x), np.cos(x)]])
    return rz @ rx


POSES = [(np.eye(3), np.zeros(3)), (rotation(35, -20), np.array([12.0, -40.0, 25.0]))]


def m2m(tmp_path, R, t):
    """An m2m folder with eeg_positions/Fiducials.csv for the posed head."""
    d = tmp_path / "m2m_sub-001"
    (d / "eeg_positions").mkdir(parents=True)
    rows = [f"Fiducial,{','.join(f'{c:.4f}' for c in R @ np.array(xyz) + t)},{name}"
            for name, xyz in FIDS.items()]
    (d / "eeg_positions" / "Fiducials.csv").write_text("\n".join(rows) + "\n")
    return str(d)


def posed(points, R, t):
    return np.asarray(points, float) @ R.T + t


# Head-frame skin points (x = right) and their signed midline distance (+ = right)
SKIN = np.array([[60, 0, 40], [-60, 0, 40], [2, 50, 60], [-2, 50, 60], [20, -60, 50], [-20, -60, 50]], float)


@pytest.mark.parametrize("value, expected", [
    ("", ""), (None, ""), ("off", ""), ("[]", ""), ("Target", "target"), ("ipsilateral", "target"),
    ("LEFT", "left"), (" right ", "right"), ("'left'", "left")])
def test_hemisphere_mode_normalises(pc, value, expected):
    assert pc.hemisphere_mode(value) == expected


@pytest.mark.parametrize("value", ["both", "contralateral", "l"])
def test_hemisphere_mode_rejects_unknown(pc, value):
    with pytest.raises(ValueError, match="placement.plantus.hemisphere"):
        pc.hemisphere_mode(value)


@pytest.mark.parametrize("R, t", POSES)
def test_midline_normal_points_right_in_any_pose(pc, tmp_path, R, t):
    origin, normal = pc.midsagittal_plane(pc.read_fiducials(m2m(tmp_path, R, t)))
    assert np.allclose(normal, R @ np.array([1.0, 0, 0]), atol=1e-4)
    assert abs(np.dot(posed([[0, 0, 0]], R, t)[0] - origin, normal)) < 1e-3   # CSV keeps 4 decimals


@pytest.mark.parametrize("R, t", POSES)
@pytest.mark.parametrize("mode, target, allowed", [
    ("right", [-30, 10, 20], [1, 0, 1, 0, 1, 0]),      # named side wins over the target's
    ("left", [30, 10, 20], [0, 1, 0, 1, 0, 1]),
    ("target", [25, 10, 20], [1, 0, 1, 0, 1, 0]),
    ("target", [-25, 10, 20], [0, 1, 0, 1, 0, 1])])
def test_restriction_keeps_the_required_side(pc, tmp_path, R, t, mode, target, allowed):
    s = {"hemisphere": mode, "hemisphere_margin_mm": 0.0}
    ok = pc.hemisphere_restriction(posed(SKIN, R, t), posed([target], R, t)[0], m2m(tmp_path, R, t), s)
    assert ok.tolist() == allowed


def test_margin_drops_vertices_near_the_midline(pc, tmp_path):
    R, t = POSES[1]
    s = {"hemisphere": "right", "hemisphere_margin_mm": 5.0}
    ok = pc.hemisphere_restriction(posed(SKIN, R, t), posed([[30, 0, 0]], R, t)[0], m2m(tmp_path, R, t), s)
    assert ok.tolist() == [1, 0, 0, 0, 1, 0]           # x = 2 mm is inside the margin


@pytest.mark.parametrize("x, refused", [(1.0, True), (-2.9, True), (3.5, False)])
def test_target_mode_refuses_targets_on_the_midline(pc, tmp_path, x, refused):
    R, t = POSES[1]
    s = {"hemisphere": "target", "hemisphere_margin_mm": 0.0}
    call = lambda: pc.hemisphere_restriction(posed(SKIN, R, t), posed([[x, 0, 30]], R, t)[0],
                                             m2m(tmp_path, R, t), s)
    if refused:
        with pytest.raises(ValueError, match="'left' or 'right'"):
            call()
    else:
        assert call().sum() == 3


def test_contralateral_target_is_logged(pc, tmp_path):
    lines = []
    s = {"hemisphere": "left", "hemisphere_margin_mm": 0.0}
    pc.hemisphere_restriction(SKIN, [30, 0, 0], m2m(tmp_path, *POSES[0]), s, lines.append)
    assert any("other side of the midline" in line for line in lines)


def test_missing_or_incomplete_fiducials_stop(pc, tmp_path):
    with pytest.raises(FileNotFoundError, match="Fiducials.csv"):
        pc.read_fiducials(str(tmp_path / "no_m2m"))
    d = m2m(tmp_path, *POSES[0])
    path = tmp_path / "m2m_sub-001" / "eeg_positions" / "Fiducials.csv"
    path.write_text("\n".join(r for r in path.read_text().splitlines() if not r.endswith("RPA")))
    with pytest.raises(ValueError, match="RPA"):
        pc.read_fiducials(d)

