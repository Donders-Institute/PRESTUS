"""placement.plantus.avoid_electrodes in functions/neuronav/plantus_common.py: the names,
the cap file, the zones, and the exclusion after erosion by the transducer radius.

The skin is a flat 1 mm grid. PlanTUS's erosion is replaced by a straight-line one on that
grid, which on a plane equals the along-the-scalp distance, so the expected excluded area
is known: within zone radius + transducer radius of an electrode."""

import importlib.util

import numpy as np
import pytest

CAP = "EEG10-10_UI_Jurak_2007"
# rows as charm writes them: Type,x,y,z,Name (a header-like row and a fiducial included)
CAP_ROWS = ["Type,x,y,z,Name",
            "Electrode,0.0,0.0,0.0,T7",
            "Electrode,60.0,0.0,0.0,FT7",
            "Fiducial,-80.0,0.0,0.0,LPA",
            "Electrode,0.0,0.0,500.0,Cz"]   # far off the skin


@pytest.fixture(scope="module")
def pc(prestus_root):
    spec = importlib.util.spec_from_file_location(
        "plantus_common", prestus_root / "functions" / "neuronav" / "plantus_common.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def m2m(tmp_path, cap=CAP, rows=CAP_ROWS):
    d = tmp_path / "m2m_sub-001"
    (d / "eeg_positions").mkdir(parents=True, exist_ok=True)
    (d / "eeg_positions" / f"{cap}.csv").write_text("\n".join(rows) + "\n")
    return str(d)


# flat skin, 1 mm spacing, x and y from -50 to 100 mm
_g = np.arange(-50.0, 100.5, 1.0)
SKIN = np.array([[x, y, 0.0] for x in _g for y in _g])


class FakePlanTUS:
    def compute_surface_metrics(self, surface_path):
        return SKIN, None


def straight_line_erosion(PlanTUS, values, surface_path, erosion_mm):
    """1 where every skin vertex within erosion_mm is 1 (min filter)."""
    from scipy.spatial import cKDTree
    tree = cKDTree(SKIN)
    out = np.ones(len(values))
    for i, nbrs in enumerate(tree.query_ball_point(SKIN, erosion_mm)):
        out[i] = float(np.all(values[nbrs] > 0))
    return out


def settings(names, radius=15.0, diameter=20.0, cap=CAP):
    return {"avoid_electrodes": names, "avoid_electrodes_radius_mm": radius,
            "avoid_electrodes_cap": cap, "transducer_diameter": diameter}


@pytest.mark.parametrize("value, expected", [
    (None, []), ([], []), ("", []), (False, []),
    (["F7", "T7"], ["F7", "T7"]),
    ("F7, FT7; T7", ["F7", "FT7", "T7"]),
    ('["F7", "T8"]', ["F7", "T8"]),           # MATLAB's list, read by the fallback YAML parser
    (["T7", "t7", " FT7 "], ["T7", "FT7"])])  # duplicates (any case) dropped, order kept
def test_names_normalise(pc, value, expected):
    assert pc.electrode_names(value) == expected


def test_names_reject_other_types(pc):
    with pytest.raises(ValueError, match="avoid_electrodes"):
        pc.electrode_names(7)


def test_config_defaults_and_checks(pc):
    s = pc.read_config({})
    assert s["avoid_electrodes"] == []
    assert s["avoid_electrodes_radius_mm"] == pc.DEFAULT_ELECTRODE_RADIUS_MM
    assert s["avoid_electrodes_cap"] == pc.DEFAULT_ELECTRODE_CAP
    # '' and a quoted name (fallback parser) give the default / the bare name
    assert pc.read_config({"avoid_electrodes_cap": ""})["avoid_electrodes_cap"] == CAP
    assert pc.read_config({"avoid_electrodes_cap": "'EEG10-20_Okamoto_2004'"})[
        "avoid_electrodes_cap"] == "EEG10-20_Okamoto_2004"
    assert pc.read_config({"avoid_electrodes_radius_mm": []})[
        "avoid_electrodes_radius_mm"] == pc.DEFAULT_ELECTRODE_RADIUS_MM
    with pytest.raises(ValueError, match="radius > 0"):
        pc.read_config({"avoid_electrodes": ["T7"], "avoid_electrodes_radius_mm": 0})
    pc.read_config({"avoid_electrodes_radius_mm": 0})   # unused radius: no error


def test_cap_file_is_read_by_name(pc, tmp_path):
    pos = pc.read_electrode_positions(m2m(tmp_path), CAP)
    assert set(pos) == {"T7", "FT7", "LPA", "Cz"}
    np.testing.assert_allclose(pos["FT7"], [60.0, 0.0, 0.0])
    assert pc.read_electrode_positions(m2m(tmp_path), CAP + ".csv").keys() == pos.keys()


def test_missing_cap_lists_the_caps_present(pc, tmp_path):
    d = m2m(tmp_path)
    with pytest.raises(FileNotFoundError, match=CAP):
        pc.read_electrode_positions(d, "EEG10-20_Okamoto_2004")
    with pytest.raises(FileNotFoundError, match="Run charm"):
        pc.read_electrode_positions(str(tmp_path / "no_m2m"), CAP)


def test_unknown_name_stops_and_lists_the_cap(pc, tmp_path):
    pos = pc.read_electrode_positions(m2m(tmp_path), CAP)
    assert list(pc.select_electrodes(pos, ["t7"], CAP)) == ["T7"]   # case-insensitive
    with pytest.raises(ValueError, match=r"T9 not in cap .*T7, FT7"):
        pc.select_electrodes(pos, ["T7", "T9"], CAP)


def test_zone_is_a_straight_line_radius(pc):
    keep, counts = pc.electrode_zone_mask(SKIN, {"T7": np.zeros(3)}, 15.0)
    d = np.linalg.norm(SKIN, axis=1)
    assert np.all(keep[d < 15.0] == 0) and np.all(keep[d >= 15.0] == 1)
    assert counts["T7"] == int((d < 15.0).sum())


@pytest.mark.parametrize("diameter", [0.0, 20.0])
def test_transducer_face_stays_clear_of_each_zone(pc, tmp_path, monkeypatch, diameter):
    monkeypatch.setattr(pc, "_erode_on_surface", straight_line_erosion)
    keep = pc.electrode_exclusion(FakePlanTUS(), "skin.surf.gii", m2m(tmp_path),
                                  settings(["T7", "FT7"], diameter=diameter))
    reach = 15.0 + diameter / 2      # zone radius + transducer radius
    d = np.min([np.linalg.norm(SKIN - c, axis=1) for c in ([0, 0, 0], [60, 0, 0])], axis=0)
    assert np.all(keep[d < reach - 1] == 0)    # 1 mm: the grid spacing
    assert np.all(keep[d > reach + 1] == 1)
    assert 0 < keep.sum() < len(keep)


def test_position_off_the_skin_excludes_nothing_and_warns(pc, tmp_path, monkeypatch):
    # negative control: a listed position with no skin near it leaves every vertex
    monkeypatch.setattr(pc, "_erode_on_surface", straight_line_erosion)
    lines = []
    keep = pc.electrode_exclusion(FakePlanTUS(), "skin.surf.gii", m2m(tmp_path),
                                  settings(["Cz"]), lines.append)
    assert np.all(keep == 1)
    assert any("Warning: no skin vertex lies within 15 mm of Cz" in ln for ln in lines)


def test_refusal_names_the_nearest_position(pc, tmp_path):
    msg = pc.electrode_refusal([55.0, 3.0, 0.0], m2m(tmp_path), settings(["T7", "FT7"]))
    assert "around FT7" in msg and "6 mm away" in msg


def test_vertex_check_is_off_without_electrodes(pc):
    # negative control: no cap, surface or m2m folder is read when the list is empty
    assert pc.check_vertex_electrodes(None, "/nonexistent", "/nonexistent/m.msh", 0,
                                      settings([])) == []
