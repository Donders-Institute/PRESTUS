"""Calibration page logic without Qt: depth lists, study depths, meta.fit settings."""

import pytest

from prestus_nexus import calibration as cal
from prestus_nexus.equipment import EquipmentLibrary
from prestus_nexus.model import ConfigModel
from prestus_nexus.study import Manifest


@pytest.mark.parametrize("text, expected", [
    ("20:5:35", [20, 25, 30, 35]), ("30:32", [30, 31, 32]), ("42.5, 30 50", [30, 42.5, 50]),
    ("30;30.001", [30]), ("", None), ("a, b", None), ("40:5:20", None), ("1:2:3:4", None),
])
def test_parse_depths(text, expected):
    assert cal.parse_depths(text) == expected


def test_study_depths_from_config_and_manifest(schema, prestus_root):
    m = ConfigModel(schema, EquipmentLibrary(prestus_root))
    m.set("transducer.serial", "CTX_250_001")
    m.set("transducer.combo.ds_serial", "SC_105_010")
    m.set("transducer.focal_distance_ep", 42.0)
    ti = m.add_transducer()
    m.set("transducer.serial", "CTX_500_006", ti)
    m.set("transducer.focal_distance_ep", 30.0, ti)
    man = Manifest()
    man.add_column("transducer.focal_distance_ep")
    man.add_column("transducer(2).focal_distance_ep")
    man.add_row({"subject_id": "1", "transducer.focal_distance_ep": "55",
                 "transducer(2).focal_distance_ep": "20"})
    man.add_row({"subject_id": "2", "transducer.focal_distance_ep": ""})
    assert cal.study_depths(m, "CTX_250_001", "SC_105_010", man) == [42.0, 55.0]
    assert cal.study_depths(m, "CTX_250_001", "", man) == []        # other driving system
    # transducer 2 inherits combo.ds_serial from transducer 1, as in PRESTUS
    assert cal.study_depths(m, "CTX_500_006", "SC_105_010", man) == [20.0, 30.0]


def test_target_depths_join_the_settings(schema, prestus_root):
    m = ConfigModel(schema, EquipmentLibrary(prestus_root))
    m.set("transducer.serial", "CTX_250_001")
    m.set("transducer.focal_distance_ep", 42.0)
    ti = m.add_transducer()
    m.set("transducer.serial", "CTX_500_006", ti)
    planned = {0: 47.834, 1: 30.0}
    targets = cal.target_depths(m, "CTX_250_001", "", planned.get)
    assert targets == {0: 47.8}                                     # other device left out
    assert cal.target_depths(m, "CTX_250_001", "", lambda _ti: None) == {}
    settings = cal.study_depths(m, "CTX_250_001", "")
    assert cal.desired_depths(settings, targets) == [42.0, 47.8]
    assert cal.desired_depths([42.0], {0: 42.0}) == [42.0]
    assert cal.describe_depths(settings, targets) == "focal depth setting 42 mm; transducer 1 target 47.8 mm"
    assert cal.describe_depths([42.0], {0: 42.0}).endswith("(= setting)")


def test_settings_from_record_restores_the_fit():
    rec = {"tool": "calibration_gui", "mode": "per_depth", "calibrate_at": "desired",
           "depths_ep_mm": [35, 45], "isppa_wcm2": 20,
           "fit_options": {"FreeParams": ["phase", "c_steer"], "ForwardModel": "oneil",
                           "NearFieldSkipMm": 12, "HuberDelta": 0.5, "NStarts": 8, "Domain": "amplitude",
                           "Lambda": 0.001, "ZShiftBounds": [-3, 3], "PhaseConstraint": "linear",
                           "FocalWeight": 2},
           "profile_options": {"Align": "peak", "MaxExtrapolationMm": 4}}
    s, depths = cal.settings_from_record(rec, cal.FitSettings())
    assert (s.free_params, s.forward_model, s.domain) == (["phase"], "oneil", "amplitude")   # c_steer (removed static model) dropped
    assert (s.near_field_skip_mm, s.huber_delta, s.n_starts, s.isppa_wcm2) == (12, 0.5, 8, 20)
    assert (s.align, s.max_extrapolation_mm, s.calibrate_at) == ("peak", 4, "desired")
    assert s.advanced == {"PhaseConstraint": "linear", "FocalWeight": 2}       # defaults dropped
    assert depths == [35.0, 45.0]
    assert cal.settings_from_record(None, s) == (s, None)


def test_single_free_param_from_yaml_scalar():
    s, depths = cal.settings_from_record({"mode": "per_depth", "fit_options": {"FreeParams": "phase"}},
                                         cal.FitSettings())
    assert s.free_params == ["phase"] and depths is None


def test_ring_and_extra_options_round_trip():
    s = cal.FitSettings(advanced={"NearFieldPenalty": 0, "AmpBounds": [0.2, 5]},
                        extra={"Tolerance": 0.5, "GridDims": "auto", "ApplyCorrection": False},
                        ring_options={"NSub": 6, "OffAxis": "/data/planes.zip", "Kind": "transverse"})
    b = s.bridge_settings()
    assert b["tolerance"] == 0.5 and b["advanced"] == {"NearFieldPenalty": 0, "AmpBounds": [0.2, 5]}
    ro = b["ring_profile_options"]
    assert ro["NSub"] == 6 and ro["Smooth"] == 0.3 and ro["OffAxis"] == "/data/planes.zip"
    assert ro["OffAxisOptions"]["Kind"] == "transverse" and ro["OffAxisOptions"]["RMaxMm"] == 30
    assert "OffAxis" not in cal.ring_profile_options({})                 # axial only
    assert s.kwave_options() == {"GridDims": "auto", "ApplyCorrection": False}
    # meta.fit as calibration_fit writes it: ring options nested, k-Wave options kept from the page
    rec = {"mode": "per_depth", "fit_options": {"NearFieldPenalty": 0, "Seed": 1},
           "profile_options": {"Align": "label", "Tolerance": 0.5},
           "ring_profile": {"n_sub": 6, "options": ro}}
    r, _ = cal.settings_from_record(rec, s)
    assert r.advanced == {"NearFieldPenalty": 0}
    assert r.extra == {"GridDims": "auto", "ApplyCorrection": False, "Tolerance": 0.5}
    assert r.ring_options == {"NSub": 6, "OffAxis": "/data/planes.zip", "Kind": "transverse"}


def test_presets_match_the_advanced_keys():
    for name, p in cal.PRESETS.items():
        main = {"FreeParams", "ForwardModel", "Domain", "HuberDelta", "NearFieldSkipMm"}
        assert main <= set(p), name
        assert set(p) - main <= set(cal.ADVANCED_DEFAULTS), name


# ── which device the Calibration tab starts on, and which it marks as used ──────────

def _combos(lib):
    def combos_for(serial):
        dev = lib.get(serial)
        return None if dev is None or dev.type != "annular" or dev.excluded else list(dev.combos)
    return combos_for


def test_config_devices_inherit_from_transducer_1(schema, prestus_root):
    m = ConfigModel(schema, EquipmentLibrary(prestus_root))
    assert cal.config_devices(m) == []                          # negative control: no serial
    m.set("transducer.serial", "IS_PCD15473_01001")
    m.set("transducer.combo.ds_serial", "IGT_32_ch_comb_10_ch")
    ti = m.add_transducer()
    m.set("transducer.serial", "IS_PCD15473_01003", ti)
    assert cal.config_devices(m) == [(0, "IS_PCD15473_01001", "IGT_32_ch_comb_10_ch"),
                                     (1, "IS_PCD15473_01003", "IGT_32_ch_comb_10_ch")]


@pytest.mark.parametrize("entries, current, expected", [
    ([], 0, None),                                                       # no transducers
    ([(0, "IS_PCD15473_01001", "IGT_32_ch_comb_10_ch")], None,
     ("IS_PCD15473_01001", "IGT_32_ch_comb_10_ch")),                     # single
    ([(0, "IS_PCD15473_01001", "IGT_32_ch_comb_10_ch"), (1, "IS_PCD15473_01003", "IGT_32_ch_comb_10_ch")], 0,
     ("IS_PCD15473_01001", "IGT_32_ch_comb_10_ch")),                     # two devices, first current
    ([(0, "IS_PCD15473_01001", "IGT_32_ch_comb_10_ch"), (1, "IS_PCD15473_01003", "IGT_128_ch_comb_10_ch")], 1,
     ("IS_PCD15473_01003", "IGT_128_ch_comb_10_ch")),                    # the window's current one wins
    ([(0, "IS_PCD15473_01001", ""), (1, "IS_PCD15473_01001", "")], 5,
     ("IS_PCD15473_01001", "IGT_128_ch_comb_10_ch")),                    # no ds: the device's first combo
    ([(0, "NOT_A_DEVICE", "X"), (1, "IS_PCD15473_01003", "IGT_32_ch_comb_10_ch")], 0,
     ("IS_PCD15473_01003", "IGT_32_ch_comb_10_ch")),                     # unknown serial skipped
    ([(0, "NOT_A_DEVICE", "X")], 0, None),
    ([(0, "IS_PCD15473_01001", "NO_SUCH_DS")], 0,
     ("IS_PCD15473_01001", "IGT_128_ch_comb_10_ch")),                    # unknown ds: first combo
])
def test_initial_device(prestus_root, entries, current, expected):
    lib = EquipmentLibrary(prestus_root)
    first = list(lib.get("IS_PCD15473_01001").combos)[0]
    if expected is not None and expected[1] == "IGT_128_ch_comb_10_ch":
        expected = (expected[0], first)                                  # the library's own order
    assert cal.initial_device(entries, current, _combos(lib)) == expected


def test_initial_device_every_annular_library_device(prestus_root):
    """Each annular device with each of its driving systems, and without one, is a valid start."""
    lib = EquipmentLibrary(prestus_root)
    devices = [(s, d) for s, d in lib.devices.items() if d.type == "annular" and not d.excluded]
    assert devices
    for serial, dev in devices:
        combos = list(dev.combos)
        for ds in combos + [""]:
            got = cal.initial_device([(0, serial, ds)], 0, _combos(lib))
            assert got == (serial, ds if ds in combos else (combos[0] if combos else "")), serial


def test_used_devices():
    entries = [(0, "A", "x"), (1, "B", "x"), (2, "A", "")]
    assert cal.used_devices(entries) == {"A": {"x", ""}, "B": {"x"}}
    assert cal.used_devices([]) == {}
