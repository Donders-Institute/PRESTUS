"""Partial acoustic FOV, as resolve_acoustic_fov_params.m decides it: on only with both
grid.acoustic_fov_diameter_mm and acoustic_fov_length_mm set (number or 'auto'), the full grid
otherwise. Every Nexus consumer of the two keys (placement resolver, Viewer readout, boxes and
View-menu controls, Beam axis box via the Viewer, workload prediction, checks) is held to that."""

import os

import numpy as np
import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from prestus_nexus import checks, fov, placement as pl, workload  # noqa: E402
from prestus_nexus.equipment import EquipmentLibrary  # noqa: E402
from prestus_nexus.model import ConfigModel  # noqa: E402

TRANS, FOCUS = np.array([0.0, 0, 0]), np.array([0.0, 0, 70])
AP, RES = 64.0, 0.5
MIN_D = AP + 8 * RES                       # outer diameter + 4 voxels per side

# (diameter, length) -> partial FOV on?
CASES = [
    ([], [], False),
    (None, None, False),
    ("auto", [], False),                   # one key only: full grid
    ([], "auto", False),
    (80, [], False),
    ([], 120, False),
    ("auto", "auto", True),
    ("AUTO", " auto ", True),
    (80, 120, True),
    ("auto", 120, True),
    (80, "auto", True),
    (True, True, False),                   # negative control: a flag is not a size
]


@pytest.mark.parametrize("d, ln, on", CASES)
def test_on_only_with_both_keys(d, ln, on):
    assert pl.acoustic_fov_on(d, ln) is on
    res = pl.resolve_acoustic_fov(d, ln, TRANS, FOCUS, AP, RES)
    assert (res[0] is not None and res[1] is not None) is on
    if not on:
        assert res == (None, None, False, False)


def test_auto_sizes_follow_prestus():
    d, ln, da, la = pl.resolve_acoustic_fov("auto", "auto", TRANS, FOCUS, AP, RES, z_beyond_mm=30)
    assert (d, ln, da, la) == (MIN_D, 100.0, True, True)
    assert pl.resolve_acoustic_fov("auto", "auto", TRANS, FOCUS, AP, RES)[1] == 110.0   # default 40 mm


def test_numeric_diameter_enlarged_to_hold_source():
    assert pl.resolve_acoustic_fov(30, 90, TRANS, FOCUS, AP, RES)[:2] == (MIN_D, 90.0)
    assert pl.resolve_acoustic_fov(100, 90, TRANS, FOCUS, AP, RES)[:2] == (100.0, 90.0)


def test_auto_length_unknown_without_positions():
    assert pl.resolve_acoustic_fov("auto", "auto", None, None, AP, RES)[1] is None


# ── consumers on a model ────────────────────────────────────────────────

def _model(schema, prestus_root, d, ln):
    m = ConfigModel(schema, EquipmentLibrary(prestus_root))
    m.set("transducer.serial", "CTX_500_026")
    m.set("transducer.combo.ds_serial", "SC_203_035")
    m.set("transducer.focal_distance_ep", 60)
    m.set("grid.resolution_mm", RES)
    for key, v in (("grid.acoustic_fov_diameter_mm", d), ("grid.acoustic_fov_length_mm", ln)):
        if v is not None:
            m.set(key, v)
    return m


@pytest.mark.parametrize("d, ln, on", CASES)
def test_workload_uses_fov_only_when_on(schema, prestus_root, d, ln, on):
    m = _model(schema, prestus_root, d, ln)
    dims = workload._fov_dims(m, RES)
    assert (dims is not None) is on
    grid = workload.acoustic_grid(m, [])
    assert grid is None or (grid.basis == "acoustic FOV") is on


def test_workload_auto_diameter_has_margin(schema, prestus_root):
    m = _model(schema, prestus_root, "auto", 100)
    ap, _ = workload._aperture_and_bowl_depth(m)
    n = workload._fov_dims(m, RES)[0]
    assert n == int(np.ceil((ap + 8 * RES) / RES))


@pytest.mark.parametrize("d, ln, on", CASES)
def test_checks_agree(schema, prestus_root, d, ln, on):
    m = _model(schema, prestus_root, d, ln)
    m.set("grid.thermal_use_acoustic_fov", 1)
    no_effect = any(i.path == "grid.thermal_use_acoustic_fov" for i in checks.heating_issues(m))
    if isinstance(d, bool):
        return                                 # checks only test emptiness; flags are schema errors
    assert no_effect is (not on)


# ── fov.py: the choice and what it writes ──────────────────────────────

@pytest.mark.parametrize("d, ln, expected", [
    ([], [], fov.WHOLE_HEAD), ("auto", "auto", fov.PARTIAL), (80, 120, fov.PARTIAL),
    (80, [], fov.INCOMPLETE), ([], "auto", fov.INCOMPLETE), (True, 120, fov.INCOMPLETE)])
def test_state(d, ln, expected):
    assert fov.state(d, ln) == expected


def test_apply_round_trip(schema, prestus_root):
    m = _model(schema, prestus_root, None, None)
    get = lambda: (m.get(fov.DIAMETER), m.get(fov.LENGTH))     # noqa: E731
    assert fov.model_state(m) == fov.WHOLE_HEAD and not m.is_overridden(fov.DIAMETER)
    assert fov.apply(m, fov.PARTIAL) and get() == ("auto", "auto")
    m.set(fov.DIAMETER, 90)
    assert not fov.apply(m, fov.PARTIAL) and get() == (90, "auto")   # sizes kept
    assert fov.apply(m, fov.WHOLE_HEAD) and fov.model_state(m) == fov.WHOLE_HEAD
    assert not m.is_overridden(fov.DIAMETER) and not m.is_overridden(fov.LENGTH)   # back to default
    assert not fov.apply(m, fov.WHOLE_HEAD)


def test_one_key_kept_when_completing(schema, prestus_root):
    m = _model(schema, prestus_root, 80, None)
    assert fov.model_state(m) == fov.INCOMPLETE and "length" in fov.incomplete_note(m)
    assert fov.apply(m, fov.PARTIAL)
    assert (m.get(fov.DIAMETER), m.get(fov.LENGTH)) == (80, "auto")


@pytest.mark.parametrize("d, ln, shown", [([], [], False), ("auto", "auto", True), (80, 120, True),
                                          (80, [], True), (True, True, False)])
def test_size_rows_and_warning(schema, prestus_root, d, ln, shown):
    m = _model(schema, prestus_root, d, ln)
    assert m.is_visible(fov.DIAMETER) is shown and m.is_visible(fov.LENGTH) is shown
    assert m.is_visible("grid.thermal_use_acoustic_fov") is (fov.model_state(m) == fov.PARTIAL)
    warned = [i for i in checks.fov_issues(m) if i.level == "warning"]
    assert bool(warned) is (fov.model_state(m) == fov.INCOMPLETE)


# ── Selector widgets and the Viewer (offscreen) ────────────────────────

@pytest.fixture(scope="module")
def app():
    QApplication = pytest.importorskip("PyQt6.QtWidgets").QApplication
    return QApplication.instance() or QApplication([])


@pytest.mark.parametrize("d, ln, shown", [([], [], fov.WHOLE_HEAD), ("auto", "auto", fov.PARTIAL),
                                          (80, 120, fov.PARTIAL), (80, [], fov.WHOLE_HEAD)])
def test_selector_shows_what_prestus_runs(app, schema, prestus_root, d, ln, shown):
    from prestus_nexus.ui.fov_selector import FovSelector
    m = _model(schema, prestus_root, d, ln)
    sel = FovSelector(m)
    assert sel.current() == shown and sel.buttons[shown].isChecked()
    assert sel.buttons[{fov.WHOLE_HEAD: fov.PARTIAL, fov.PARTIAL: fov.WHOLE_HEAD}[shown]].isChecked() is False
    assert ("ignores it" in sel.note.text()) is (fov.model_state(m) == fov.INCOMPLETE)


def _viewer(schema, prestus_root, d, ln, model=None):
    pytest.importorskip("matplotlib")
    from prestus_nexus.ui.placement_viewer import PlacementPage
    m = model or _model(schema, prestus_root, d, ln)
    m.set("transducer.trans_pos", [0.0, 0.0, 0.0])
    m.set("transducer.focus_pos", [0.0, 0.0, 70.0])
    m.set("placement.manual.coordinate_space", "ras")
    v = PlacementPage(m)
    v._sync_fov_controls()
    return m, v


def test_grid_card_and_viewer_stay_in_sync(app, schema, prestus_root):
    """Two views of the same two keys: a pick on one shows on the other after its refresh
    (MainWindow._changed); neither keeps a state of its own."""
    from prestus_nexus.ui.fov_selector import FovSelector
    m, v = _viewer(schema, prestus_root, None, None)
    card = FovSelector(m)
    card.buttons[fov.PARTIAL].click()
    v._sync_fov_controls()
    assert v.fov_mode.current() == fov.PARTIAL and v.fov_diam.isEnabled()
    v.fov_mode.buttons[fov.WHOLE_HEAD].click()          # in the View menu
    card.refresh()
    assert card.current() == fov.WHOLE_HEAD and not v.fov_diam.isEnabled()
    assert not m.is_overridden(fov.DIAMETER)


@pytest.mark.parametrize("d, ln, on", [c for c in CASES if not isinstance(c[0], bool)])
def test_viewer_resolves_and_shows_mode(app, schema, prestus_root, d, ln, on):
    m, v = _viewer(schema, prestus_root, d, ln)
    diam, length, _, _ = v._resolved_fov(TRANS, FOCUS, v._bowl())
    assert (bool(diam) and bool(length)) is on
    assert (v.fov_mode.current() == fov.PARTIAL) is on
    assert v.fov_diam.isEnabled() is on and v.fov_len.isEnabled() is on


def test_viewer_size_fields_write_prestus_values(app, schema, prestus_root):
    m, v = _viewer(schema, prestus_root, None, None)
    get = lambda: (m.get(fov.DIAMETER), m.get(fov.LENGTH))     # noqa: E731
    v.fov_mode.buttons[fov.PARTIAL].click()
    assert get() == ("auto", "auto")
    v.fov_diam.setValue(90)
    v.fov_len.setValue(130)
    v._fov_edited()
    assert get() == (90, 130)
    v.fov_len.setValue(0)
    v._fov_edited()
    assert get() == (90, "auto")
    v.fov_mode.buttons[fov.WHOLE_HEAD].click()
    assert not pl.acoustic_fov_on(*get()) and v.fov_values() == ([], [])


def test_viewer_boxes_and_legend_follow_setting(app, schema, prestus_root, tmp_path):
    """On a synthetic head: FOV boxes, the legend entry and the readout only for a partial FOV."""
    pytest.importorskip("matplotlib")
    nib = pytest.importorskip("nibabel")
    from prestus_nexus.ui.placement_viewer import PlacementPage
    grid = (121, 121, 121)
    aff = np.diag([1.0, 1, 1, 1])
    aff[:3, 3] = -60
    r = np.linalg.norm(np.indices(grid).reshape(3, -1).T - 60, axis=1).reshape(grid)
    anat = tmp_path / "anat"
    (anat / "m2m_sub-004").mkdir(parents=True)
    nib.save(nib.Nifti1Image((r <= 50).astype(np.float32) * 100, aff), str(anat / "sub-004_T1w.nii.gz"))
    seg = np.where(r <= 40, 2, np.where(r <= 45, 4, np.where(r <= 50, 5, 0))).astype(np.uint8)
    nib.save(nib.Nifti1Image(seg, aff), str(anat / "m2m_sub-004" / "final_tissues.nii.gz"))
    m = _model(schema, prestus_root, None, None)
    for k, val in {"subject_id": 4, "path.anat": str(anat), "placement.manual.coordinate_space": "ras"}.items():
        m.set(k, val)
    v = PlacementPage(m)
    v.refresh()
    v._write("focus_pos", np.array([0.0, 0.0, 10.0]))
    v.direction = np.array([0.0, 0.0, 1.0])
    v._snap()
    v._draw()

    def state():
        labels = [t.get_text() for leg in v.fig.legends for t in leg.get_texts()]
        return "acoustic FOV" in labels, v.info.text()

    has_entry, info = state()
    assert not has_entry and "whole head" in info and "partial, ⌀" not in info
    v.fov_mode.buttons[fov.PARTIAL].click()
    has_entry, info = state()
    assert has_entry and "partial, ⌀" in info
    m.set(fov.LENGTH, [])                               # e.g. undo or a YAML edit: one key left
    v.refresh()
    has_entry, info = state()
    assert not has_entry and "whole head" in info


def test_main_window_grid_card_and_viewer_share_the_keys(app, schema, prestus_root, tmp_path):
    """Solver ▸ Simulation grid and Placement ▸ Viewer ▸ View: one pick, both show it, the
    size rows appear on the card, and one undo step restores the whole head."""
    from prestus_nexus.session import Session
    from prestus_nexus.ui.main_window import VIEWER, MainWindow
    w = MainWindow(ConfigModel(schema), Session(tmp_path / "session.yaml"), prestus_root)
    try:
        card, viewer, grid = w.fov_selector, w.pages[VIEWER], w.pages["grid"]
        assert card.current() == fov.WHOLE_HEAD == viewer.fov_mode.current()
        rows = {r.node.path: r for r in grid.rows}
        assert not grid._row_shown(rows[fov.DIAMETER])
        card.buttons[fov.PARTIAL].click()
        viewer.refresh()
        assert viewer.fov_mode.current() == fov.PARTIAL
        assert grid._row_shown(rows[fov.DIAMETER]) and grid._row_shown(rows[fov.LENGTH])
        viewer.fov_mode.buttons[fov.WHOLE_HEAD].click()
        w._changed()                                    # what the Viewer's 'changed' triggers
        assert card.current() == fov.WHOLE_HEAD
        w.history.undo()
        assert card.current() == fov.PARTIAL == viewer.fov_mode.current()
    finally:
        w.dirty = False
        w.close()
