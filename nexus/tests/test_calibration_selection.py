"""The Calibration tab starts on the window's current config transducer, marks the config's
devices in bold in the library lists, and keeps the user's own pick until the config's
transducers change."""

import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PyQt6")

from PyQt6.QtCore import Qt  # noqa: E402

from prestus_nexus.equipment import EquipmentLibrary  # noqa: E402
from prestus_nexus.model import ConfigModel  # noqa: E402
from prestus_nexus.session import Session  # noqa: E402
from prestus_nexus.ui.main_window import CALIBRATION, MainWindow  # noqa: E402
from test_bridge_pages import FakeBridge, app  # noqa: E402,F401


def _window(schema, prestus_root, tmp_path, monkeypatch, devices):
    fake = FakeBridge()
    monkeypatch.setattr(MainWindow, "bridge", lambda self: fake)
    m = ConfigModel(schema, EquipmentLibrary(prestus_root))
    for i, (serial, ds) in enumerate(devices):
        ti = 0 if i == 0 else m.add_transducer()
        m.set("transducer.serial", serial, ti)
        if ds is not None:
            m.set("transducer.combo.ds_serial", ds, ti)
    m.save(tmp_path / "config_study.yaml")
    return MainWindow(m, Session(tmp_path / "session.yaml"), prestus_root)


def _bold(combo):
    return {combo.itemData(i) for i in range(combo.count())
            if (f := combo.itemData(i, Qt.ItemDataRole.FontRole)) is not None and f.bold()}


SHOWCASE = [("IS_PCD15473_01001", "IGT_32_ch_comb_10_ch"), ("IS_PCD15473_01003", None)]


def test_study_list_starts_on_the_window_transducer(app, schema, prestus_root, tmp_path, monkeypatch):
    w = _window(schema, prestus_root, tmp_path, monkeypatch, SHOWCASE)
    try:
        w.set_current_transducer(1)
        page = w.show_special(CALIBRATION)
        assert page.current() == (1, "IS_PCD15473_01003", "IGT_32_ch_comb_10_ch")
        page.tx.setCurrentIndex(0)                       # the user's own pick ...
        page.refresh()
        assert page.current()[0] == 0                    # ... stays on refresh
    finally:
        w.dirty = False
        w.close()


def test_library_lists_start_on_config_device_and_bold_used(app, schema, prestus_root, tmp_path, monkeypatch):
    w = _window(schema, prestus_root, tmp_path, monkeypatch, SHOWCASE)
    try:
        page = w.show_special(CALIBRATION)
        page.any_lib.setChecked(True)
        assert page.current() == (-1, "IS_PCD15473_01001", "IGT_32_ch_comb_10_ch")
        assert _bold(page.lib_serial) == {"IS_PCD15473_01001", "IS_PCD15473_01003"}
        assert _bold(page.lib_ds) == {"IGT_32_ch_comb_10_ch"}
        # the user's pick stays on refresh
        idx = page.lib_serial.findData("IS_PCD15473_01003")
        page.lib_serial.setCurrentIndex(idx)
        other = next(page.lib_ds.itemData(i) for i in range(1, page.lib_ds.count())
                     if page.lib_ds.itemData(i) != "IGT_32_ch_comb_10_ch")
        page.lib_ds.setCurrentIndex(page.lib_ds.findData(other))
        page.refresh()
        assert page.current() == (-1, "IS_PCD15473_01003", other)
        # another set of config transducers starts on its current one again
        w.model.set("transducer.serial", "IS_PCD15287_01001", 0)
        page.refresh()
        assert page.current()[1] == "IS_PCD15287_01001"
        assert "IS_PCD15287_01001" in _bold(page.lib_serial)
    finally:
        w.dirty = False
        w.close()


def test_without_config_transducers_nothing_is_bold(app, schema, prestus_root, tmp_path, monkeypatch):
    w = _window(schema, prestus_root, tmp_path, monkeypatch, [])
    try:
        page = w.show_special(CALIBRATION)
        page.any_lib.setChecked(True)
        assert _bold(page.lib_serial) == set() and _bold(page.lib_ds) == set()
        assert page.lib_serial.currentIndex() == 0       # current behaviour: the first device
    finally:
        w.dirty = False
        w.close()


# ── the Library entry | Profiles toggle responds in every state ─────────────────────

def _click(button):
    from PyQt6.QtTest import QTest
    QTest.mouseClick(button, Qt.MouseButton.LeftButton)


@pytest.mark.parametrize("library_mode", [False, True])
def test_profiles_toggle_clickable_before_and_after_matlab(app, schema, prestus_root, tmp_path, monkeypatch,
                                                          library_mode):
    w = _window(schema, prestus_root, tmp_path, monkeypatch, [("CTX_250_001", "SC_105_010")])
    try:
        page = w.show_special(CALIBRATION)
        page.any_lib.setChecked(library_mode)
        prof, entry = page.view_btns["profiles"], page.view_btns["entry"]
        assert prof.isEnabled()                                    # never a dead control
        # before MATLAB: the click shows the Profiles explanation with one action
        _click(prof)
        assert page.views.currentWidget() is page.profiles_empty and prof.isChecked()
        assert page.profiles_empty.title.text() == "No profiles yet"
        has_csv = bool(page.csv.text().strip())
        assert page.profiles_empty.button.isVisibleTo(page.profiles_empty) == (
            has_csv or bool(page.depths.text().strip()))
        _click(entry)
        assert page.views.currentIndex() == 0 and entry.isChecked() and not prof.isChecked()
        # after MATLAB answered (Evaluate / Predict / Fit): the profiles themselves
        page.evaluate_measured()                                   # FakeBridge answers from fixtures
        _click(entry)
        assert page.views.currentIndex() == 0
        _click(prof)
        assert page.views.currentIndex() == 1 and page.view is not None
    finally:
        w.dirty = False
        w.close()


def test_profiles_empty_without_csv_or_depths_has_no_action(app, schema, prestus_root, tmp_path, monkeypatch):
    """Negative control: nothing to compute from: the explanation, but no button."""
    w = _window(schema, prestus_root, tmp_path, monkeypatch, [("CTX_250_001", "SC_105_010")])
    try:
        page = w.show_special(CALIBRATION)
        page.csv.clear()
        page.depths.clear()
        _click(page.view_btns["profiles"])
        assert page.views.currentWidget() is page.profiles_empty
        assert not page.profiles_empty.button.isVisibleTo(page.profiles_empty)
        assert "profile CSV" in page.profiles_empty.body.text()
    finally:
        w.dirty = False
        w.close()


def test_disabled_segment_looks_disabled():
    """The shared segmented-toggle style has a disabled state (calibration_plots._segmented_css)."""
    from prestus_nexus.ui import calibration_plots as cplots, style
    assert "QToolButton:disabled" in cplots._segmented_css(style.active())
