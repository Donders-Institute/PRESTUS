"""Duration fields (config in seconds) carry an s/ms selector, and a ramp that does not
fit its pulse is neither drawn nor given an intensity factor."""

import math
import os

import pytest

pytest.importorskip("PyQt6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from prestus_nexus import timing as tm

_APP = None


def _app():
    from PyQt6.QtWidgets import QApplication
    global _APP
    _APP = QApplication.instance() or QApplication([])
    return _APP


def _durations(schema):
    from prestus_nexus.ui.fields import is_duration
    return [n for n in schema.nodes() if is_duration(n)]


def test_every_seconds_field_gets_the_selector(schema):
    """Every scalar number in s is a duration field; text and choice fields in timing.* are not."""
    from prestus_nexus.ui.fields import DurationEditor, make_editor
    from prestus_nexus.ui.section import _label_html
    _app()
    nodes = _durations(schema)
    paths = {n.path for n in nodes}
    assert {"timing.pd", "timing.pulse_ramp_dur", "timing.pt_timestep", "transducer.timing.pd",
            "transducer.timing_offset_s"} <= paths
    assert "timing.async_schedule" not in paths and "timing.pulse_ramp_shape" not in paths
    for n in nodes:
        assert isinstance(make_editor(n), DurationEditor), n.path
        assert not _label_html(n).endswith("(s)"), n.path       # the unit is the selector
    other = next(n for n in schema.nodes() if n.unit == "mm" and n.kind == "number")
    assert not isinstance(make_editor(other), DurationEditor)   # negative control


@pytest.mark.parametrize("path", ["timing.pd", "timing.pulse_ramp_dur", "timing.ptrd",
                                  "transducer.timing.pd", "transducer.timing_offset_s"])
def test_duration_editor_units(schema, path):
    """Shown in ms below 1 s; a bare number is in the selected unit; a typed unit wins;
    the emitted value is always seconds."""
    from prestus_nexus.ui.fields import DurationEditor
    _app()
    node = next(n for n in schema.nodes() if n.path == path)
    ed = DurationEditor(node)
    got = []
    ed.edited.connect(got.append)

    ed.set_value(0.047, 0)
    assert ed.unit.currentText() == "ms" and ed.edit.text() == "47"
    ed.set_value(80, 0)
    assert ed.unit.currentText() == "s" and ed.edit.text() == "80"

    ed.set_value(0, 0)
    ed.unit.setCurrentText("ms")
    ed._unit_picked(0)
    for text, seconds in (("15", 0.015), ("0.7", 0.0007), ("2 s", 2.0), ("1e1", 0.01), ("500 us", 0.0005)):
        ed.edit.setText(text)
        ed._commit()
        assert got[-1] == pytest.approx(seconds), text
        assert isinstance(got[-1], float)
    assert ed.edit.text() == "0.5"                 # 500 us shown in the selected unit: 0.5 ms

    ed.unit.setCurrentText("s")                    # switching the unit changes the text, not the value
    ed._unit_picked(0)
    n = len(got)
    assert ed.edit.text() == "0.0005" and len(got) == n
    ed.set_value(0.02, 0)                          # a picked unit stays
    assert ed.unit.currentText() == "s" and ed.edit.text() == "0.02"

    ed.edit.setText("15 parsecs")
    ed._commit()
    assert len(got) == n and ed.edit.toolTip().startswith("Cannot parse")


def test_unset_pulse_keys_start_in_ms(schema):
    from prestus_nexus.ui.fields import DurationEditor
    _app()
    nodes = {n.path: n for n in _durations(schema)}
    for path, unit in (("timing.pulse_ramp_dur", "ms"), ("timing.pd", "ms"),
                       ("timing.ptrd", "s"), ("timing.post_ptri_dur", "s")):
        ed = DurationEditor(nodes[path])
        ed.set_value(0, 0)
        assert ed.unit.currentText() == unit, path


@pytest.mark.parametrize("shape", ["tukey", "linear"])
def test_ramp_longer_than_half_the_pulse(shape):
    """2 x ramp > pd: no factor (NaN, not 239), rectangular envelope, problem listed;
    a ramp that just fits keeps its factor and shape (negative control)."""
    bad = tm.Protocol(pd=0.047, ramp=15, ramp_shape=shape)
    assert not bad.ramp_fits() and math.isnan(bad.ramp_factor)
    assert all(bad.envelope(t) == 1 for t in (0.0, 0.001, 0.0235, 0.047))
    assert any("ramp" in s for s in bad.problems())
    ok = tm.Protocol(pd=0.047, ramp=0.0235, ramp_shape=shape)
    assert ok.ramp_fits() and 0 < ok.ramp_factor < 1
    assert ok.envelope(0.001) < 1
    # a transducer with its own, shorter pulse: the ramp no longer fits that pulse
    p = tm.Protocol(pd=0.047, ramp=0.01, ramp_shape=shape)
    assert p.ramp_fits() and not p.ramp_fits(0.015)
    assert p.envelope(0.001, 0.015) == 1 and p.envelope(0.001) < 1


def test_diagram_paints_a_bad_ramp(schema):
    """Painting with a ramp that does not fit (and one that does) runs without error."""
    from prestus_nexus.model import ConfigModel
    from prestus_nexus.ui.timing_view import TimingPanel
    _app()
    m = ConfigModel(schema)
    m.set("timing.pd", 0.047)
    m.set("timing.pri", 0.2)
    for ramp in (15, 0.004):
        m.set("timing.pulse_ramp_dur", ramp)
        d = TimingPanel(m).diagram
        d.resize(900, d.height())
        assert not d.grab().toImage().isNull()
