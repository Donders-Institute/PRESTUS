"""Sonication-protocol problems are errors in the Issues list and stop Run and Submit
before MATLAB starts; a valid protocol, or none, adds no issue (negative controls)."""

import pytest

from prestus_nexus.checks import all_issues, protocol_issues
from prestus_nexus.model import ConfigModel

BASE = {"timing.pd": 0.047, "timing.pri": 0.2, "timing.ptd": 80, "timing.ptri": 80, "timing.ptrd": 80}


def _model(schema, **kv):
    m = ConfigModel(schema)
    for k, v in {**BASE, **kv}.items():
        m.set(k.replace("__", "."), v)
    return m


@pytest.mark.parametrize("changes, key", [
    ({"timing__pulse_ramp_dur": 15}, "timing.pulse_ramp_dur"),        # the s/ms slip
    ({"timing__pulse_ramp_dur": 0.03}, "timing.pulse_ramp_dur"),      # rise + fall 60 ms > 47 ms
    ({"timing__pd": 0.3}, "timing.pd"),                               # PD > PRI
    ({"timing__ptri": 40}, "timing.pd"),                              # PTD > PTRI
])
def test_each_protocol_problem_is_an_error(schema, changes, key):
    issues = protocol_issues(_model(schema, **changes))
    assert issues and all(i.level == "error" for i in issues)
    assert key in [i.path for i in issues]
    assert any(i.message.startswith("Sonication protocol") for i in all_issues(_model(schema, **changes)))


@pytest.mark.parametrize("changes", [{}, {"timing__pulse_ramp_dur": 0.015}, {"timing__pulse_ramp_dur": 0.0235},
                                     {"timing__pd": 0}])
def test_valid_or_absent_protocol_adds_nothing(schema, changes):
    assert protocol_issues(_model(schema, **changes)) == []


def test_async_schedule_and_per_transducer_timing(schema):
    m = _model(schema, timing__pulse_ramp_dur=0.01)
    m.set("simulation.transducer_coupling", "async")
    m.add_transducer()
    m.set("timing.async_schedule", "pulses")
    m.set("timing.pd", 0.15)                       # 2 x PD > PRI: 'pulses' cannot take turns
    assert any(i.path == "timing.async_schedule" for i in protocol_issues(m))
    m.set("timing.pd", 0.047)
    m.set("timing.async_schedule", "custom")
    assert protocol_issues(m) == []
    m.set("transducer.timing.pd", 0.015, 1)        # transducer 2's own pulse: ramp 2 x 10 ms > 15 ms
    found = protocol_issues(m)
    assert [i.transducer for i in found] == [1] and "transducer 2" in found[0].message


def test_run_and_submit_stop_before_matlab(schema, prestus_root, tmp_path, monkeypatch):
    pytest.importorskip("PyQt6")
    from PyQt6.QtWidgets import QApplication, QMessageBox
    from prestus_nexus.session import Session
    from prestus_nexus.ui.main_window import RUN, MainWindow
    app = QApplication.instance() or QApplication([])  # noqa: F841
    shown = []
    monkeypatch.setattr(QMessageBox, "warning", lambda _p, title, text, *a, **k: shown.append((title, text)))
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: QMessageBox.StandardButton.No)
    m = _model(schema, timing__pulse_ramp_dur=15)
    m.set("platform", "slurm")
    m.save(tmp_path / "config_r.yaml")
    window = MainWindow(m, Session(tmp_path / "s.yaml"), prestus_root)
    page = window._page(RUN)
    started = []
    monkeypatch.setattr(page, "_start", lambda *a, **k: started.append(a))
    monkeypatch.setattr(page, "write_launcher", lambda *a, **k: started.append("launcher"))
    page.scheduler = "slurm"
    for task, call in (("Run", page.run), ("Submit", page.submit)):
        shown.clear()
        call()
        assert shown and shown[0][0] == task and "longer than the pulse" in shown[0][1], task
        assert not started, task
    # negative control: a valid ramp reaches the usual Issues-panel question (answered No)
    m.set("timing.pulse_ramp_dur", 0.015)
    shown.clear()
    page.run()
    assert not any("sonication protocol" in t.lower() for _, t in shown)
