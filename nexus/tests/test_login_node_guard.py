"""No MATLAB runs on a cluster login node: Run, scripts started from the Run tab (k-Wave
drive check, Localite ingestion, partial runs) and study runs are refused where a scheduler
is on PATH but the Nexus is not inside a job; inside a job or without a scheduler they go on.
Submit is not guarded (its MATLAB only submits)."""

from __future__ import annotations

import pytest

from prestus_nexus import jobs


@pytest.mark.parametrize("sched, env, expected", [
    ("slurm", {}, True),                                  # login node
    ("qsub", {}, True),
    ("slurm", {"SLURM_JOB_ID": "123"}, False),           # interactive job (srun, salloc)
    ("qsub", {"PBS_JOBID": "9.host"}, False),
    ("slurm", {"SLURM_JOB_ID": ""}, True),                # empty value: not inside a job
    (None, {}, False),                                    # laptop: no scheduler
    (None, {"SLURM_JOB_ID": "123"}, False),
])
def test_on_login_node(monkeypatch, sched, env, expected):
    monkeypatch.setattr(jobs, "scheduler", lambda: sched)
    assert jobs.on_login_node(env) is expected


@pytest.fixture
def window(schema, prestus_root, tmp_path):
    pytest.importorskip("PyQt6")
    from PyQt6.QtWidgets import QApplication

    from prestus_nexus.model import ConfigModel
    from prestus_nexus.session import Session
    from prestus_nexus.ui.main_window import MainWindow
    app = QApplication.instance() or QApplication([])  # noqa: F841
    m = ConfigModel(schema)
    m.save(tmp_path / "config_p.yaml")
    w = MainWindow(m, Session(tmp_path / "s.yaml"), prestus_root)
    yield w
    from prestus_nexus.ui.main_window import RUN
    p = w._page(RUN)
    p.jobs_timer.stop()
    p.progress_timer.stop()


def _entry_points(window, tmp_path):
    """(name, call, stub, stop) per guarded entry point; stub is the first step after the
    guard, patched to record that the call got past it and to return stop, which ends it."""
    from prestus_nexus.ui.main_window import RUN, STUDY
    run, study = window._page(RUN), window._page(STUDY)
    script = tmp_path / "s.m"
    script.write_text("disp(1)\n")
    return [("Run", run.run, (run, "_protocol_blocks"), True),
            ("run_script", lambda: run.run_script("k-Wave drive check", script), (run, "_ready"), False),
            ("Study run", study.run_study, (study, "write_launcher"), None)]


@pytest.mark.parametrize("login", [True, False])
def test_entry_points_refuse_on_login_node(window, tmp_path, monkeypatch, login):
    from PyQt6.QtWidgets import QMessageBox

    from prestus_nexus.ui import run_page
    monkeypatch.setattr(run_page.hpc_jobs, "on_login_node", lambda environ=None: login)
    for name, call, (obj, attr), stop in _entry_points(window, tmp_path):
        warned, passed = [], []
        monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: warned.append(str(a[2])))
        monkeypatch.setattr(obj, attr, lambda *a, _s=stop, **k: passed.append(1) or _s)
        monkeypatch.setattr(window._page("__run__"), "_start",
                            lambda *a, **k: pytest.fail(f"{name}: MATLAB started"))
        call()
        if login:
            assert passed == [], f"{name} went past the guard on a login node"
            assert len(warned) == 1 and "login node" in warned[0], f"{name}: {warned}"
        else:
            assert passed, f"{name} was refused outside a login node (negative control)"
            assert not any("login" in str(w) for w in warned)
