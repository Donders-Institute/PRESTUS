"""QuickStart › Infrastructure: where runs go (this computer or a cluster over SSH), kept in
step with the Run tab, and the SimNIBS scan of the cluster after Connect… or when a config
names a SimNIBS folder this computer does not have."""

import os
import stat
import sys
import time

import pytest

from prestus_nexus import simnibs as sn
from prestus_nexus.model import ConfigModel

CLUSTER_BIN = "/home/u/envs/s46/bin"
FAKE_SSH = f"""case "$*" in
  *ControlMaster=yes*) exit 0 ;;
  *" -O "*) exit 0 ;;
esac
if [ -n "$SCAN_FAIL" ]; then echo "Permission denied (publickey)." >&2; exit 255; fi
printf 'simnibs\\t{CLUSTER_BIN}\\t4.6.0\\t/home/u/envs/s46/lib/simnibs\\t0\\n'
echo simnibs-scan-done
"""


def _wait_until(app, cond, timeout=10.0):
    t0 = time.monotonic()
    while not cond() and time.monotonic() - t0 < timeout:
        app.processEvents()
        time.sleep(0.01)
    return cond()


def _window(schema, prestus_root, tmp_path, monkeypatch, session_values=None, **config):
    """A window on a saved study in its own folder and settings file, with a fake ssh on PATH
    (connect succeeds; the scan finds one SimNIBS 4.6.0 install at CLUSTER_BIN, or fails with
    SCAN_FAIL set). A layered study gets subject 1 and a T1, so the SimNIBS checks run."""
    tmp_path = tmp_path / f"w{len(list(tmp_path.glob('w*')))}"
    tmp_path.mkdir()
    pytest.importorskip("PyQt6")
    from PyQt6.QtWidgets import QApplication

    from prestus_nexus.session import Session
    from prestus_nexus.ui.main_window import RUN, START, MainWindow
    app = QApplication.instance() or QApplication([])
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir(exist_ok=True)
    ssh = bin_dir / "ssh"
    ssh.write_text("#!/bin/sh\n" + FAKE_SSH)
    ssh.chmod(ssh.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", f"{bin_dir}:{os.environ['PATH']}")
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path / "cfg"))
    m = ConfigModel(schema)
    if config.get("simulation__medium") == "layered":
        anat = tmp_path / "anat"
        anat.mkdir()
        (anat / "sub-001_T1w.nii.gz").write_bytes(b"")
        config = {"subject_id": 1, "path__anat": str(anat), "path__sim": str(tmp_path / "sim"), **config}
    for k, v in config.items():
        m.set(k.replace("__", "."), v)
    m.save(tmp_path / "config_i.yaml")
    session = Session(tmp_path / "s.yaml")
    for k, v in (session_values or {}).items():
        session.set(k, v)
    window = MainWindow(m, session, prestus_root)
    return app, window, window.pages[START], window.pages[RUN]


# Tests that run the fake ssh: it is a POSIX shell script on a ':'-separated PATH, which
# Windows can neither run nor find (the runner's own ssh.exe answers instead).
uses_fake_ssh = pytest.mark.skipif(sys.platform == "win32", reason="fake ssh is a POSIX shell script")


def _ssh_on(start, host="me@login"):
    start.infra_ssh.setChecked(True)
    start.infra_host.setText(host)
    start.infra_host.editingFinished.emit()


def test_card_and_run_tab_hold_the_same_settings(schema, prestus_root, tmp_path, monkeypatch):
    app, window, start, run = _window(schema, prestus_root, tmp_path, monkeypatch)
    start.refresh()
    assert start.infra_local.isChecked() and start.infra_ssh_row.isHidden()
    assert start.infra_note.text() == "Runs go to this computer."

    start.infra_ssh.setChecked(True)                         # card -> Run tab and session
    assert run.remote_toggle.isChecked() and window.session.get("remote_enabled") is True
    assert not start.infra_ssh_row.isHidden() and not start.infra_connect.isEnabled()
    assert "login host" in start.infra_note.text()
    start.infra_host.setText("me@login")
    start.infra_host.editingFinished.emit()
    assert run.r_host.text() == "me@login" and window.session.get("remote_host") == "me@login"
    assert start.infra_connect.isEnabled() and "Connect…" in start.infra_note.text()

    run.remote_toggle.setChecked(False)                      # Run tab -> card
    start.refresh()
    assert start.infra_local.isChecked() and start.infra_ssh_row.isHidden()
    run.r_host.setText("other@cluster")
    run.remote_toggle.setChecked(True)
    start.refresh()
    assert start.infra_ssh.isChecked() and start.infra_host.text() == "other@cluster"
    window.dirty = False
    window.close()


@uses_fake_ssh
def test_connect_scans_the_cluster(schema, prestus_root, tmp_path, monkeypatch):
    app, window, start, run = _window(schema, prestus_root, tmp_path, monkeypatch)
    _ssh_on(start)
    assert not window.cluster_scan.running()                 # no cluster SimNIBS folder: no scan yet
    start.infra_connect.click()
    assert _wait_until(app, lambda: sn.was_scanned("me@login")), run.log.toPlainText()
    _wait_until(app, lambda: not window.cluster_scan.running())
    assert run.connected_host == "me@login"
    assert "Connected to me@login." in start.infra_note.text()
    assert "1 SimNIBS install known there." in start.infra_note.text()
    assert [str(i.bin) for i in sn.remote_installs("me@login")] == [CLUSTER_BIN]
    assert CLUSTER_BIN in str(window.session.get("simnibs_remote_installs"))   # kept for later sessions
    assert window.simnibs_panel.scanner is window.cluster_scan                 # one scanner, two buttons
    assert window.dirty is False                             # a scan edits no setting
    window.close()


@uses_fake_ssh
def test_cluster_simnibs_folder_is_scanned_once(schema, prestus_root, tmp_path, monkeypatch):
    local_bin = tmp_path / "simnibs_local"
    local_bin.mkdir()
    # negative controls: a local folder, and a cluster folder without a host, start no scan
    app, window, start, run = _window(schema, prestus_root, tmp_path, monkeypatch,
                                      simulation__medium="layered", startup__simnibs_bin_path=str(local_bin))
    _ssh_on(start)
    assert not window.cluster_scan.running() and not window._scan_tried
    window.dirty = False
    window.close()

    app, window, start, run = _window(schema, prestus_root, tmp_path, monkeypatch,
                                      simulation__medium="layered", startup__simnibs_bin_path=CLUSTER_BIN)
    assert not window.cluster_scan.running() and not window._scan_tried       # no host yet
    _ssh_on(start)                                           # the host decides: scan, once
    assert window._scan_tried == {"me@login"}
    assert _wait_until(app, lambda: sn.was_scanned("me@login"))
    _wait_until(app, lambda: not window.cluster_scan.running())
    window._refresh_issues()
    assert not window.cluster_scan.running()                 # scanned: not again
    assert not [i for i in window.issues if i.path == "startup.simnibs_bin_path"
                and i.level in ("warning", "error")]         # the cluster install is known now
    window.dirty = False
    window.close()


@uses_fake_ssh
def test_failed_scan_is_reported_and_not_repeated(schema, prestus_root, tmp_path, monkeypatch):
    monkeypatch.setenv("SCAN_FAIL", "1")
    app, window, start, run = _window(schema, prestus_root, tmp_path, monkeypatch,
                                      simulation__medium="layered", startup__simnibs_bin_path=CLUSTER_BIN)
    _ssh_on(start)
    assert _wait_until(app, lambda: window.cluster_scan.ok is False)
    assert "Could not look for SimNIBS installs on me@login" in start.infra_note.text()
    assert start.infra_note.text().count("Connect…") == 1    # one login hint, not two
    assert not sn.was_scanned("me@login")
    window._refresh_issues()
    assert not window.cluster_scan.running()                 # tried once in this window
    assert any("Not checked on me@login yet" in i.message for i in window.issues
               if i.path == "startup.simnibs_bin_path")
    monkeypatch.delenv("SCAN_FAIL")
    window.simnibs_panel.scan_cluster()                      # Scan cluster: the manual retry
    assert _wait_until(app, lambda: sn.was_scanned("me@login"))
    _wait_until(app, lambda: not window.cluster_scan.running())
    window.dirty = False
    window.close()


def test_window_knows_the_host_and_earlier_scans_at_start(schema, prestus_root, tmp_path, monkeypatch):
    """Checks see the SSH host and the saved scan before any Medium page is opened."""
    saved = {"me@login": [sn.Install(sn.PurePosixPath(CLUSTER_BIN), "4.6.0", None, host="me@login").to_dict()]}
    app, window, start, run = _window(
        schema, prestus_root, tmp_path, monkeypatch,
        session_values={"remote_enabled": True, "remote_host": "me@login", "simnibs_remote_installs": saved},
        simulation__medium="layered", startup__simnibs_bin_path=CLUSTER_BIN)
    assert sn.remote_host() == "me@login"
    assert sn.was_scanned("me@login") and not window._scan_tried    # known: no scan at start
    start.refresh()
    assert "1 SimNIBS install known on me@login." in start.infra_note.text()
    window.dirty = False
    window.close()
