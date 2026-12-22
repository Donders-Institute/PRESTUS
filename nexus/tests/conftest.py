import os
import sys
from pathlib import Path

import pytest

NEXUS_DIR = Path(__file__).resolve().parents[1]
PRESTUS_ROOT = NEXUS_DIR.parent
sys.path.insert(0, str(NEXUS_DIR))

from prestus_nexus.schema import Schema  # noqa: E402

# One QApplication for the session, made here as app.py makes it: shared OpenGL contexts and
# a program name. Tests reuse it (QApplication.instance() or ...). Created by a test with an
# empty argument list instead, it aborted the web-view tests that ran after it (Chromium:
# "the program name is not passed to QCoreApplication").
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
try:
    from PyQt6.QtCore import QCoreApplication, Qt
    from PyQt6.QtWidgets import QApplication
    QCoreApplication.setAttribute(Qt.ApplicationAttribute.AA_ShareOpenGLContexts)
    try:
        from PyQt6 import QtWebEngineWidgets  # noqa: F401  (loaded before the application)
    except ImportError:
        pass
    _APP = QApplication.instance() or QApplication([sys.argv[0] or "pytest"])
except ImportError:
    _APP = None


def pytest_collection_modifyitems(config, items):
    """Skip tests marked posix on Windows: their stand-in programs are shell scripts."""
    if os.name != "nt":
        return
    skip = pytest.mark.skip(reason="POSIX only: shell-script stand-ins or the Linux cluster layout")
    for item in items:
        if "posix" in item.keywords:
            item.add_marker(skip)


@pytest.fixture(scope="session")
def prestus_root() -> Path:
    return PRESTUS_ROOT


@pytest.fixture(scope="session")
def schema(prestus_root) -> Schema:
    return Schema(prestus_root / "config" / "config_default.yaml")


def _delete_leftover_windows() -> None:
    """Delete the top-level widgets tests created and left behind. Alive, a later
    app.setStyleSheet repolishes them and Python's shutdown destroys them after the
    QApplication: both crashed the process (segfault / bus error). Qt's own windows (tooltip
    label, popups) are not Python-created and are kept."""
    try:
        from PyQt6 import sip
        from PyQt6.QtCore import QCoreApplication, QEvent
        from PyQt6.QtWidgets import QApplication
    except ImportError:
        return
    app = QApplication.instance()
    if not isinstance(app, QApplication):
        return
    for w in app.topLevelWidgets():
        if sip.ispycreated(w) and not sip.isdeleted(w):
            w.hide()                     # not close(): closeEvent may ask or save
            w.deleteLater()
    QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    app.processEvents()


@pytest.fixture(autouse=True)
def _fresh_cluster_installs():
    """Each test starts with no cluster SimNIBS installs known and no SSH host (a window
    sets simnibs.remote_host; a scan fills the registry): no state carries between tests."""
    from prestus_nexus import simnibs as sn
    saved = dict(sn._REMOTE), set(sn._SCANNED), sn.remote_host
    sn._REMOTE.clear()
    sn._SCANNED.clear()
    yield
    sn._REMOTE.clear()
    sn._REMOTE.update(saved[0])
    sn._SCANNED.clear()
    sn._SCANNED.update(saved[1])
    sn.remote_host = saved[2]


@pytest.fixture(scope="module", autouse=True)
def _no_leftover_windows():
    """Each test module starts without the previous modules' windows."""
    yield
    _delete_leftover_windows()


def pytest_sessionfinish(session, exitstatus):
    _delete_leftover_windows()


@pytest.fixture(autouse=True)
def _fresh_caches(monkeypatch, tmp_path_factory):
    """Each test sees the file system as it is now, and nothing is cached outside tmp."""
    from prestus_nexus import checks, outputs, yamlio
    checks.clear_status_cache()
    yamlio._FILE_CACHE.clear()
    outputs._TEXT_CACHE.clear()
    monkeypatch.setenv("PRESTUS_NEXUS_CACHE", str(tmp_path_factory.mktemp("nexus_cache")))


_HOST_SCHEDULER = None


@pytest.fixture(autouse=True)
def _no_host_scheduler(monkeypatch):
    """Tests see no SLURM/qsub, whatever the host has: on a cluster node sbatch is on PATH,
    and 'Run on: auto' would then submit real jobs instead of the local path a test expects.
    Tests that need a scheduler patch it themselves (their monkeypatch wins)."""
    global _HOST_SCHEDULER
    from prestus_nexus import jobs
    if _HOST_SCHEDULER is None:
        _HOST_SCHEDULER = jobs.scheduler          # the real detection, for its own test
    monkeypatch.setattr(jobs, "scheduler", lambda: None)


@pytest.fixture(autouse=True)
def _no_mounted_shares(monkeypatch):
    """Tests see no Donders file-server shares mounted, whatever this computer has: the
    run page adds them as folder mappings, and the demo would go to a mounted cluster home.
    Tests that need mounts patch remote.mounted_shares themselves (their monkeypatch wins)."""
    from prestus_nexus import remote
    monkeypatch.setattr(remote, "mounted_shares", lambda max_age=10.0: [])


@pytest.fixture(autouse=True)
def _no_modal_dialogs(monkeypatch):
    """Offscreen, a modal dialog would block forever: fail instead.

    Tests that expect a dialog patch it themselves (their monkeypatch wins).
    """
    try:
        from PyQt6.QtWidgets import QMessageBox
    except ImportError:
        return

    def unexpected(*args, **kwargs):
        pytest.fail(f"unexpected dialog: {args[1:3]}")
    for name in ("information", "warning", "critical", "question"):
        monkeypatch.setattr(QMessageBox, name, unexpected)
