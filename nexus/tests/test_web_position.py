"""Web views keep their screen position when an ancestor moves (web_position.follow_position).

Chromium places <select> popups from the position of the view's inner QQuickWidget
(its offscreen QQuickWindow). Scrolling a scroll area moves an ancestor, not that widget:
without follow_position the window position goes stale (negative control), with it the
position follows the scroll. Both Nexus web views (charm report card, Results report) use it.
"""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest  # noqa: E402

pytest.importorskip("PyQt6.QtWebEngineWidgets")
from PyQt6.QtWebEngineWidgets import QWebEngineView  # noqa: E402,F401  (before QApplication)
from PyQt6.QtCore import QPoint  # noqa: E402
from PyQt6.QtQuickWidgets import QQuickWidget  # noqa: E402
from PyQt6.QtWidgets import QApplication, QLabel, QScrollArea, QVBoxLayout, QWidget  # noqa: E402

from prestus_nexus.ui.web_position import follow_position  # noqa: E402


_KEEP = []


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication(["test"])   # Chromium needs a program name


def _scrolled_view(follow: bool):
    """A web view below a tall label in a scroll area, scrolled down by 300 px."""
    scroll = QScrollArea()
    scroll.setWidgetResizable(True)
    scroll.resize(600, 400)
    content = QWidget()
    lay = QVBoxLayout(content)
    spacer = QLabel("above")
    spacer.setFixedHeight(600)
    lay.addWidget(spacer)
    web = QWebEngineView()
    web.setFixedHeight(300)
    lay.addWidget(web)
    if follow:
        follow_position(web)
    scroll.setWidget(content)
    scroll.show()
    web.setHtml("<select><option>a</option><option>b</option></select>")
    QApplication.processEvents()
    quick = web.findChild(QQuickWidget)
    assert quick is not None and quick.quickWindow() is not None
    before = quick.mapToGlobal(QPoint(0, 0))
    scroll.verticalScrollBar().setValue(300)
    QApplication.processEvents()
    now = quick.mapToGlobal(QPoint(0, 0))
    assert now.y() == before.y() - 300               # the widget did move on screen
    return scroll, quick, now


@pytest.mark.parametrize("follow", [True, False])
def test_scroll_updates_view_position(app, follow):
    scroll, quick, now = _scrolled_view(follow)
    try:
        current = quick.quickWindow().position() == now
        assert current is follow                     # False without follow_position: the bug
    finally:
        scroll.hide()
        _KEEP.append(scroll)        # deleting a web view mid-session crashed teardown


def test_nexus_web_views_follow_position():
    """Every QWebEngineView the Nexus builds is passed to follow_position."""
    import re
    from pathlib import Path
    ui = Path(__file__).resolve().parents[1] / "prestus_nexus" / "ui"
    for f in ui.glob("*.py"):
        src = f.read_text(encoding="utf-8")
        for m in re.finditer(r"(\S+)\s*=\s*QWebEngineView\(", src):
            assert re.search(rf"follow_position\({re.escape(m.group(1))}\)", src), \
                f"{f.name}: {m.group(1)} is not passed to follow_position"
