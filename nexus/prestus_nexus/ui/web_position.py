"""Keep a QWebEngineView's screen position current while its ancestors move.

Chromium places a page's popups (a <select>'s option list, date pickers) from the view's
screen position. Qt WebEngine (6.x) renders the page in a QQuickWidget inside the view and
refreshes that position only when the QQuickWidget itself, or the top-level window, moves
(QQuickWidgetPrivate::updatePosition on QEvent::Move, then the delegate item's
onWindowPosChanged). A scroll area scrolling, or a card above unfolding, moves an ancestor
instead: Chromium keeps the old position and the popup opens where the control was before,
offset by the scroll distance.

follow_position(view) watches every ancestor of the view for moves and then sends the
view's child widgets a move event, which makes the QQuickWidget re-read its screen position.
"""

from __future__ import annotations

from PyQt6.QtCore import QEvent, QObject
from PyQt6.QtGui import QMoveEvent
from PyQt6.QtWidgets import QApplication, QWidget

_TRIGGERS = (QEvent.Type.Move, QEvent.Type.Show)


class _PositionFollower(QObject):
    def __init__(self, view: QWidget):
        super().__init__(view)
        self.view = view
        self._watched: list[QWidget] = []
        view.installEventFilter(self)           # ParentChange: the view put into a layout later
        self.watch()

    def watch(self) -> None:
        """Watch the view's current ancestors (again after a reparent)."""
        for w in self._watched:
            try:
                w.removeEventFilter(self)
            except RuntimeError:  # best-effort: the ancestor is already deleted, nothing to unwatch
                pass
        self._watched = []
        p = self.view.parentWidget()
        while p is not None:
            p.installEventFilter(self)
            self._watched.append(p)
            p = p.parentWidget()

    def eventFilter(self, obj, event) -> bool:
        t = event.type()
        if t == QEvent.Type.ParentChange:
            self.watch()
            self.nudge()
        elif t in _TRIGGERS:
            self.nudge()
        return False

    def nudge(self) -> None:
        """Send the view's child widgets (the WebEngine QQuickWidget) a move event."""
        if not self.view.isVisible():
            return
        for w in self.view.findChildren(QWidget):
            QApplication.sendEvent(w, QMoveEvent(w.pos(), w.pos()))


def follow_position(view: QWidget) -> None:
    """Keep `view` (a QWebEngineView) told of its screen position; once per view."""
    if view.property("_prestus_follows_position"):
        return
    view.setProperty("_prestus_follows_position", True)
    view._position_follower = _PositionFollower(view)
