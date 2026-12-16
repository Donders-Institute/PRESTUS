"""The ● after a field's name that marks a changed value, with its own tooltip.

A QLabel shows one tooltip for its whole text (the field's help), so the dot is an inline link:
while the pointer is on it, the label's tooltip event shows the dot's text instead."""

from __future__ import annotations

from PyQt6.QtCore import QEvent, QObject
from PyQt6.QtWidgets import QLabel, QToolTip

from . import style

HREF = "changed-dot"
MAX_SHOWN = 60      # characters of the default shown in the tooltip


def dot_html() -> str:
    """The dot's markup: a link, so the label reports when the pointer is on it."""
    return f"<a href='{HREF}' style='color:{style.active()['accent']}; text-decoration:none;'>●</a>"


def dot_tip(baseline_text: str) -> str:
    """baseline_text: the value the field has when not set ('' if empty); a long one is cut."""
    text = " ".join(baseline_text.split()) or "empty"
    if len(text) > MAX_SHOWN:
        text = text[:MAX_SHOWN - 1] + "…"
    return f"Changed from the default ({text})"


class _DotTip(QObject):
    """Event filter: the label's tooltip shows the dot's text while the pointer is on the dot."""

    def __init__(self, label: QLabel):
        super().__init__(label)
        self.label = label
        self.hovered = ""
        label.linkHovered.connect(self._hover)

    def _hover(self, link: str) -> None:
        self.hovered = link

    def eventFilter(self, obj, event) -> bool:      # noqa: N802 (Qt name)
        if event.type() == QEvent.Type.ToolTip and self.hovered == HREF:
            QToolTip.showText(event.globalPos(), getattr(self.label, "_dot_tip", ""), self.label)
            return True
        return False


def set_dot_tip(label: QLabel, baseline_text: str) -> None:
    """Set the tooltip of label's ● (installs the event filter on first use)."""
    if getattr(label, "_dot_filter", None) is None:
        label._dot_filter = _DotTip(label)
        label.installEventFilter(label._dot_filter)
    label._dot_tip = dot_tip(baseline_text)
