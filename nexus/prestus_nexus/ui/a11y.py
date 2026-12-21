"""Accessibility helpers: names that screen readers announce, and links the keyboard can reach.

Qt reads a widget's tooltip as its accessible *description*, not its name, so an input
beside a QLabel, or an icon-only button, is announced without a name unless it is given one.
"""

from __future__ import annotations

from PyQt6.QtCore import Qt
from PyQt6.QtWidgets import (QAbstractButton, QAbstractSpinBox, QComboBox, QLabel, QLineEdit,
                             QPlainTextEdit, QTextEdit, QWidget)

FOCUSABLE = (QAbstractButton, QAbstractSpinBox, QComboBox, QLineEdit, QPlainTextEdit, QTextEdit)


def name(widget: QWidget, text: str) -> QWidget:
    """Give `widget`, and the inputs inside a composite editor, the accessible name `text`
    (an inner input with a name of its own, e.g. a ‘Browse…’ button, keeps it)."""
    plain = " ".join(str(text).split())
    widget.setAccessibleName(plain)
    for child in widget.findChildren(QWidget):
        if isinstance(child, FOCUSABLE) and not child.accessibleName():
            if isinstance(child, QAbstractButton) and child.text().strip():
                continue                                  # a labelled button: its text is its name
            child.setAccessibleName(plain)
    return widget


def keyboard_links(label: QLabel) -> QLabel:
    """Let Tab reach the links in `label` and Enter follow them (QLabel links are
    mouse-only by default); keeps the label's text selectable as before."""
    flags = label.textInteractionFlags()
    label.setTextInteractionFlags(flags | Qt.TextInteractionFlag.LinksAccessibleByMouse
                                  | Qt.TextInteractionFlag.LinksAccessibleByKeyboard)
    return label
