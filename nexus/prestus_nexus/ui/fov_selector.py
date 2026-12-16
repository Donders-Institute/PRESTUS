"""Whole head or partial acoustic FOV: one selector for grid.acoustic_fov_diameter_mm and
grid.acoustic_fov_length_mm (rules in fov.py). Shown at the top of the Solver tab's
Simulation grid card and in the Placement Viewer's View menu; both read and write the two
keys of the model, so neither holds state of its own."""

from __future__ import annotations

from PyQt6.QtCore import QSize, Qt, pyqtSignal
from PyQt6.QtGui import QIcon
from PyQt6.QtWidgets import QButtonGroup, QFrame, QHBoxLayout, QLabel, QToolButton, QVBoxLayout, QWidget

from .. import fov
from . import icons, style


class FovSelector(QWidget):
    """Two-button choice: Whole head | Partial FOV, with what the choice means below it (on
    the card) and a warning when a config sets only one size (PRESTUS then runs the whole
    head). compact: buttons only, for a menu row."""

    changed = pyqtSignal()

    def __init__(self, model, parent: QWidget | None = None, compact: bool = False):
        super().__init__(parent)
        self.model = model
        self.compact = compact
        v = QVBoxLayout(self)
        v.setContentsMargins(0, 0, 0, 0 if compact else 6)
        v.setSpacing(4)
        row = QHBoxLayout()
        row.setSpacing(8)
        if not compact:
            self.title = QLabel("Acoustic field of view")
            self.title.setObjectName("FieldLabel")
            row.addWidget(self.title)
        self.box = QFrame()
        self.box.setObjectName("Segmented")
        seg = QHBoxLayout(self.box)
        seg.setContentsMargins(2, 2, 2, 2)
        seg.setSpacing(2)
        self.group = QButtonGroup(self)
        self.group.setExclusive(True)
        self.buttons: dict[str, QToolButton] = {}
        for choice in fov.CHOICES:
            b = QToolButton(text=fov.LABELS[choice])
            b.setCheckable(True)
            b.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
            b.setIconSize(QSize(18, 18))
            b.setToolTip(fov.NOTES[choice])
            b.setAccessibleName(f"Acoustic FOV: {fov.LABELS[choice]}")
            b.clicked.connect(lambda _=False, c=choice: self._picked(c))
            self.group.addButton(b)
            seg.addWidget(b)
            self.buttons[choice] = b
        row.addWidget(self.box)
        row.addStretch(1)
        v.addLayout(row)
        self.note = QLabel()
        self.note.setObjectName("CardSub")
        self.note.setWordWrap(True)
        v.addWidget(self.note)
        self.restyle()
        self.refresh()

    def restyle(self) -> None:
        c = style.active()
        self.box.setStyleSheet(
            f"QFrame#Segmented {{ background: {c['surface']}; border: 1px solid {c['line2']}; "
            f"border-radius: 6px; }}"
            f"QFrame#Segmented QToolButton {{ border: none; border-radius: 4px; padding: 3px 10px; "
            f"color: {c['ink2']}; }}"
            f"QFrame#Segmented QToolButton:hover {{ background: {c['surface3']}; }}"
            f"QFrame#Segmented QToolButton:checked {{ background: {c['brand']}; color: white; "
            f"font-weight: 600; }}")
        for choice, b in self.buttons.items():
            ic = QIcon(icons.icon(fov.ICONS[choice], size=18))
            on = icons.icon(fov.ICONS[choice], "#ffffff", 18, "#ffffff")    # on the brand fill
            ic.addPixmap(on.pixmap(18, 18), QIcon.Mode.Normal, QIcon.State.On)
            b.setIcon(ic)

    def current(self) -> str:
        """The choice shown: what PRESTUS runs (a single set size counts as the whole head)."""
        return fov.PARTIAL if fov.model_state(self.model) == fov.PARTIAL else fov.WHOLE_HEAD

    def _picked(self, choice: str) -> None:
        if fov.apply(self.model, choice):
            self.changed.emit()
        self.refresh()

    def refresh(self) -> None:
        cur = self.current()
        for choice, b in self.buttons.items():
            b.blockSignals(True)
            b.setChecked(choice == cur)
            b.blockSignals(False)
        warn = fov.incomplete_note(self.model)
        if warn:
            self.note.setText(f"<span style='color:{style.active()['amber']}'>{warn}</span>")
        else:
            self.note.setText("" if self.compact else fov.NOTES[cur])
        self.note.setVisible(bool(self.note.text()))

    def focus_key(self, path: str, ti: int | None = None) -> None:
        self.buttons[self.current()].setFocus()
