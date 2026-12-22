"""Folder mappings for submitting over SSH (Run › Submit over SSH), and the dialog that stops
a submit whose config paths have no cluster form (remote.classify_paths) or are missing on
the host (remote.run_host_check)."""

from __future__ import annotations

import html

from PyQt6.QtCore import pyqtSignal
from PyQt6.QtWidgets import (QAbstractItemView, QHBoxLayout, QHeaderView, QMessageBox, QPushButton,
                             QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget)

from .. import remote as rmt


class PathMapEditor(QWidget):
    """An editable list of (folder on this computer, the same folder on the cluster). The
    longest matching folder translates a path (RemoteHost.to_remote)."""

    changed = pyqtSignal()

    def __init__(self, rows: list[tuple[str, str]] | None = None, parent: QWidget | None = None):
        super().__init__(parent)
        v = QVBoxLayout(self)
        v.setContentsMargins(0, 0, 0, 0)
        self.table = QTableWidget(0, 2)
        self.table.setHorizontalHeaderLabels(["On this computer", "On the cluster"])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setToolTip("Each config path under a folder on the left is sent to the cluster "
                              "under the folder on the right; the longest matching folder wins.")
        self.table.itemChanged.connect(lambda _i: self.changed.emit())
        v.addWidget(self.table)
        row = QHBoxLayout()
        self.b_add = QPushButton("Add")
        self.b_add.clicked.connect(lambda: self._add_and_edit())
        self.b_remove = QPushButton("Remove")
        self.b_remove.clicked.connect(self.remove_selected)
        row.addWidget(self.b_add)
        row.addWidget(self.b_remove)
        self.suggestion = (rmt.suggested_mappings() or [None])[0]
        self.b_suggest = QPushButton()
        if self.suggestion:
            local, remote = self.suggestion
            self.b_suggest.setText(f"Add {local} → {remote}")
            self.b_suggest.setToolTip("Donders cluster: every project drive mounted here is "
                                      f"{remote}/<project number> there.")
            self.b_suggest.clicked.connect(lambda: self.add_row(local, remote))
        self.b_suggest.setVisible(self.suggestion is not None)
        row.addWidget(self.b_suggest)
        row.addStretch(1)
        v.addLayout(row)
        for local, remote in rows or []:
            self.add_row(local, remote)
        self._fit()

    def rows(self) -> list[tuple[str, str]]:
        """The complete rows, trimmed (a row missing either side is ignored)."""
        out = []
        for i in range(self.table.rowCount()):
            cells = [self.table.item(i, c) for c in (0, 1)]
            local, remote = (c.text().strip() if c is not None else "" for c in cells)
            if local and remote:
                out.append((local, remote))
        return out

    def has(self, local: str, remote: str) -> bool:
        return (local.rstrip("/\\"), remote.rstrip("/")) in \
            {(a.rstrip("/\\"), b.rstrip("/")) for a, b in self.rows()}

    def add_row(self, local: str = "", remote: str = "") -> int:
        """Add a row (not when the same mapping is there already); its index."""
        if local and remote and self.has(local, remote):
            return -1
        self.table.blockSignals(True)
        i = self.table.rowCount()
        self.table.insertRow(i)
        self.table.setItem(i, 0, QTableWidgetItem(local))
        self.table.setItem(i, 1, QTableWidgetItem(remote))
        self.table.blockSignals(False)
        self._fit()
        self.changed.emit()
        return i

    def _add_and_edit(self) -> None:
        i = self.add_row()
        self.table.setCurrentCell(i, 0)
        self.table.editItem(self.table.item(i, 0))

    def remove_selected(self) -> None:
        for i in sorted({ix.row() for ix in self.table.selectedIndexes()}, reverse=True):
            self.table.removeRow(i)
        self._fit()
        self.changed.emit()

    def _fit(self) -> None:
        """Show every row (one to six) without a scroll bar."""
        rows = max(1, min(self.table.rowCount(), 6))
        h = self.table.horizontalHeader().sizeHint().height() + 2 * self.table.frameWidth()
        self.table.setFixedHeight(h + rows * self.table.verticalHeader().defaultSectionSize())


def path_problem_box(parent: QWidget | None, title: str, intro: str,
                     rows: list[tuple[str, str, str]], footer: str = "",
                     offer: tuple[str, str] | None = None,
                     actions: list[str] | None = None) -> QMessageBox:
    """A dialog that stops a submit: one entry per (key, value, how to fix it). With offer,
    a button adds that folder mapping (box.add_button; clickedButton() tells); each of
    `actions` adds a button too (box.action_buttons[label]). No way to submit from here
    as the config stands: the user fixes the paths, or picks a button that does."""
    box = QMessageBox(parent)
    box.setIcon(QMessageBox.Icon.Warning)
    box.setWindowTitle(title)
    box.setText(intro)
    items = "".join(
        f"<li><b>{html.escape(k)}</b>: <code>{html.escape(str(v))}</code>"
        f"<br><span style='color:#777'>{html.escape(fix)}</span></li>" for k, v, fix in rows[:12])
    more = f"<p>… and {len(rows) - 12} more.</p>" if len(rows) > 12 else ""
    box.setInformativeText(f"<ul style='margin-left:-20px'>{items}</ul>{more}"
                           + (f"<p>{html.escape(footer)}</p>" if footer else ""))
    box.add_button = None
    if offer:
        box.add_button = box.addButton(f"Add {offer[0]} → {offer[1]} and check again",
                                       QMessageBox.ButtonRole.AcceptRole)
    box.action_buttons = {label: box.addButton(label, QMessageBox.ButtonRole.AcceptRole)
                          for label in actions or []}
    box.addButton("Close" if offer is None and not actions else "Cancel", QMessageBox.ButtonRole.RejectRole)
    return box
