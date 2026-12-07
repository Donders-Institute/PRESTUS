"""Transducer selector of the pages that show the Viewer's transducer (Beam axis, 3D).

The Viewer (PlacementPage) keeps the selection; a pick here selects there too, so the window
has one current transducer (MainWindow.set_current_transducer)."""

from __future__ import annotations

from PyQt6.QtCore import Qt, pyqtSignal
from PyQt6.QtWidgets import QComboBox, QHBoxLayout, QLabel, QWidget


class TransducerPicker(QWidget):
    """'Transducer [Transducer k ▾]', hidden with one transducer. ``picked`` is emitted after
    the Viewer has switched to the transducer chosen here."""

    picked = pyqtSignal(int)

    def __init__(self, viewer, tooltip: str, parent: QWidget | None = None):
        super().__init__(parent)
        self.v = viewer
        row = QHBoxLayout(self)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(6)
        row.addWidget(QLabel("Transducer"))
        self.combo = QComboBox()
        self.combo.setToolTip(tooltip)
        self.combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToContents)
        self.combo.setMinimumContentsLength(len("Transducer 10"))     # never clipped
        self.combo.currentIndexChanged.connect(self._chosen)
        row.addWidget(self.combo)

    def fill(self) -> None:
        """List the transducers and show the Viewer's."""
        m = self.v.model
        n = m.n_transducers
        self.combo.blockSignals(True)
        self.combo.clear()
        for i in range(n):
            self.combo.addItem(f"Transducer {i + 1}")
            self.combo.setItemData(i, m.transducer_tooltip(i), Qt.ItemDataRole.ToolTipRole)
        self.combo.setCurrentIndex(min(self.v.ti, n - 1))
        self.combo.blockSignals(False)
        self.setVisible(n > 1)

    def _chosen(self, index: int) -> None:
        if index < 0 or index == self.v.ti:
            return
        self.v.show_transducer(index)
        self.picked.emit(index)
