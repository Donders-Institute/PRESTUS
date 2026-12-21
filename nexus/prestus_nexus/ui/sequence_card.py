"""Sonication › Stances and firing: which transducer stances are on at the same time, how the
stances of each step fire (together in sync, or taking turns), and the steps one after another
with a pause between them (sequence.py). One row per step; duration and pause are typed in the
table, how the stances fire in its own column, the pulse timing in a small dialog, positions in
the placement viewer. A stance can repeat in later steps. The strip shows a sequence to scale.
The card says how the design is simulated and why; a sequence's backend (one joint run or a
chain of runs) is a Nexus setting stored per study in the session."""

from __future__ import annotations

from typing import Callable

from PyQt6.QtCore import QPointF, QRectF, Qt, pyqtSignal
from PyQt6.QtGui import QColor, QFontMetricsF, QPainter, QPen
from PyQt6.QtWidgets import (QAbstractItemView, QComboBox, QDialog, QDialogButtonBox, QFormLayout,
                             QFrame, QHBoxLayout, QHeaderView, QLabel, QLineEdit, QMenu, QPushButton,
                             QSizePolicy, QTableWidget, QTableWidgetItem, QToolButton, QVBoxLayout, QWidget)

from .. import sequence as sq
from .. import timing as tm
from ..model import ConfigModel, is_empty
from . import style

COLUMNS = ("Step", "Stances", "How they fire", "Starts at", "Duration", "Pulse timing", "Pause after")
COL_STANCES, COL_MODE, COL_DURATION, COL_TIMING, COL_PAUSE = 1, 2, 4, 5, 6
INTRO = ("Which transducer stances are on at the same time, and how. Stances in one step fire "
         "together (their fields interfere) or take turns (only their heat adds); steps follow "
         "one another with a pause, and each starts from the temperature and thermal dose the "
         "previous ones left. A stance can return in a later step.")
CLOCK_NOTE = ("Together assumes the stances share one clock (one phase-locked system), so their "
              "fields interfere with a fixed phase. Separate, unsynchronised drivers drift in "
              "phase; that is not modelled.")


def _delay(o: float) -> str:
    return "" if o <= sq.TOL else f" +{sq.fmt_s(o)}"


def _stances_text(model: ConfigModel, s: sq.Step, ids: list[int]) -> str:
    """'A (T1) + B (T2)' together; 'A (T1) ⇄ B (T2) +50 ms' taking turns, with each delay."""
    sep = " + " if s.together else " ⇄ " if s.multi else ""
    offs = s.offsets if (s.multi and not s.together and len(s.offsets) == len(s.transducers)) \
        else [0.0] * len(s.transducers)
    return sep.join(f"{sq.stance_letter(ids[ti])} (T{ti + 1}){_delay(o)}"
                    for ti, o in zip(s.transducers, offs))


# the coupling glyph and figures (choice_icons.py) of each way a step's stances fire
MODE_GLYPH = {"together": "coupling_coherent", "pulses": "coupling_async",
              "trains": "coupling_async", "custom": "coupling_async"}
MODE_FIGURES = {"together": ("coupling_wavefronts_coherent", "coupling_traces_coherent"),
                "turns": ("coupling_wavefronts_async", "coupling_traces_async")}


class FiringDiagram(QWidget):
    """One step's stances over time: a row of on-blocks per stance (pulses, or whole pulse
    trains when pulses would be too many to draw), each stance's start delay as a dashed
    line, and the delay at the right. Drawn over two PRIs when every stance starts within
    one PRI, else over two PTRIs."""

    ROW_H = 18
    DELAY_W = 76            # px, right-hand column with each stance's delay
    LABEL_W = 64

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self.p: tm.Protocol | None = None
        self.rows: list[tuple[str, int]] = []         # (label, stance id for the colour)
        self.offsets: list[float] = []
        self.together = False
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self._fit()

    def set_step(self, p: tm.Protocol, rows: list[tuple[str, int]], offsets: list[float],
                 together: bool = False) -> None:
        self.p, self.rows, self.offsets, self.together = p, list(rows), list(offsets), together
        self._fit()
        self.update()

    def _fit(self) -> None:
        lh = QFontMetricsF(self.font()).height()
        self.setFixedHeight(int(6 + max(1, len(self.rows)) * self.ROW_H + 6 + 3 * lh + 8))

    def window(self) -> float:
        """Time span drawn [s]."""
        p, last = self.p, max(self.offsets, default=0.0)
        if p is None or not p.has_pulse:
            return 0.0
        if p.has_train and last + p.pd <= p.pri * (1 + 1e-9):
            return 2 * p.pri
        if p.has_repetition:
            return min(2 * p.ptri, last + p.total_duration_s)
        return last + (p.ptd if p.has_train else p.pd)

    def schedule(self) -> tm.AsyncSchedule | None:
        if self.p is None or len(self.rows) < 1:
            return None
        return tm.AsyncSchedule.build(self.p, "custom", len(self.rows), self.offsets)

    def caption(self) -> str:
        sched, t_win = self.schedule(), self.window()
        if sched is None or not t_win > 0:
            return "No pulse timing yet: set PD and PRI with Pulse timing…"
        levels = {sched.blocks(i, t_win)[1] for i in range(sched.n)}
        what = "pulse trains" if levels == {"trains"} else "pulses"
        if self.together:
            return f"{sq.fmt_s(t_win)} shown, blocks are {what}: all stances fire at the same time, from one clock"
        return f"{sq.fmt_s(t_win)} shown, blocks are {what}: each stance starts after its delay"

    def overlap_note(self) -> str:
        """Stances whose pulses overlap at one frequency: they interfere while both are on."""
        sched = self.schedule()
        if sched is None or self.together or not self.window() > 0:
            return ""
        same = [(i, j) for i, j in sched.overlaps()
                if sched.sources[i].freq_hz == sched.sources[j].freq_hz]
        if not same:
            return ""
        pairs = ", ".join(f"{self.rows[i][0]} and {self.rows[j][0]}" for i, j in same)
        return f"Pulses of {pairs} overlap: they interfere while both are on (timing.overlap_phase)"

    def paintEvent(self, _ev) -> None:  # noqa: N802 (Qt API)
        c = style.active()
        qp = QPainter(self)
        qp.setRenderHint(QPainter.RenderHint.Antialiasing)
        fm = QFontMetricsF(qp.font())
        lh = fm.height()
        x0 = self.LABEL_W + 8.0
        x1 = self.width() - self.DELAY_W - 8.0
        sched, t_win = self.schedule(), self.window()
        y = 6.0
        if sched is not None and t_win > 0 and x1 > x0:
            sx = (x1 - x0) / t_win
            for i, (label, sid) in enumerate(self.rows):
                yr = y + i * self.ROW_H
                qp.setPen(QColor(c["ink2"]))
                qp.drawText(QRectF(0, yr, self.LABEL_W, self.ROW_H),
                            Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter, label)
                qp.setPen(QPen(QColor(c["line2"]), 1))
                qp.drawLine(QPointF(x0, yr + self.ROW_H - 2), QPointF(x1, yr + self.ROW_H - 2))
                col = QColor(style.series(sid))
                for a, b in sched.blocks(i, t_win)[0]:
                    qp.fillRect(QRectF(x0 + a * sx, yr + 3, max(1.5, (b - a) * sx), self.ROW_H - 6), col)
                off = self.offsets[i] if i < len(self.offsets) else 0.0
                if off > sq.TOL and not self.together:
                    pen = QPen(QColor(c["ink3"]), 1, Qt.PenStyle.DashLine)
                    qp.setPen(pen)
                    ym = yr + self.ROW_H / 2
                    xe = x0 + min(off, t_win) * sx
                    qp.drawLine(QPointF(x0, ym), QPointF(xe, ym))
                    qp.drawLine(QPointF(xe, ym - 4), QPointF(xe, ym + 4))
                qp.setPen(QColor(c["ink3"]))
                qp.drawText(QRectF(x1 + 8, yr, self.DELAY_W, self.ROW_H),
                            Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                            "" if self.together else ("0" if off <= sq.TOL else f"+{sq.fmt_s(off)}"))
            yb = y + len(self.rows) * self.ROW_H + 2
            qp.setPen(QColor(c["ink3"]))
            qp.drawText(QRectF(x0, yb, 60, lh), Qt.AlignmentFlag.AlignLeft, "0")
            qp.drawText(QRectF(x1 - 120, yb, 120, lh), Qt.AlignmentFlag.AlignRight, sq.fmt_s(t_win))
            if not self.together:
                qp.drawText(QRectF(x1 + 8, yb, self.DELAY_W, lh), Qt.AlignmentFlag.AlignLeft, "delay")
        cap_y = y + max(1, len(self.rows)) * self.ROW_H + 4 + lh
        qp.setPen(QColor(c["ink3"]))
        for line, colour in ((self.caption(), c["ink3"]), (self.overlap_note(), c["amber"])):
            if line:
                qp.setPen(QColor(colour))
                qp.drawText(QRectF(8, cap_y, self.width() - 16, lh + 2), Qt.AlignmentFlag.AlignLeft,
                            fm.elidedText(line, Qt.TextElideMode.ElideRight, self.width() - 16))
            cap_y += lh
        qp.end()


class DelaysDialog(QDialog):
    """Start delays of one step's stances after the step's start, with the firing diagram."""

    def __init__(self, step: int, s: sq.Step, ids: list[int], offsets: list[float],
                 parent: QWidget | None = None):
        super().__init__(parent)
        self.setWindowTitle(f"Start delays of step {step + 1}")
        self.p = s.protocol
        self.rows = [(f"{sq.stance_letter(ids[ti])} (T{ti + 1})", ids[ti]) for ti in s.transducers]
        v = QVBoxLayout(self)
        intro = QLabel("When each stance starts after the step's start. One stance starts at 0; "
                       f"every delay stays below one {self._window_name()}. Pulses that overlap "
                       "interfere while both are on.")
        intro.setWordWrap(True)
        intro.setObjectName("CardSub")
        v.addWidget(intro)
        form = QFormLayout()
        self.edits: list[QLineEdit] = []
        for (label, _sid), o in zip(self.rows, offsets):
            e = QLineEdit(sq.fmt_s(o))
            e.setToolTip("A duration with a unit: 0, 25 ms, 0.5 s")
            e.textEdited.connect(lambda _t: self._preview())
            self.edits.append(e)
            form.addRow(label, e)
        v.addLayout(form)
        presets = QHBoxLayout()
        presets.addWidget(QLabel("Spread evenly:"))
        n = len(self.rows)
        for mode, text in (("pulses", "PRI/N"), ("trains", "PTRI/N")):
            b = QPushButton(text)
            b.setToolTip(sq.MODE_HELP[mode])
            b.setEnabled(self.p.has_train if mode == "pulses" else self.p.has_repetition)
            b.clicked.connect(lambda _c, m=mode: self._fill(sq.turn_offsets(m, self.p, n)))
            presets.addWidget(b)
        presets.addStretch(1)
        v.addLayout(presets)
        self.diagram = FiringDiagram()
        self.diagram.setMinimumWidth(520)
        v.addWidget(self.diagram)
        self.error = QLabel()
        self.error.setWordWrap(True)
        self.error.setStyleSheet(f"color: {style.active()['red']}")
        v.addWidget(self.error)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        bb.accepted.connect(self._ok)
        bb.rejected.connect(self.reject)
        v.addWidget(bb)
        self.values: list[float] = []
        self._preview()

    def _window_name(self) -> str:
        return "pulse train repetition interval (PTRI)" if self.p.has_repetition else \
            "pulse repetition interval (PRI)"

    def _fill(self, offsets: list[float]) -> None:
        for e, o in zip(self.edits, offsets):
            e.setText(sq.fmt_s(o))
        self._preview()

    def _read(self) -> tuple[list[float] | None, str]:
        out = []
        for e in self.edits:
            t = e.text().strip()
            val = 0.0 if t in ("0", "") else tm.parse_duration(t)
            if val is None:
                return None, f"Cannot read '{t}'"
            out.append(val)
        return out, sq.delay_problem(self.p, out)

    def _preview(self) -> None:
        offs, why = self._read()
        self.error.setText(why + "." if why else "")
        if offs is not None:
            self.diagram.set_step(self.p, self.rows, offs)

    def _ok(self) -> None:
        offs, why = self._read()
        if offs is None or why:
            self.error.setText(why + "." if why else self.error.text())
            return
        self.values = offs
        self.accept()


def _how_text(model: ConfigModel, stps: list[sq.Step]) -> str:
    """What one run of a design that is not a sequence does."""
    s = stps[0]
    if not s.multi:
        return ("One stance. <b>Add stance to step</b> fires another at the same time; "
                "<b>Add step</b> sonicates again afterwards, from a new stance or a repeated one.")
    if s.together:
        return ("<b>One coherent run.</b> The stances fire together: one acoustic simulation "
                "of all of them, their fields interfere (simulation.transducer_coupling: coherent).")
    return (f"<b>One async run.</b> The stances take turns ({sq.MODE_LABELS[s.mode].lower()}): "
            "each stance gets its own acoustic simulation and heats in its own windows "
            f"(simulation.transducer_coupling: async, timing.async_schedule: {s.mode}).")


def _timing_text(p: tm.Protocol) -> str:
    return (f"PD {sq.fmt_s(p.pd)} · PRI {sq.fmt_s(p.pri)} · PTD {sq.fmt_s(p.ptd)} · "
            f"PTRI {sq.fmt_s(p.ptri)}")


class SequenceStrip(QWidget):
    """The protocol to scale: one block per step, gaps for the pauses, then the steady-state."""

    H = 58

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self.plan: sq.Plan | None = None
        self.selected = -1
        self.ids: list[int] = []                 # stance of each transducer (sequence.stance_ids)
        self.setMinimumHeight(self.H)
        self.setMaximumHeight(self.H)

    def set_plan(self, pl: sq.Plan | None, selected: int = -1, ids: list[int] | None = None) -> None:
        self.plan, self.selected = pl, selected
        if ids is not None:
            self.ids = ids
        self.update()

    def _stance(self, ti: int) -> int:
        return self.ids[ti] if 0 <= ti < len(self.ids) else ti

    def paintEvent(self, _ev) -> None:  # noqa: N802 (Qt API)
        pl = self.plan
        if pl is None or not pl.steps:
            return
        c = style.active()
        qp = QPainter(self)
        qp.setRenderHint(QPainter.RenderHint.Antialiasing)
        x0, x1 = 6.0, self.width() - 6.0
        total = max(pl.total_s, 1e-9)
        sx = (x1 - x0) / total
        top, h = 4.0, 26.0
        qp.setPen(QPen(QColor(c["line2"]), 1))
        qp.drawLine(QPointF(x0, top + h), QPointF(x1, top + h))
        for k, s in enumerate(pl.steps):
            r = QRectF(x0 + s.start_s * sx, top, max(2.0, s.duration_s * sx), h)
            # one colour per stance, so a repeated stance looks the same in every step; a step
            # with several stances gets one band per stance
            n = len(s.transducers)
            for j, ti in enumerate(s.transducers):
                band = QRectF(r.x(), r.y() + j * r.height() / n, r.width(), r.height() / n)
                qp.fillRect(band, QColor(style.series(self._stance(ti))))
            if k == self.selected:
                qp.setPen(QPen(QColor(c["ink"]), 2))
                qp.drawRect(r)
            label = f"{k + 1}"
            if r.width() > 60:
                sep = " + " if s.together else " ⇄ "
                label += " · " + sep.join(sq.stance_letter(self._stance(i)) for i in s.transducers)
            qp.setPen(QColor("#ffffff"))
            qp.drawText(r, Qt.AlignmentFlag.AlignCenter, label)
        if pl.post_s > 0:
            end = max(s.end_s for s in pl.steps)
            r = QRectF(x0 + end * sx, top + h - 6, pl.post_s * sx, 6)
            soft = QColor(c["accent"])
            soft.setAlpha(60)
            qp.fillRect(r, soft)
        qp.setPen(QColor(c["ink3"]))
        y = top + h + 4
        qp.drawText(QRectF(x0, y, 80, 18), Qt.AlignmentFlag.AlignLeft, "0")
        what = f"{sq.fmt_s(pl.total_s)}" + (f" incl. {sq.fmt_s(pl.post_s)} steady-state" if pl.post_s > 0 else "")
        qp.drawText(QRectF(x1 - 260, y, 260, 18), Qt.AlignmentFlag.AlignRight, what)
        qp.end()


class TimingDialog(QDialog):
    """Pulse timing of one step (PD, PRI, PTD, PTRI), typed with units."""

    FIELDS = (("pd", "Pulse duration"), ("pri", "Pulse repetition interval (or PRF in Hz)"),
              ("ptd", "Pulse train duration"), ("ptri", "Pulse train repetition interval"))

    def __init__(self, step: int, p: tm.Protocol, parent: QWidget | None = None):
        super().__init__(parent)
        self.setWindowTitle(f"Pulse timing of step {step + 1}")
        form = QFormLayout(self)
        self.edits: dict[str, QLineEdit] = {}
        for f, label in self.FIELDS:
            e = QLineEdit(sq.fmt_s(getattr(p, f)))
            e.setToolTip("A duration with a unit: 20 ms, 0.5 s, 2 min")
            self.edits[f] = e
            form.addRow(label, e)
        self.error = QLabel()
        self.error.setStyleSheet(f"color: {style.active()['red']}")
        form.addRow(self.error)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        bb.accepted.connect(self._ok)
        bb.rejected.connect(self.reject)
        form.addRow(bb)
        self.values: dict[str, float] = {}

    def _ok(self) -> None:
        out = {}
        for f, e in self.edits.items():
            v = tm.parse_duration(e.text(), hz=(f == "pri"))
            if v is None or v <= 0:
                self.error.setText(f"Cannot read '{e.text()}'.")
                return
            out[f] = v
        self.values = out
        self.accept()


class SequenceCard(QFrame):
    """The card. ``session_getter()`` returns (session, study path) for the backend choice."""

    changed = pyqtSignal()
    edit_in_viewer = pyqtSignal(int)       # transducer index to place
    step_selected = pyqtSignal(int)        # step shown in the timing diagram

    def __init__(self, model: ConfigModel, session_getter: Callable[[], tuple] | None = None,
                 parent: QWidget | None = None, embedded: bool = False):
        """``embedded``: inside a page that gives the title, doc link, and advanced switch
        (Sonication › Stances and firing): no frame, title, or collapse button of its own."""
        super().__init__(parent)
        self.model = model
        self.session_getter = session_getter or (lambda: (None, None))
        self._filling = False
        self.embedded = embedded
        if not embedded:
            self.setObjectName("Card")
        v = QVBoxLayout(self)
        v.setContentsMargins(0, 0, 0, 0) if embedded else v.setContentsMargins(14, 12, 14, 12)
        v.setSpacing(8)
        head = QHBoxLayout()
        t = QLabel("Stances and firing")
        t.setObjectName("CardTitle")
        t.setToolTip(INTRO)
        head.addWidget(t, 1)
        self.toggle = QToolButton()               # collapse / expand, as the other cards
        self.toggle.setAutoRaise(True)
        self.toggle.clicked.connect(self._toggle_clicked)
        head.addWidget(self.toggle)
        if embedded:
            t.hide()
            self.toggle.hide()
        else:
            v.addLayout(head)
        self.content = QWidget()                  # everything below the title
        cv = QVBoxLayout(self.content)
        cv.setContentsMargins(0, 0, 0, 0)
        cv.setSpacing(8)
        v.addWidget(self.content)
        self._user_open: bool | None = None       # the user's choice, once they toggled

        intro = QLabel(INTRO)
        intro.setObjectName("CardSub")
        intro.setWordWrap(True)
        cv.addWidget(intro)
        self.strip = SequenceStrip()
        cv.addWidget(self.strip)
        self.table = QTableWidget(0, len(COLUMNS))
        self.table.setHorizontalHeaderLabels(COLUMNS)
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.DoubleClicked |
                                   QAbstractItemView.EditTrigger.EditKeyPressed |
                                   QAbstractItemView.EditTrigger.SelectedClicked)
        hh = self.table.horizontalHeader()
        hh.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        hh.setStretchLastSection(True)
        self.table.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.table.itemChanged.connect(self._item_changed)
        self.table.currentCellChanged.connect(lambda *_: self._buttons())
        self.table.currentCellChanged.connect(
            lambda row, *_: (row >= 0 and not self._filling) and self.step_selected.emit(row))
        self.table.cellDoubleClicked.connect(self._double_clicked)
        cv.addWidget(self.table)

        row = QHBoxLayout()
        self.add_stance_btn = QPushButton("Add stance to step")
        self.add_stance_btn.setToolTip("Another stance on at the same time as the selected step's: "
                                       "a new one, or one you set up before")
        self.add_stance_menu = QMenu(self)
        self.add_stance_menu.aboutToShow.connect(
            lambda: self._fill_menu(self.add_stance_menu, self._add_to_step))
        self.add_stance_btn.setMenu(self.add_stance_menu)
        self.add_btn = QPushButton("Add step")
        self.add_btn.setToolTip("A later sonication after the last step, with its timing: from a "
                                "new stance or a repeated one")
        self.add_menu = QMenu(self)
        self.add_menu.aboutToShow.connect(lambda: self._fill_menu(self.add_menu, self._add))
        self.add_btn.setMenu(self.add_menu)
        self.place_btn = QPushButton("Place in Viewer")
        self.place_btn.setToolTip("Show the selected step's stance in the placement viewer")
        self.place_btn.clicked.connect(self._place)
        self.timing_btn = QPushButton("Pulse timing…")
        self.timing_btn.setToolTip("PD, PRI, PTD, and PTRI of the selected step")
        self.timing_btn.clicked.connect(self._edit_timing)
        self.delays_btn = QPushButton("Start delays…")
        self.delays_btn.setToolTip("When each stance of the selected step starts, when they take turns")
        self.delays_btn.clicked.connect(lambda: self._edit_delays(self._row()))
        self.join_btn = QPushButton("Fire with previous step")
        self.join_btn.setToolTip("The selected step's stances join the previous step's, which "
                                 "keeps its timing and how its stances fire")
        self.join_btn.clicked.connect(lambda: self._op(sq.join_previous))
        self.split_btn = QPushButton("Separate")
        self.split_btn.setToolTip("Give each stance of the selected step its own step")
        self.split_btn.clicked.connect(lambda: self._op(sq.separate))
        self.remove_btn = QPushButton("Remove step")
        self.remove_btn.setToolTip("Remove the selected step and its transducers (not step 1's)")
        self.remove_btn.clicked.connect(lambda: self._op(sq.remove_step))
        for b in (self.add_stance_btn, self.add_btn, self.place_btn, self.timing_btn,
                  self.delays_btn, self.join_btn, self.split_btn, self.remove_btn):
            row.addWidget(b)
        row.addStretch(1)
        cv.addLayout(row)

        # how the selected step's stances fire: over time, and what that means for the fields
        self.how = QWidget()
        hv = QVBoxLayout(self.how)
        hv.setContentsMargins(0, 4, 0, 0)
        hv.setSpacing(6)
        self.how_title = QLabel()
        self.how_title.setTextFormat(Qt.TextFormat.RichText)
        hv.addWidget(self.how_title)
        self.firing = FiringDiagram()
        hv.addWidget(self.firing)
        self.how_text = QLabel()
        self.how_text.setObjectName("CardSub")
        self.how_text.setWordWrap(True)
        hv.addWidget(self.how_text)
        self.figures = QVBoxLayout()
        self.figures.setSpacing(6)
        hv.addLayout(self.figures)
        self._figures_for: str | None = None
        cv.addWidget(self.how)

        self.mode_note = QLabel()
        self.mode_note.setObjectName("CardSub")
        self.mode_note.setWordWrap(True)
        cv.addWidget(self.mode_note)
        self.place_note = QLabel()
        self.place_note.setWordWrap(True)
        cv.addWidget(self.place_note)

        self.backend_row = QWidget()
        brow = QHBoxLayout(self.backend_row)
        brow.setContentsMargins(0, 0, 0, 0)
        brow.addWidget(QLabel("Simulate the sequence as"))
        self.backend = QComboBox()
        for key in sq.BACKENDS:
            self.backend.addItem(sq.BACKEND_LABELS[key], key)
        self.backend.setToolTip("Automatic: one joint run (one thermal simulation for the whole "
                                "sequence). Chain of runs: one run per step. Stored with the Nexus "
                                "for this study.")
        self.backend.currentIndexChanged.connect(self._backend_changed)
        brow.addWidget(self.backend)
        brow.addStretch(1)
        cv.addWidget(self.backend_row)

        self.grid_row = QWidget()                 # the grid the stances are simulated on
        grow = QHBoxLayout(self.grid_row)
        grow.setContentsMargins(0, 0, 0, 0)
        grow.addWidget(QLabel("Simulation grid"))
        self.grid_combo = QComboBox()
        for key in sq.GRID_LAYOUTS:
            self.grid_combo.addItem(sq.GRID_LABELS[key], key)
            self.grid_combo.setItemData(self.grid_combo.count() - 1, sq.GRID_HELP[key],
                                        Qt.ItemDataRole.ToolTipRole)
        self.grid_combo.currentIndexChanged.connect(self._grid_changed)
        grow.addWidget(self.grid_combo)
        self.grid_text = QLabel()
        self.grid_text.setObjectName("CardSub")
        self.grid_text.setWordWrap(True)
        grow.addWidget(self.grid_text, 1)
        cv.addWidget(self.grid_row)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.TextFormat.RichText)
        cv.addWidget(self.status)
        self.refresh()

    # ── state ───────────────────────────────────────────────────────────
    def preference(self) -> str:
        session, study = self.session_getter()
        return sq.load_backend(session, study)

    def plan(self) -> sq.Plan | None:
        return sq.plan(self.model, self.preference())

    def _row(self) -> int:
        return self.table.currentRow()

    def _display_plan(self, stps: list[sq.Step]) -> sq.Plan:
        """The sequence's plan, or a plan-shaped view of one plain run (for the strip)."""
        pl = self.plan()
        if pl is not None:
            return pl
        post = sq._num(self.model.get("timing.post_ptri_dur")) or 0.0
        return sq.Plan(stps, sq.pauses(stps), post, "auto", "", "")

    # ── collapse ────────────────────────────────────────────────────────
    def is_open(self) -> bool:
        """Open until the user closes it (always, embedded)."""
        return self.embedded or self._user_open is not False

    def _toggle_clicked(self) -> None:
        self._user_open = not self.is_open()
        self._show_open()

    def _show_open(self) -> None:
        shown = self.is_open()
        self.content.setVisible(shown)
        from . import icons
        self.toggle.setIcon(icons.icon("collapse" if shown else "expand"))
        self.toggle.setToolTip("Collapse this card" if shown else "Expand this card")
        self.toggle.setAccessibleName(f"{'Collapse' if shown else 'Expand'} Stances and firing")

    # ── refresh ─────────────────────────────────────────────────────────
    def refresh(self) -> None:
        self._show_open()
        stps = sq.combinations(self.model)
        if not stps:
            return
        ids = sq.stance_ids(self.model)
        pl = self._display_plan(stps)
        row = self._row()
        self._filling = True
        self.table.clearContents()
        self.table.setRowCount(len(stps))
        first = stps[0].protocol
        for k, s in enumerate(stps):
            gap = pl.pauses[k] if k < len(pl.pauses) else None
            cells = [str(k + 1), _stances_text(self.model, s, ids), "",
                     sq.fmt_s(s.start_s), sq.fmt_s(s.duration_s),
                     "as step 1" if k and all(abs(getattr(s.protocol, f) - getattr(first, f)) < 1e-12
                                              for f in ("pd", "pri", "ptd", "ptri"))
                     else _timing_text(s.protocol),
                     "–" if gap is None else sq.fmt_s(gap)]
            if not s.multi:
                cells[COL_MODE] = "one stance"
            for col, text in enumerate(cells):
                it = QTableWidgetItem(text)
                editable = col == COL_DURATION or (col == COL_PAUSE and gap is not None)
                flags = Qt.ItemFlag.ItemIsSelectable | Qt.ItemFlag.ItemIsEnabled
                if editable:
                    flags |= Qt.ItemFlag.ItemIsEditable
                    it.setToolTip("Double-click to type a duration: 30 s, 2 min, 500 ms")
                if col == COL_STANCES:
                    it.setToolTip("Stance letter (transducer entry). The same letter is the same "
                                  "stance; + fire together, ⇄ take turns")
                it.setFlags(flags)
                self.table.setItem(k, col, it)
            if s.multi:
                self.table.setCellWidget(k, COL_MODE, self._mode_combo(k, s.mode))
        self.table.resizeColumnsToContents()
        self.table.setFixedHeight(self.table.horizontalHeader().height() +
                                  sum(self.table.rowHeight(r) for r in range(len(stps))) + 4)
        self._filling = False
        self.table.selectRow(row if 0 <= row < len(stps) else 0)    # the buttons act on a step
        self.strip.setVisible(len(stps) > 1)
        self.strip.set_plan(pl, self._row(), ids)
        sequence = self.plan() is not None
        self.backend_row.setVisible(sequence)
        if sequence:
            self._set_backend(pl.preference)
        self._fill_grid()
        self._place_note()
        self._show_how(stps, ids)
        self._mode_note(stps)
        self._status(pl if sequence else None, stps)
        self._buttons()

    def _mode_combo(self, k: int, mode: str) -> QComboBox:
        combo = QComboBox()
        from . import icons
        for m in sq.CHOICES:
            combo.addItem(icons.icon(MODE_GLYPH[m]), sq.MODE_LABELS[m] + ("…" if m == "custom" else ""), m)
            combo.setItemData(combo.count() - 1, sq.MODE_HELP[m], Qt.ItemDataRole.ToolTipRole)
        combo.setCurrentIndex(max(0, combo.findData(mode)))
        combo.setToolTip(sq.MODE_HELP.get(mode, ""))
        combo.currentIndexChanged.connect(lambda _i, c=combo, k=k: self._mode_changed(k, c.currentData()))
        return combo

    def _set_backend(self, pref: str) -> None:
        session, study = self.session_getter()
        self.backend.setEnabled(session is not None and study is not None)
        if not self.backend.isEnabled():
            self.backend.setToolTip("Save the config first: the choice is stored per study")
        self.backend.blockSignals(True)
        self.backend.setCurrentIndex(max(0, self.backend.findData(pref)))
        self.backend.blockSignals(False)

    def _fill_grid(self) -> None:
        gc = sq.grid_choice(self.model, self.preference())
        self.grid_combo.setVisible(gc.choice)
        self.grid_text.setText(gc.text)
        if gc.choice:
            layout = self.model.get("grid.async_layout") or "shared"
            self.grid_combo.blockSignals(True)
            self.grid_combo.setCurrentIndex(max(0, self.grid_combo.findData(layout)))
            self.grid_combo.blockSignals(False)
            self.grid_combo.setToolTip(sq.GRID_HELP.get(layout, ""))

    def _grid_changed(self, _i: int) -> None:
        layout = self.grid_combo.currentData()
        if layout in sq.GRID_LAYOUTS and layout != (self.model.get("grid.async_layout") or "shared"):
            self.model.set("grid.async_layout", layout)
            self._done()

    def _status(self, pl: sq.Plan | None, stps: list[sq.Step]) -> None:
        c = style.active()
        lines = []
        issues = list(pl.issues) if pl is not None else sq.mode_issues(stps)
        if pl is None:
            lines.append(_how_text(self.model, stps))
        elif pl.backend:
            what = {"joint": "One joint run", "chain": f"A chain of {pl.n} runs"}[pl.backend]
            lines.append(f"<b>{what}.</b> {pl.reason}.")
        colour = {"error": c["red"], "warning": c["amber"], "info": c["ink3"]}
        lines += [f"<span style='color:{colour.get(i.level, c['ink3'])}'>{i.message}.</span>"
                  for i in issues]
        self.status.setText("<br>".join(lines))

    def _show_how(self, stps: list[sq.Step], ids: list[int]) -> None:
        """The selected step's firing diagram, what its mode means, and the coupling figures
        (choice_icons.FIGURES) of firing together or taking turns. Hidden for one stance."""
        k = self._row()
        s = stps[k] if 0 <= k < len(stps) else (stps[0] if stps else None)
        if s is None or not s.multi:
            self.how.hide()
            return
        self.how.show()
        k = stps.index(s)
        label = sq.MODE_LABELS.get(s.mode, s.mode)
        self.how_title.setText(f"<b>How step {k + 1} fires:</b> {label.lower()}")
        offs = [0.0] * len(s.transducers) if s.together else list(s.offsets)
        self.firing.set_step(s.protocol, [(f"{sq.stance_letter(ids[ti])} (T{ti + 1})", ids[ti])
                                          for ti in s.transducers], offs, s.together)
        self.how_text.setText(sq.MODE_HELP.get(s.mode, "") +
                              ("" if s.together else " <b>Start delays…</b> sets them."))
        self.how_text.setTextFormat(Qt.TextFormat.RichText)
        key = "together" if s.together else "turns"
        if key != self._figures_for:
            self._figures_for = key
            self._fill_figures(MODE_FIGURES[key])

    def _fill_figures(self, names) -> None:
        from . import choice_icons, icons
        from .fields import FIGURE_PX
        while self.figures.count():
            item = self.figures.takeAt(0)
            if item.widget() is not None:
                item.widget().deleteLater()
        for name in names:
            cell = QWidget()
            row = QHBoxLayout(cell)
            row.setContentsMargins(0, 0, 0, 0)
            row.setSpacing(12)
            pic = QLabel()
            pic.setPixmap(icons.figure(name, FIGURE_PX))
            pic.setFixedSize(pic.sizeHint())
            text = QLabel(choice_icons.caption(name))
            text.setWordWrap(True)
            text.setObjectName("CardSub")
            cell.setMinimumHeight(pic.sizeHint().height())
            row.addWidget(pic, 0, Qt.AlignmentFlag.AlignVCenter)
            row.addWidget(text, 1, Qt.AlignmentFlag.AlignVCenter)
            self.figures.addWidget(cell)

    def _edit_delays(self, k: int) -> bool:
        """Type the start delays of step k's stances; True when they were set."""
        stps = sq.combinations(self.model)
        if not 0 <= k < len(stps) or not stps[k].multi:
            return False
        s = stps[k]
        offs = list(s.offsets) if not s.together and len(s.offsets) == len(s.transducers) \
            else sq.default_delays(s.protocol, len(s.transducers))
        dlg = DelaysDialog(k, s, sq.stance_ids(self.model), offs, self)
        if dlg.exec() != QDialog.DialogCode.Accepted:
            return False
        sq.set_delays(self.model, k, dlg.values)
        self._done()
        self.table.selectRow(k)
        return True

    def _mode_note(self, stps: list[sq.Step]) -> None:
        together = any(s.together for s in stps)
        self.mode_note.setText(CLOCK_NOTE if together else "")
        self.mode_note.setVisible(together)

    def _place_note(self) -> None:
        """Stances at transducer 1's position: a new stance inherits it until placed (the
        same settings make it the same stance, simulated once, acoustic_store_key.m)."""
        same = [ti + 1 for ti in range(1, self.model.n_transducers)
                if not self.model.is_overridden("transducer.trans_pos", ti)
                and not is_empty(self.model.get("transducer.trans_pos", 0))]
        if not same:
            self.place_note.hide()
            return
        names = ", ".join(f"T{i}" for i in same)
        one = len(same) == 1
        self.place_note.setText(f"{names} {'has' if one else 'have'} transducer 1's position, so "
                                f"{'it repeats' if one else 'they repeat'} stance A (simulated once). "
                                "For another stance, select the step and place it in the Viewer.")
        self.place_note.setStyleSheet(f"color: {style.active()['ink3']}")
        self.place_note.show()

    def _buttons(self) -> None:
        stps = sq.combinations(self.model)
        k = self._row()
        has = 0 <= k < len(stps)
        self.add_stance_btn.setEnabled(has or len(stps) == 1)
        self.place_btn.setEnabled(has)
        self.timing_btn.setEnabled(has)
        self.join_btn.setEnabled(has and k > 0)
        self.split_btn.setEnabled(has and stps[k].multi)
        self.delays_btn.setEnabled(has and stps[k].multi and not stps[k].together)
        self.remove_btn.setEnabled(has and 0 not in stps[k].transducers)
        self.strip.set_plan(self.strip.plan, k)
        if has and not self._filling:
            self._show_how(stps, sq.stance_ids(self.model))

    def _fill_menu(self, menu: QMenu, action) -> None:
        """'New stance', then one entry per stance set up so far."""
        menu.clear()
        menu.addAction("New stance (place it in the Viewer)", lambda: action(None))
        ids = sq.stance_ids(self.model)
        firsts = sq.stances(self.model)
        if firsts:
            menu.addSection("Repeat a stance")
            for st, ti in enumerate(firsts):
                uses = ", ".join(f"T{j + 1}" for j, s in enumerate(ids) if s == st)
                menu.addAction(f"Stance {sq.stance_letter(st)} ({uses})",
                               lambda ti=ti: action(ti))

    # ── actions ─────────────────────────────────────────────────────────
    def _done(self) -> None:
        self.refresh()
        self.changed.emit()

    def _add(self, repeat: int | None = None) -> None:
        ti = sq.add_step(self.model, repeat=repeat)
        self._user_open = True
        self._done()
        self.table.selectRow(self.table.rowCount() - 1)
        self._buttons()
        if repeat is None:
            self.edit_in_viewer.emit(ti)

    def _add_to_step(self, repeat: int | None = None) -> None:
        k = max(0, self._row())
        ti = sq.add_to_step(self.model, k, repeat)
        self._user_open = True
        self._done()
        stps = sq.combinations(self.model)
        row = next((j for j, s in enumerate(stps) if ti in s.transducers), k)
        self.table.selectRow(row)
        self._buttons()
        if repeat is None:
            self.edit_in_viewer.emit(ti)

    def _mode_changed(self, k: int, mode: str) -> None:
        if self._filling or mode not in sq.CHOICES:
            return
        if mode == "custom":                     # the delays are typed: ask for them
            if not self._edit_delays(k):
                self.refresh()                   # cancelled: the combo shows the step again
            return
        sq.set_mode(self.model, k, mode)
        self._done()
        self.table.selectRow(k)

    def _place(self) -> None:
        stps = sq.combinations(self.model)
        k = self._row()
        if 0 <= k < len(stps):
            self.edit_in_viewer.emit(stps[k].transducers[0])

    def _op(self, fn) -> None:
        k = self._row()
        if k < 0:
            return
        fn(self.model, k)
        self._done()

    def _edit_timing(self) -> None:
        stps = sq.combinations(self.model)
        k = self._row()
        if not 0 <= k < len(stps):
            return
        dlg = TimingDialog(k, stps[k].protocol, self)
        if dlg.exec() == QDialog.DialogCode.Accepted:
            values = dict(dlg.values)
            values["ptrd"] = sq.whole_trains(stps[k].duration_s, values["ptri"])
            sq.set_timing(self.model, k, values)
            self._done()

    def _double_clicked(self, row: int, col: int) -> None:
        if col == COL_TIMING:
            self.table.selectRow(row)
            self._edit_timing()

    def _item_changed(self, item: QTableWidgetItem) -> None:
        if self._filling:
            return
        k, col = item.row(), item.column()
        v = tm.parse_duration(item.text())
        stps = sq.combinations(self.model)
        if v is None or v < 0 or not 0 <= k < len(stps):
            self.refresh()
            return
        if col == COL_DURATION and v > 0:
            ptri = stps[k].protocol.ptri
            sq.set_timing(self.model, k, {"ptrd": sq.whole_trains(v, ptri)})
        elif col == COL_PAUSE:
            sq.set_pause(self.model, k, v)
        self._done()

    def _backend_changed(self, _i: int) -> None:
        session, study = self.session_getter()
        if session is not None and study is not None:
            sq.save_backend(session, study, self.backend.currentData())
            if hasattr(session, "save"):
                session.save()
        self.refresh()
        self.changed.emit()
