"""Sonication › Stances and firing card, offscreen; and its main-window wiring."""

import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PyQt6")

from PyQt6.QtWidgets import QApplication, QDialog  # noqa: E402

from prestus_nexus import sequence as sq  # noqa: E402
from prestus_nexus.model import ConfigModel  # noqa: E402
from prestus_nexus.session import Session  # noqa: E402
from prestus_nexus.ui.sequence_card import COL_DURATION, COL_MODE, COL_PAUSE, SequenceCard  # noqa: E402


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def _model(schema):
    m = ConfigModel(schema)
    for key, v in {"timing.pd": 0.02, "timing.pri": 0.1, "timing.ptd": 1.0, "timing.ptri": 2.0,
                   "timing.ptrd": 10.0, "timing.post_pt_timestep": 1.0,
                   "modules.run_heating_sims": 1}.items():
        m.set(key, v)
    m.set("transducer.trans_pos", [10, 20, 30])
    return m


def _menu_action(menu, text):
    menu.aboutToShow.emit()
    return next(a for a in menu.actions() if a.text().startswith(text))


def test_one_stance_offers_stances_and_steps(app, schema):
    m = _model(schema)
    card = SequenceCard(m)
    assert card.table.rowCount() == 1 and card.table.item(0, COL_MODE).text() == "one stance"
    assert "One stance" in card.status.text() and card.backend_row.isHidden()
    placed = []
    card.edit_in_viewer.connect(placed.append)
    _menu_action(card.add_menu, "New stance").trigger()        # a later sonication
    assert sq.is_sequence(m) and m.n_transducers == 2 and card.table.rowCount() == 2
    assert placed == [1] and not card.backend_row.isHidden()
    assert "T2 has transducer 1's position, so it repeats stance A" in card.place_note.text()
    m.set("transducer.trans_pos", [50, 20, 30], 1)
    card.refresh()
    assert card.place_note.isHidden()


@pytest.mark.parametrize("mode, coupling", [("together", "coherent"), ("pulses", "async"),
                                            ("trains", "async")])
def test_stances_of_a_step_fire_together_or_take_turns(app, schema, mode, coupling):
    m = _model(schema)
    card = SequenceCard(m)
    card.table.selectRow(0)
    _menu_action(card.add_stance_menu, "New stance").trigger()   # same step: one plain run
    assert m.n_transducers == 2 and not sq.is_sequence(m) and card.table.rowCount() == 1
    combo = card.table.cellWidget(0, COL_MODE)
    assert [combo.itemData(i) for i in range(combo.count())] == list(sq.CHOICES)
    combo.setCurrentIndex(combo.findData(mode))
    assert m.get("simulation.transducer_coupling") == coupling
    assert sq.combinations(m)[0].mode == mode
    assert ("coherent run" if mode == "together" else "async run") in card.status.text()
    assert card.mode_note.isHidden() == (mode != "together")      # the shared-clock assumption
    # how they fire: the step's diagram and the coupling figures of together or taking turns
    assert not card.how.isHidden() and f"step 1 fires" in card.how_title.text()
    assert card.figures.count() == 2
    assert card._figures_for == ("together" if mode == "together" else "turns")
    assert card.firing.together == (mode == "together")
    assert card.delays_btn.isEnabled() == (mode != "together")


def test_one_stance_hides_how_they_fire(app, schema):
    card = SequenceCard(_model(schema))
    assert card.how.isHidden() and not card.delays_btn.isEnabled()


@pytest.mark.parametrize("start", ["together", "pulses"])
def test_take_turns_with_own_start_delays(app, schema, monkeypatch, start):
    """Choosing own start delays asks for them; the delays reach transducer.timing_offset_s,
    the table, and the firing diagram; a cancelled dialog leaves the step as it was."""
    from prestus_nexus.ui import sequence_card as sc
    m = _model(schema)
    card = SequenceCard(m)
    card.table.selectRow(0)
    _menu_action(card.add_stance_menu, "New stance").trigger()
    sq.set_mode(m, 0, start)
    card.refresh()
    monkeypatch.setattr(sc.DelaysDialog, "exec", lambda self: QDialog.DialogCode.Rejected)
    combo = card.table.cellWidget(0, COL_MODE)
    combo.setCurrentIndex(combo.findData("custom"))
    assert sq.combinations(m)[0].mode == start                     # cancelled
    assert card.table.cellWidget(0, COL_MODE).currentData() == start

    def accept(self):
        assert self.edits[0].text() == "0 s"                       # prefilled
        self.edits[1].setText("30 ms")
        self._ok()
        return QDialog.DialogCode.Accepted if self.values else QDialog.DialogCode.Rejected
    monkeypatch.setattr(sc.DelaysDialog, "exec", accept)
    combo = card.table.cellWidget(0, COL_MODE)
    combo.setCurrentIndex(combo.findData("custom"))
    st = sq.combinations(m)[0]
    assert st.mode == "custom" and st.offsets == pytest.approx([0.0, 0.03])
    assert m.get("transducer.timing_offset_s", 1) == pytest.approx(0.03)
    assert card.table.cellWidget(0, COL_MODE).currentData() == "custom"
    assert "+30 ms" in card.table.item(0, 1).text()
    assert card.firing.offsets == pytest.approx([0.0, 0.03]) and not card.firing.together
    assert "after its delay" in card.firing.caption() and card.firing.overlap_note() == ""


def test_delays_dialog_refuses_what_would_split_the_step(app, schema):
    from prestus_nexus.ui.sequence_card import DelaysDialog
    m = _model(schema)
    sq.add_to_step(m, 0)
    s = sq.combinations(m)[0]
    dlg = DelaysDialog(0, s, sq.stance_ids(m), [0.0, 0.05])
    for bad, why in (("2 s", "step of its own"), ("abc", "Cannot read")):
        dlg.edits[1].setText(bad)
        dlg._ok()
        assert why in dlg.error.text() and not dlg.values
    dlg.edits[0].setText("10 ms")
    dlg.edits[1].setText("20 ms")
    dlg._ok()
    assert "delay of 0" in dlg.error.text()


def test_repeat_a_stance_in_a_later_step(app, schema):
    m = _model(schema)
    sq.add_step(m)
    m.set("transducer.trans_pos", [50, 20, 30], 1)
    card = SequenceCard(m)
    placed = []
    card.edit_in_viewer.connect(placed.append)
    _menu_action(card.add_menu, "Stance A").trigger()            # back to stance A
    assert sq.stance_ids(m) == [0, 1, 0] and placed == []        # nothing to place
    assert card.table.item(2, 1).text() == "A (T3)"
    labels = [a.text() for a in (card.add_menu.aboutToShow.emit() or card.add_menu.actions())]
    assert "Stance A (T1, T3)" in labels and "Stance B (T2)" in labels


def test_table_edits_duration_and_pause(app, schema):
    m = _model(schema)
    sq.add_step(m)
    card = SequenceCard(m)
    card.table.item(0, COL_PAUSE).setText("30 s")
    assert sq.steps(m)[1].start_s == pytest.approx(40)
    card.table.item(1, COL_DURATION).setText("5 s")          # rounded to whole 2 s trains
    assert sq.steps(m)[1].duration_s == pytest.approx(6)
    assert card.table.item(1, COL_PAUSE).text() == "–"       # nothing after the last step
    card.table.item(0, COL_PAUSE).setText("soon")              # unreadable: unchanged
    assert sq.steps(m)[1].start_s == pytest.approx(40)


def test_buttons_follow_the_selection(app, schema):
    m = _model(schema)
    sq.add_step(m)
    sq.add_step(m)
    card = SequenceCard(m)
    card.table.selectRow(0)
    assert not card.join_btn.isEnabled() and not card.remove_btn.isEnabled()
    card.table.selectRow(2)
    assert card.join_btn.isEnabled() and card.remove_btn.isEnabled()
    card.join_btn.click()
    assert [s.transducers for s in sq.steps(m)] == [[0], [1, 2]]
    assert "summed coherently" in card.status.text()     # a firing group of one joint run
    card.table.selectRow(1)
    assert card.split_btn.isEnabled()
    card.split_btn.click()
    assert "One joint run" in card.status.text()


def test_backend_choice_is_stored_per_study(app, schema, tmp_path):
    m = _model(schema)
    sq.add_step(m)
    m.path = tmp_path / "config_seq.yaml"
    session = Session(tmp_path / "session.yaml")
    card = SequenceCard(m, lambda: (session, m.path))
    assert card.backend.isEnabled()
    card.backend.setCurrentIndex(card.backend.findData("chain"))
    assert sq.load_backend(session, m.path) == "chain"
    assert "A chain of 2 runs" in card.status.text()
    unsaved = SequenceCard(_model(schema))
    sq.add_step(unsaved.model)
    unsaved.refresh()
    assert not unsaved.backend.isEnabled()


def test_errors_show_in_the_card(app, schema):
    m = _model(schema)
    sq.add_step(m, 2.5)
    m.set("simulation.uncertainty", True)     # a chain cannot run uncertainty mode
    card = SequenceCard(m)
    assert "Uncertainty mode cannot run" not in card.status.text()   # joint: fine
    m.path = None
    session = Session.__new__(Session)
    session.data = {}
    session.path = None
    card.session_getter = lambda: (session, "/tmp/config_seq.yaml")
    sq.save_backend(session, "/tmp/config_seq.yaml", "chain")
    card.refresh()
    assert "Uncertainty mode cannot run" in card.status.text()


def test_timing_diagram_draws_heads_beside_async_lane(app, schema):
    """The async lane gets the head sketch (taller lane, hover text) when transducers have
    positions, and none without them or without async coupling."""
    from PyQt6.QtCore import QPointF, Qt
    from PyQt6.QtGui import QMouseEvent
    from prestus_nexus.ui.timing_view import TimingPanel
    m = _model(schema)
    m.set("transducer.focus_pos", [12, 60, 30])
    ti = sq.add_step(m)
    m.set("transducer.trans_pos", [60, 20, 30], ti)
    m.set("transducer.focus_pos", [40, 60, 30], ti)
    panel = TimingPanel(m)
    d = panel.diagram
    assert len(d.heads) == 2 and all(h is not None for h in d.heads)
    with_heads = d.height()
    d.resize(900, with_heads)
    img = d.grab()                                # paints: sets the sketch's box
    assert not img.isNull() and d._head_rect is not None
    c = d._head_rect.center()
    d.mouseMoveEvent(QMouseEvent(QMouseEvent.Type.MouseMove, QPointF(c), Qt.MouseButton.NoButton,
                                 Qt.MouseButton.NoButton, Qt.KeyboardModifier.NoModifier))
    assert d.toolTip().startswith("Seen from above")
    # no positions: no sketch
    for i in range(m.n_transducers):
        m.reset("transducer.trans_pos", i)
    panel.refresh()
    assert not d._has_heads()
    # no async coupling: no lane, no sketch
    m.set("simulation.transducer_coupling", "coherent")
    panel.refresh()
    assert d.heads == [] and d.sched is None


def test_coupling_prediction_hidden_for_a_sequence(app, schema):
    from prestus_nexus.ui.coupling_view import CouplingPrediction
    m = _model(schema)
    m.add_transducer()
    w = CouplingPrediction(m, lambda: None)
    assert not w.isHidden()                       # two transducers firing together
    sq.make_sequence(m)
    w.refresh()
    assert w.isHidden()
    w.toggle.setChecked(True)
    assert w.text.text() == ""


def test_strip_colours_follow_the_stances(app, schema):
    """Each step block in the colour of its stance, so a repeated stance keeps its colour; a
    step that fires several stances in one band per stance."""
    from PyQt6.QtGui import QColor
    from prestus_nexus.ui import style
    m = _model(schema)
    for _ in range(3):
        sq.add_step(m)
    sq.join_previous(m, 2)                       # steps: [T1], [T2, T3], [T4]
    for ti in (1, 2):                            # T4 stays at T1's position: a repeat of A
        m.set("transducer.trans_pos", [40 + 10 * ti, 20, 30], ti)
    assert sq.stance_ids(m) == [0, 1, 2, 0]
    card = SequenceCard(m)
    strip = card.strip
    strip.resize(900, strip.height())
    img = strip.grab().toImage()
    pl = strip.plan
    sx = (strip.width() - 12.0) / pl.total_s

    def colour_at(t, frac):                      # time [s], height fraction within the block
        return QColor(img.pixel(int(6 + t * sx), int(4 + 26 * frac))).name()

    for st in pl.steps:
        mid = st.start_s + 0.1 * st.duration_s     # away from the centred label
        n = len(st.transducers)
        for j, ti in enumerate(st.transducers):
            assert colour_at(mid, (j + 0.5) / n) == QColor(style.series(sq.stance_ids(m)[ti])).name()


def test_protocol_diagram_follows_the_selected_step(app, schema):
    """The protocol lanes show the step selected in the sequence table; edits in the diagram
    change that step and move the later steps, keeping the pauses."""
    from prestus_nexus.ui.timing_view import TimingPanel
    m = _model(schema)
    sq.add_step(m, 30.0)
    sq.add_step(m, 30.0)
    sq.set_timing(m, 2, {"pd": 0.05, "ptrd": 4.0})
    panel = TimingPanel(m)
    card = SequenceCard(m)
    card.step_selected.connect(panel.show_step)
    assert panel.diagram.p.pd == pytest.approx(0.02) and "step 1" in panel.summary.text()
    card.table.selectRow(2)
    assert panel.diagram.p.pd == pytest.approx(0.05) and panel.diagram.p.ptrd == pytest.approx(4)
    assert "step 3" in panel.summary.text()
    # editing step 1 in the diagram: its duration changes, later steps move, pauses stay
    card.table.selectRow(0)
    panel._apply({"timing.ptrd": 6.0})
    st = sq.steps(m)
    assert st[0].duration_s == pytest.approx(6) and sq.pauses(st) == pytest.approx([30, 30])
    # editing step 3: its own override, step 1 unchanged
    panel.show_step(2)
    panel._apply({"timing.pd": 0.04})
    assert sq.steps(m)[2].protocol.pd == pytest.approx(0.04) and m.get("timing.pd") == pytest.approx(0.02)
    # the ramp is one for every step: the timing block
    panel._apply({"timing.pulse_ramp_dur": 0.002})
    assert m.get("timing.pulse_ramp_dur") == pytest.approx(0.002)
    # no sequence: the timing block as before
    plain = _model(schema)
    p2 = TimingPanel(plain)
    p2._apply({"timing.ptrd": 12.0})
    assert plain.get("timing.ptrd") == pytest.approx(12) and "Showing step" not in p2.summary.text()


def test_main_window_has_the_card(app, schema, prestus_root, tmp_path):
    from prestus_nexus.ui.main_window import STANCE_MANAGED, MainWindow
    w = MainWindow(ConfigModel(schema), Session(tmp_path / "session.yaml"), prestus_root)
    try:
        if not hasattr(w, "sequence_card"):
            w.show_stances()                    # the Sonication tab is built on first show
        assert hasattr(w, "sequence_card")
        page = w.pages["coupling"]
        assert page.keep_shown and set(STANCE_MANAGED) <= page.managed
        assert not any(r.block.isVisibleTo(page) for r in page.rows if r.node.path in STANCE_MANAGED)
        w.sequence_card.add_menu.aboutToShow.emit()
        w.sequence_card.add_menu.actions()[0].trigger()
        assert w.model.n_transducers == 2 and w.dirty
        # the managed keys stay hidden with two transducers, and so does the page's selector;
        # the advanced settings show both, to type start delays by hand
        assert page.tx_bar.isHidden()
        assert not any(r.block.isVisibleTo(page) for r in page.rows if r.node.path in STANCE_MANAGED)
        page.set_show_advanced(True)
        assert not page.tx_bar.isHidden()
        assert w.model.get("timing.async_schedule") == "custom"      # a step was added
        assert any(r.block.isVisibleTo(page) for r in page.rows if r.node.path == "transducer.timing_offset_s")
    finally:
        w.dirty = False
        w.close()


def test_simulation_grid_is_chosen_only_for_an_async_run(app, schema):
    m = _model(schema)
    card = SequenceCard(m)
    assert card.grid_combo.isHidden() and "one stance" in card.grid_text.text()
    ti = sq.add_step(m, 5.0)                             # two stances, two steps: async
    m.set("transducer.trans_pos", [40, 20, 30], ti)
    card.refresh()
    assert not card.grid_combo.isHidden()
    assert card.grid_combo.currentData() == "shared"
    card.grid_combo.setCurrentIndex(card.grid_combo.findData("per_transducer"))
    assert m.get("grid.async_layout") == "per_transducer"
    sq.join_previous(m, 1)                               # fire together: one coherent run
    card.refresh()
    assert card.grid_combo.isHidden() and "together" in card.grid_text.text()


def test_card_toggles_open_and_closed(app, schema):
    """Open by default; the toggle closes and reopens it."""
    m = _model(schema)
    card = SequenceCard(m)
    assert card.is_open() and not card.content.isHidden()
    card.toggle.click()
    assert not card.is_open() and card.content.isHidden()
    card.toggle.click()
    assert card.is_open()


def test_field_edits_reach_repeats_only_when_asked(app, schema, prestus_root, tmp_path):
    """A stance's repeats take a field edit when 'Also edit' is ticked; unticked (negative
    control) and for keys outside a stance's identity (target ISPPA) they do not."""
    from prestus_nexus.ui.main_window import MainWindow
    m = _model(schema)
    m.set("transducer.focus_pos", [10, 60, 30])
    sq.add_step(m)
    m.set("transducer.trans_pos", [50, 20, 30], 1)
    sq.add_step(m, repeat=1)                       # T3 repeats stance B
    w = MainWindow(m, Session(tmp_path / "session.yaml"), prestus_root)
    from prestus_nexus.ui.section import SectionPage

    def holder(path):
        for name in ("placement", "transducer", "tx_drive", "tx_geometry"):
            if name not in w.pages:
                w.goto(f"{name}.mode" if name == "placement" else "transducer.serial")
        return next(p for p in w.findChildren(SectionPage)
                    if any(r.node.path == path for r in p.rows) and p.has_tx)
    try:
        page = holder("transducer.focus_pos")
        page.show_transducer(1)
        page.refresh()
        assert page.tx_repeats.isVisibleTo(page) and "T3" in page.tx_repeats.text()
        assert "transducer 1's value" in page.tx_note.text()
        row = next(r for r in page.rows if r.node.path == "transducer.focus_pos")
        page._edited(row, [11, 61, 31])            # unticked: T2 only
        assert m.get("transducer.focus_pos", 2) == [10, 60, 30]
        page._edited(row, [10, 60, 30])            # back: T2 and T3 are one stance again
        page.refresh()
        page.tx_repeats.setChecked(True)
        page._edited(row, [12, 62, 32])
        assert m.get("transducer.focus_pos", 2) == [12, 62, 32] and sq.stance_ids(m) == [0, 1, 1]
        ipage = holder("transducer.target_isppa_wcm2")
        lead = ipage.leader or ipage                # cards on one tab share one selector
        lead.show_transducer(1)
        lead.refresh()
        ipage.refresh()
        lead.tx_repeats.setChecked(True)
        isppa = next(r for r in ipage.rows if r.node.path == "transducer.target_isppa_wcm2")
        assert ipage.ti == 1
        ipage._edited(isppa, 7)
        assert m.get("transducer.target_isppa_wcm2", 1) == 7
        assert m.get("transducer.target_isppa_wcm2", 2) != 7
        page.show_transducer(0)                    # T1 has no repeat: no option
        page.refresh()
        assert not page.tx_repeats.isVisibleTo(page)
    finally:
        w.dirty = False
        w.close()
