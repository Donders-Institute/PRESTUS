"""First-run clarity and accessibility of the Nexus: a new study opens neutral, a GPU code type on
a computer without a GPU is flagged with a one-click fix, step and issue status are never shown by
colour alone, text colours meet WCAG AA contrast, inputs and icon buttons have accessible names,
label links are reachable by keyboard, the Run tab explains its empty log, and the Results
overview shows three significant digits."""

import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PyQt6")

from PyQt6.QtCore import QEvent, Qt  # noqa: E402
from PyQt6.QtWidgets import QApplication, QLabel  # noqa: E402

from prestus_nexus import checks, jobs, workload  # noqa: E402
from prestus_nexus.model import ConfigModel  # noqa: E402
from prestus_nexus.session import Session  # noqa: E402


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture
def no_gpu_here(monkeypatch):
    """A laptop: no NVIDIA GPU and no scheduler."""
    monkeypatch.setattr(workload, "local_gpu", lambda: None)
    monkeypatch.setattr(jobs, "scheduler", lambda: None)


@pytest.fixture
def window(app, schema, prestus_root, tmp_path, no_gpu_here):
    from prestus_nexus.ui.main_window import MainWindow
    w = MainWindow(ConfigModel(schema), Session(tmp_path / "s.yaml"), prestus_root)
    w._refresh_issues()
    yield w
    w.dirty = False
    w.close()


# ── 1. a new study opens neutral ────────────────────────────────────────────────
def test_new_study_is_not_started_until_a_value_is_set(schema):
    m = ConfigModel(schema)
    assert checks.not_started(m)
    m.set("subject_id", 3)
    assert not checks.not_started(m)
    water = ConfigModel(schema)
    water.set("simulation.medium", "water")
    assert not checks.not_started(water)               # the demo is a study, not an empty form


def test_empty_study_header_and_tabs_are_neutral(window):
    assert any(i.level == "error" for i in window.issues)  # the missing paths are still listed
    assert "Not set up yet" in window._header_dots.text()
    assert window.header_issues.accessibleName() == "Issues: Not set up yet"
    bar = window.tabs.tabBar()
    for i in range(window.tabs.count()):
        tab = window.tabs.widget(i)
        if hasattr(tab, "issue_badge"):
            assert bar.label_color(i) is None and not tab.issue_badge.isVisibleTo(tab)
    start = window.pages["__start__"]
    start.refresh()
    assert "Fill in the steps above" in start.problems.text()     # no 'Settings to fix' list


def test_started_study_counts_by_shape_and_colour(window):
    window.model.set("subject_id", 3)                  # the user has begun: problems now show
    window._refresh_issues()
    head = window._header_dots.text()
    assert "Not set up yet" not in head and "✗" in head
    assert window.header_issues.accessibleName().startswith("Issues: ")
    badges = [t.issue_badge for t in window.tab_pages.values() if t.issue_badge.isVisibleTo(t)]
    assert badges and all(b.text().split()[0] in ("✗", "⚠") for b in badges)


def test_issue_list_names_fields_by_label_with_the_key_on_hover(window):
    window.model.set("subject_id", 3)
    window._refresh_issues()
    tree = window.issue_tree
    items = [tree.topLevelItem(i) for i in range(tree.topLevelItemCount())]
    sim = next(it for it in items if it.data(0, Qt.ItemDataRole.UserRole).path == "path.sim")
    assert sim.text(1) != "path.sim" and sim.toolTip(1) == "Config key: path.sim"
    assert "get_output_dir" not in sim.text(2)
    tx = [it for it in items if it.data(0, Qt.ItemDataRole.UserRole).transducer is not None]
    assert all(it.text(1).startswith("Transducer ") for it in tx
               if window.model.schema.get(it.data(0, Qt.ItemDataRole.UserRole).path) is not None)


# ── 2. GPU code type without a GPU ──────────────────────────────────────────────
@pytest.mark.parametrize("platform, local", [("auto", True), ("matlab", True), ("slurm", False)])
def test_gpu_code_type_without_gpu_is_an_error_with_a_fix(schema, no_gpu_here, platform, local):
    m = ConfigModel(schema)
    m.set("platform", platform)
    for code in ("matlab_gpu", "cpp_gpu"):
        m.set("simulation.code_type", code)
        found = checks.gpu_issues(m)
        assert bool(found) == local, (platform, code)
        if found:
            assert found[0].level == "error" and found[0].fix == ("simulation.code_type", "matlab_cpu")
    m.set("simulation.code_type", "matlab_cpu")
    assert not checks.gpu_issues(m)                                # negative control: a CPU type


def test_gpu_check_respects_a_gpu_a_scheduler_and_ssh(schema, monkeypatch):
    m = ConfigModel(schema)
    m.set("simulation.code_type", "matlab_gpu")
    monkeypatch.setattr(jobs, "scheduler", lambda: None)
    monkeypatch.setattr(workload, "local_gpu", lambda: "NVIDIA A100")
    assert not checks.gpu_issues(m)
    monkeypatch.setattr(workload, "local_gpu", lambda: None)
    assert checks.gpu_issues(m) and not checks.gpu_issues(m, remote=True)
    monkeypatch.setattr(jobs, "scheduler", lambda: "slurm")
    assert not checks.gpu_issues(m)                                # auto submits to the scheduler


def test_quickstart_fix_link_switches_to_cpu(window):
    m = window.model
    m.set("subject_id", 3)                             # a started study (matlab_gpu is the default)
    window._refresh_issues()
    start = window.pages["__start__"]
    start.refresh()
    issue = next(i for i in window.issues if i.fix)
    assert f"fix:{issue.path}#{issue.transducer}" in start.problems.text()
    start._goto_problem(f"fix:{issue.path}#{issue.transducer}")
    assert m.get("simulation.code_type") == "matlab_cpu"
    window._refresh_issues()
    assert not any(i.fix for i in window.issues)


# ── 3. step status in words ─────────────────────────────────────────────────────
def test_step_problems_are_named_in_words(app):
    from prestus_nexus.ui.start_page import _Step
    s = _Step(2, "Transducer", "The device.")
    for state, glyph in (("warn", "⚠"), ("error", "✗")):
        s.set_state(state, "2 problems", "Focal depth: out of range")
        assert not s.status.isHidden() and s.status.text() == f"{glyph} 2 problems"
        assert "Transducer" in s.accessibleName() and "out of range" in s.accessibleName()
    for state in ("todo", "done"):
        s.set_state(state, "words")
        assert s.status.isHidden()


# ── 6. contrast ─────────────────────────────────────────────────────────────────
def _contrast(a: str, b: str) -> float:
    def lum(h):
        rgb = [int(h.lstrip("#")[i:i + 2], 16) / 255 for i in (0, 2, 4)]
        rgb = [c / 12.92 if c <= 0.03928 else ((c + 0.055) / 1.055) ** 2.4 for c in rgb]
        return 0.2126 * rgb[0] + 0.7152 * rgb[1] + 0.0722 * rgb[2]
    hi, lo = sorted((lum(a), lum(b)), reverse=True)
    return (hi + 0.05) / (lo + 0.05)


@pytest.mark.parametrize("theme", ["light", "dark"])
def test_text_colours_meet_wcag_aa(theme):
    from prestus_nexus.ui import style
    c = style.C if theme == "light" else style.C_DARK
    for ink in ("ink", "ink2", "ink3", "green", "amber", "red", "info"):
        for bg in ("surface", "bg"):
            assert _contrast(c[ink], c[bg]) >= 4.5, (theme, ink, bg)
    assert _contrast(c["ink4"], c["bg"]) >= 4.0, theme              # placeholders, small badges
    for fill in ("green", "amber", "red"):                         # step badges: text on the fill
        assert _contrast(c["on_status"], c[fill]) >= 4.5, (theme, fill)
    assert _contrast(c["on_brand"], c["brand"]) >= 4.5, theme


# ── 5. accessible names and keyboard links ──────────────────────────────────────
def test_every_setting_row_has_named_input_and_buttons(window):
    from prestus_nexus.ui.section import SectionPage
    pages = [p for p in window.pages.values() if isinstance(p, SectionPage)]
    rows = [r for p in pages for c in getattr(p, "cards", [p]) for r in getattr(c, "rows", [])]
    assert len(rows) > 50
    for r in rows:
        assert r.editor.accessibleName(), r.node.path
        assert r.reset.accessibleName().startswith("Reset "), r.node.path


def test_start_page_inputs_are_named(window):
    start = window.pages["__start__"]
    for w in (start.sid, start.dev_combo, start.ds_combo, start.ep, start.isppa, start.target_name,
              *start.focus, *start.entry):
        assert w.accessibleName(), w


def test_labels_with_link_handlers_become_keyboard_reachable(app):
    from PyQt6.QtGui import QShowEvent
    from prestus_nexus.ui import style
    filt = style._ComboFit()
    linked, plain = QLabel("<a href='x'>Details</a>"), QLabel("<a href='x'>not handled</a>")
    linked.linkActivated.connect(lambda _l: None)
    for lbl in (linked, plain):
        filt.eventFilter(lbl, QShowEvent())
    kb = Qt.TextInteractionFlag.LinksAccessibleByKeyboard
    assert linked.textInteractionFlags() & kb
    assert not plain.textInteractionFlags() & kb      # negative control: no handler, no tab stop
    assert QEvent.Type.Show == QShowEvent().type()


# ── 8. Run tab before anything ran ──────────────────────────────────────────────
def test_run_log_starts_with_an_explanation_and_validate_is_in_more(window):
    from prestus_nexus.ui.main_window import RUN
    page = window._page(RUN)
    assert page.log_stack.is_empty()
    assert "load_parameters" not in "".join(lbl.text() for lbl in page.findChildren(QLabel)
                                            if lbl.isVisibleTo(page))
    assert page.b_validate.isHidden() and page.act_validate in page.b_more.menu().actions()
    page._append("hello")
    assert not page.log_stack.is_empty() and "hello" in page.log.toPlainText()


# ── 9. Results overview digits ──────────────────────────────────────────────────
def test_overview_numbers_have_three_significant_digits():
    from prestus_nexus import itrusst_report as ir
    assert ir.fmt(0.737249, "°C") == "0.737 °C"
    assert ir.fmt(None) == ir.NA


# ── 10. no site-specific example host ───────────────────────────────────────────
def test_ssh_placeholders_are_generic(window):
    from prestus_nexus.ui.main_window import RUN
    start, run = window.pages["__start__"], window._page(RUN)
    texts = [w.placeholderText() for page in (start, run) for w in page.findChildren(type(run.r_host))]
    assert texts and not any("dccn" in t or "mentat" in t for t in texts)
