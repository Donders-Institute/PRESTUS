"""MATLAB's start-up path warnings (stale pathdef.m) collapse to one line in the Run tab's log."""

import os
import sys

import pytest

from prestus_nexus.matlab_log import PathWarningFilter

# Both forms MATLAB prints under -batch, a stack line, and output around them
# (MATLAB R2023b -batch on macOS writes a backspace after '[' and after ']': as captured)
TWO_LINE = "".join(f"[\bWarning: Name is nonexistent or not a directory:\n/share/repo/.git/objects/{h}]\b \n"
                   for h in ("af", "b0", "b1"))
ONE_LINE = ("[Warning: Name is nonexistent or not a directory: /share/repo/.git/objects/b2] \n"
            "[\b> In path (line 109)]\b \n")
BEFORE = "MATLAB is starting\n"
AFTER = ("[Warning: Grid too coarse] \n"            # another warning: left alone
         "PRESTUS: acoustic simulation\n")
OUTPUT = BEFORE + TWO_LINE + ONE_LINE + AFTER


def _run(chunks: list[str]) -> tuple[str, PathWarningFilter]:
    f = PathWarningFilter()
    shown = [f.feed(c) for c in chunks] + [f.flush()]
    return "\n".join(x for x in shown if x), f


def _lines(text: str) -> list[str]:
    return [x.strip() for x in text.splitlines() if x.strip()]


def _check(shown: str, f: PathWarningFilter) -> None:
    lines = _lines(shown)
    assert lines[0] == "MATLAB is starting" and lines[-2:] == ["[Warning: Grid too coarse]",
                                                              "PRESTUS: acoustic simulation"]
    summary = [x for x in lines if x.startswith("MATLAB's saved path")]
    assert len(summary) == 1 and len(lines) == 4
    assert "4 folders" in summary[0] and "under /share/repo/.git/objects" in summary[0]
    assert "nonexistent" not in shown and "In path" not in shown
    assert f.total == 4 and len(f.hidden) == 3 * 2 + 2           # every hidden line kept for Save log


def test_path_warnings_collapse_to_one_line():
    _check(*_run([OUTPUT]))


@pytest.mark.parametrize("cut", range(1, len(OUTPUT)))
def test_any_chunk_boundary_gives_the_same_log(cut):
    """Process output arrives in arbitrary pieces: every split point gives the same result."""
    _check(*_run([OUTPUT[:cut], OUTPUT[cut:]]))


def test_byte_by_byte():
    _check(*_run(list(OUTPUT)))


def test_output_ending_in_warnings_is_summarised_at_flush():
    shown, f = _run([BEFORE + TWO_LINE])
    assert _lines(shown)[-1].startswith("MATLAB's saved path lists 3 folders") and f.total == 3


def test_single_folder_names_it():
    shown, _ = _run([ONE_LINE + "next\n"])
    assert "lists 1 folder that do not exist (e.g. /share/repo/.git/objects/b2)" in shown


def test_output_without_path_warnings_is_unchanged():        # negative control
    text = BEFORE + AFTER + "progress 10%"
    shown, f = _run([text[:7], text[7:]])
    assert shown.replace("\n", "") == text.replace("\n", "") and f.total == 0 and not f.hidden


@pytest.mark.skipif(os.name == "nt", reason="POSIX shell")
def test_run_tab_log_and_saved_log(schema, prestus_root, tmp_path, monkeypatch):
    pytest.importorskip("PyQt6")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PyQt6.QtWidgets import QApplication, QFileDialog

    from prestus_nexus.equipment import EquipmentLibrary
    from prestus_nexus.model import ConfigModel
    from prestus_nexus.session import Session
    from prestus_nexus.ui.main_window import RUN, MainWindow

    app = QApplication.instance() or QApplication([])
    w = MainWindow(ConfigModel(schema, EquipmentLibrary(prestus_root)), Session(tmp_path / "s.yaml"),
                   prestus_root)
    page = w.pages[RUN]
    src = tmp_path / "out.txt"
    src.write_text(OUTPUT)
    page._start("Run", ["/bin/sh", "-c", f"cat '{src}'"], tmp_path)
    import time
    t0 = time.monotonic()
    while page.proc is not None and time.monotonic() - t0 < 10:
        app.processEvents()
        time.sleep(0.01)
    log = page.log.toPlainText()
    assert "nonexistent" not in log and log.count("MATLAB's saved path lists 4 folders") == 1
    assert "PRESTUS: acoustic simulation" in log
    saved = tmp_path / "run.log"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(saved), ""))
    page._save_log()
    text = saved.read_text()
    assert text.startswith(log) and text.count("Name is nonexistent or not a directory") == 4
    w.close()
    app.processEvents()


@pytest.mark.parametrize("folders, where", [
    (["/share/repo/.git/objects/af", "/share/repo/.git/objects/b0"], "under /share/repo/.git/objects"),
    ([r"C:\Users\me\PRESTUS\.git\objects\af", r"C:\Users\me\PRESTUS\.git\objects\b0"],
     r"under C:\Users\me\PRESTUS\.git\objects"),
    ([r"\\server\share\repo\x", r"\\server\share\repo\y"], r"under \\server\share\repo"),
    (["/af", "/b0"], "e.g. /af"),                             # only the root in common
    ([r"C:\af", r"D:\b0"], r"e.g. C:\af"),                    # different drives
])
def test_common_folder_keeps_matlabs_path_style(folders, where):
    """The summary names the folders as MATLAB printed them, whatever system the Nexus runs on."""
    text = "".join(f"[Warning: Name is nonexistent or not a directory: {d}] \n" for d in folders) + "next\n"
    shown, _ = _run([text])
    assert f"({where})" in shown
