"""Help ▸ Check for updates…: compare the PRESTUS checkout with the newest version of the
chosen channel (releases, optionally with release candidates, or development versions) and,
when asked, move to it (update.py does the work; here it runs off the GUI thread). The
choice is kept in the session (update_channel, update_prereleases)."""

from __future__ import annotations

from pathlib import Path

from PyQt6.QtCore import Qt, QThread, pyqtSignal
from PyQt6.QtWidgets import (QCheckBox, QComboBox, QDialog, QDialogButtonBox, QHBoxLayout, QLabel,
                             QMessageBox, QPlainTextEdit, QVBoxLayout)

from .. import update
from . import style

CHANNEL_LABELS = {"release": "Releases", "development": "Development versions (unstable)"}


class _Worker(QThread):
    """Runs one update.py call; `done` carries its return value."""
    done = pyqtSignal(object)
    line = pyqtSignal(str)

    def __init__(self, fn, parent=None):
        super().__init__(parent)
        self._fn = fn

    def run(self) -> None:
        try:
            self.done.emit(self._fn(self.line.emit))
        except Exception as err:  # reported: in the dialog, never lost in the thread
            self.done.emit(err)


class UpdateDialog(QDialog):
    def __init__(self, prestus_root: Path, parent=None, remote: str = update.REPO_URL,
                 session=None):
        super().__init__(parent)
        self.setWindowTitle("PRESTUS updates")
        self.root, self.remote, self.session = Path(prestus_root), remote, session
        self.status: update.Status | None = None
        self.result_: update.Result | None = None
        self._worker: _Worker | None = None

        v = QVBoxLayout(self)
        row = QHBoxLayout()
        row.addWidget(QLabel("Updates:"))
        self.channel = QComboBox()
        for key, label in CHANNEL_LABELS.items():
            self.channel.addItem(label, key)
        saved = session.get("update_channel", None) if session is not None else None
        start = saved if saved in update.CHANNELS else update.default_channel(self.root)
        self.channel.setCurrentIndex(update.CHANNELS.index(start))
        self.channel.setToolTip("Releases are tested versions. Development versions are the "
                                "newest state of PRESTUS: " + update.DEV_WARNING)
        row.addWidget(self.channel)
        self.prereleases = QCheckBox("Include release candidates")
        self.prereleases.setToolTip("Release candidates (e.g. v0.7.0-rc1) come before a release, "
                                    "for testing. The release itself replaces them when it is out.")
        self.prereleases.setChecked(bool(session.get("update_prereleases", False)) if session is not None
                                    else False)
        row.addWidget(self.prereleases)
        row.addStretch(1)
        v.addLayout(row)
        self.headline = QLabel("<b>Checking for a new version…</b>")
        self.headline.setTextFormat(Qt.TextFormat.RichText)
        self.details = QLabel()
        self.details.setWordWrap(True)
        self.details.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.technical = QLabel()               # the git state: small print for maintainers
        self.technical.setWordWrap(True)
        self.technical.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.technical.setStyleSheet(f"color: {style.active()['ink3']}; font-size: 11px; "
                                     "padding-top: 8px;")
        self.log = QPlainTextEdit(readOnly=True)
        self.log.setVisible(False)
        self.buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        self.update_btn = self.buttons.addButton("Update…", QDialogButtonBox.ButtonRole.ActionRole)
        self.update_btn.setEnabled(False)
        self.update_btn.clicked.connect(self.start_update)
        self.buttons.rejected.connect(self.reject)
        for w in (self.headline, self.details, self.log, self.technical, self.buttons):
            v.addWidget(w)
        self.setMinimumWidth(560)
        self._sync_prerelease_box()
        self.channel.currentIndexChanged.connect(self._choice_changed)
        self.prereleases.toggled.connect(self._choice_changed)

    # ── the channel ──────────────────────────────────────────────────────
    def channel_key(self) -> str:
        return self.channel.currentData()

    def _sync_prerelease_box(self) -> None:
        self.prereleases.setVisible(self.channel_key() == "release")

    def _choice_changed(self, *_a) -> None:
        self._sync_prerelease_box()
        if self.session is not None:
            self.session.set("update_channel", self.channel_key())
            self.session.set("update_prereleases", self.prereleases.isChecked())
        if self._worker is not None and self._worker.isRunning():
            self._worker.wait()
        self.start_check()

    # ── checking ─────────────────────────────────────────────────────────
    def start_check(self) -> None:
        self.status = None
        self.update_btn.setEnabled(False)
        self.headline.setText("<b>Checking for a new version…</b>")
        channel, pre = self.channel_key(), self.prereleases.isChecked()
        self._run(lambda _log: update.check(self.root, self.remote, channel, pre), self.show_status)

    def show_status(self, st) -> None:
        if isinstance(st, Exception):
            self.headline.setText("<b>The check failed</b>")
            self.details.setText(str(st))
            return
        self.status = st
        self.headline.setText(f"<b>{st.headline()}</b>")
        self.details.setText("\n\n".join(st.lines()[1:]))
        self.technical.setText("\n".join(t for t in (f"Folder: {st.root}", st.technical()) if t))
        if st.can_switch:
            self.update_btn.setText(f"Switch to {st.latest}…")
            self.update_btn.setEnabled(True)
        else:
            name = "the latest development version" if st.development else st.latest
            self.update_btn.setText(f"Update to {name}…" if name else "Update…")
            self.update_btn.setEnabled(st.can_update)

    # ── updating ─────────────────────────────────────────────────────────
    def confirm(self) -> bool:
        """Ask before the checkout moves (running simulations would switch code)."""
        st = self.status
        box = QMessageBox(self)
        box.setWindowTitle("PRESTUS updates")
        box.setIcon(QMessageBox.Icon.Question)
        notes = [update.RUNNING_JOBS_NOTE]
        if st.can_switch:
            box.setText(f"Switch PRESTUS to {st.target_name}?")
            notes.insert(0, "This can be an older version than the one in this folder; configs "
                            "that use newer settings may then not load. The version in this "
                            "folder is kept.")
        else:
            box.setText(f"Update PRESTUS to {st.target_name}?")
            if st.development:
                notes.insert(0, update.DEV_WARNING)
        box.setInformativeText("\n\n".join(notes + [f"Folder: {self.root}"]))
        go = box.addButton("Switch" if st.can_switch else "Update", QMessageBox.ButtonRole.AcceptRole)
        box.setDefaultButton(box.addButton(QMessageBox.StandardButton.Cancel))
        box.exec()
        return box.clickedButton() is go

    def start_update(self) -> None:
        st = self.status
        if st is None or not (st.can_update or st.can_switch) or not self.confirm():
            return
        self.update_btn.setEnabled(False)
        self.channel.setEnabled(False)
        self.prereleases.setEnabled(False)
        self.headline.setText(f"<b>{'Switching' if st.can_switch else 'Updating'} to {st.target_name}…</b>")
        self.log.setVisible(True)
        target = None if st.development else st.latest
        channel, pre, switch = st.channel, st.prereleases, st.can_switch
        self._run(lambda log: update.apply(self.root, target, self.remote, log=log, channel=channel,
                                           prereleases=pre, switch=switch),
                  self.show_result)

    def show_result(self, res) -> None:
        if isinstance(res, Exception):
            self.headline.setText("<b>The update failed</b>")
            self.log.appendPlainText(str(res))
            return
        self.result_ = res
        if not res.ok:
            self.headline.setText("<b>PRESTUS was not updated</b>")
        elif res.changed:
            name = "the latest development version" if res.target == update.DEV_BRANCH else res.target
            self.headline.setText(f"<b>PRESTUS is now on {name}: restart the Nexus</b>")
            self.details.setVisible(False)                 # the check is out of date
            self.technical.setText(f"Folder: {self.root}")
        else:
            self.headline.setText("<b>PRESTUS is up to date</b>")

    # ── plumbing ─────────────────────────────────────────────────────────
    def _run(self, fn, then) -> None:
        worker = self._worker = _Worker(fn, self)
        worker.line.connect(self.log.appendPlainText)
        # a check superseded by a newer one (the channel changed) must not overwrite it
        worker.done.connect(lambda r, w=worker: then(r) if w is self._worker else None)
        worker.start()

    def reject(self) -> None:
        if self._worker is not None and self._worker.isRunning():
            self._worker.wait()                # git finishes its step; never killed half-way
        super().reject()


def show_update_dialog(prestus_root: Path, parent=None) -> None:
    dialog = UpdateDialog(prestus_root, parent, session=getattr(parent, "session", None))
    dialog.start_check()
    dialog.exec()
