"""Donders file-server shares mounted here (remote.parse_mounts) and the cluster home:
exact folder mappings for every mounted share, saving a study the cluster cannot see to
the cluster home (Run › Submit over SSH), and the free-water demo's default folder."""

import sys
from pathlib import Path

import pytest

from prestus_nexus import remote as rmt
from prestus_nexus.model import ConfigModel
from prestus_nexus.session import Session

MAC_MOUNTS = """\
/dev/disk3s1s1 on / (apfs, sealed, local, read-only, journaled)
//jdoe@fileserver.dccn.nl/project/3000000.01 on /Volumes/3000000.01 (smbfs, nodev, nosuid, mounted by jdoe)
//jdoe@fileserver.dccn.nl/project/3000000.01 on /Volumes/3000000.01-1 (smbfs, nodev, nosuid, mounted by jdoe)
//jdoe@fileserver.dccn.nl/home/mygroup/jdoe on /Volumes/jdoe (smbfs, nodev, nosuid, mounted by jdoe)
//jdoe@fileserver.dccn.nl/Project/3000001.01/my%20data on /Volumes/my data (smbfs, nodev, nosuid, mounted by jdoe)
//jdoe@fileserver.dccn.nl/groupshare/mygroup on /Volumes/mygroup (smbfs, nodev, nosuid, mounted by jdoe)
//me@otherserver.example.org/project/1 on /Volumes/1 (smbfs, nodev, nosuid, mounted by me)
map auto_home on /System/Volumes/Data/home (autofs, automounted, nobrowse)
"""
LINUX_MOUNTS = """\
//fileserver.dccn.nl/project/3000000.01 /mnt/proj\\040one cifs rw,relatime,vers=3.0 0 0
//fileserver.dccn.nl/home/mygroup/jdoe /mnt/home cifs rw,relatime 0 0
tmpfs /run tmpfs rw,nosuid,nodev 0 0
"""


# ── the mount table ─────────────────────────────────────────────────────
def test_parse_mounts_macos():
    assert rmt.parse_mounts(MAC_MOUNTS) == [
        ("/Volumes/3000000.01", "/project/3000000.01"),
        ("/Volumes/3000000.01-1", "/project/3000000.01"),      # a second mount: same cluster folder
        ("/Volumes/jdoe", "/home/mygroup/jdoe"),
        ("/Volumes/my data", "/project/3000001.01/my data"),     # %20 decoded, share name lower case
    ]                                                            # groupshare, other servers, autofs: not


def test_parse_mounts_linux():
    assert rmt.parse_mounts(LINUX_MOUNTS) == [("/mnt/proj one", "/project/3000000.01"),
                                              ("/mnt/home", "/home/mygroup/jdoe")]


def test_parse_mounts_negative_control():
    assert rmt.parse_mounts("") == []
    assert rmt.parse_mounts("//fileserver.dccn.nl/ on /Volumes/x (smbfs)") == []


def test_home_share_is_a_user_folder():
    shares = rmt.parse_mounts(MAC_MOUNTS)
    assert rmt.home_share(shares) == ("/Volumes/jdoe", "/home/mygroup/jdoe")
    assert rmt.home_share(shares, "jdoe") == ("/Volumes/jdoe", "/home/mygroup/jdoe")
    assert rmt.home_share(shares, "someone") is None              # another user's home
    assert rmt.home_share([("/Volumes/home", "/home")]) is None   # all of /home: whose folder?
    assert rmt.home_share([("/Volumes/g", "/home/mygroup")]) is None


def test_exact_mounts_win_over_the_broad_dccn_rule():
    r = rmt.RemoteHost("h", path_map=[("/Volumes", "/project")] + rmt.parse_mounts(MAC_MOUNTS))
    assert r.map_value("/Volumes/jdoe/PRESTUS/demo") == "/home/mygroup/jdoe/PRESTUS/demo"
    assert r.map_value("/Volumes/3000000.01-1/PRESTUS_dev") == "/project/3000000.01/PRESTUS_dev"
    assert r.map_value("/Volumes/2423053.01/raw") == "/project/2423053.01/raw"   # not mounted: the rule
    without = rmt.RemoteHost("h", path_map=[("/Volumes", "/project")])            # negative control
    assert without.map_value("/Volumes/jdoe/PRESTUS/demo") == "/project/jdoe/PRESTUS/demo"


def test_host_user_home_and_url():
    assert rmt.host_user("jdoe@mentat003.dccn.nl") == "jdoe" and rmt.host_user("mentat") == ""
    assert rmt.parse_home("motd\nPRESTUS_HOME=/home/mygroup/jdoe\n") == "/home/mygroup/jdoe"
    assert rmt.parse_home("Permission denied") is None
    assert rmt.home_share_url("jdoe@mentat003.dccn.nl", "/home/mygroup/jdoe") == \
        "smb://jdoe@fileserver.dccn.nl/home/mygroup/jdoe"
    argv = rmt.home_command(rmt.RemoteHost("me@login"))
    assert argv[0] == "ssh" and "PRESTUS_HOME" in argv[-1]


# ── the run page ────────────────────────────────────────────────────────
@pytest.fixture
def study(schema, prestus_root, tmp_path):
    """A free-water-demo-like study on this computer only, its run page submitting over SSH."""
    pytest.importorskip("PyQt6")
    from PyQt6.QtWidgets import QApplication
    from prestus_nexus.ui.main_window import RUN, MainWindow
    QApplication.instance() or QApplication([])
    folder = tmp_path / "prestus_water_demo"
    folder.mkdir()
    m = ConfigModel(schema)
    m.set("path.sim", str(folder / "prestus_sim"))
    m.set("path.anat", str(folder))
    m.set("path.seg", str(folder))
    m.save(folder / "config_water_demo.yaml")
    window = MainWindow(m, Session(tmp_path / "s.yaml"), prestus_root)
    page = window._page(RUN)
    page.remote_toggle.setChecked(True)
    page.r_host.setText("me@login")
    home = tmp_path / "home_mount"
    home.mkdir()
    return page, folder, home


class _Folder:
    """A study folder as written, resolving to itself: Path would print '/' as '\\' on
    Windows and prefix the working folder on resolve() for a Windows path on POSIX."""
    def __init__(self, text):
        self.text = text

    def __str__(self):
        return self.text

    def resolve(self):
        return self


@pytest.mark.parametrize("folder, value, expected", [
    ("C:\\Users\\me\\demo", "C:\\Users\\me\\demo\\prestus_sim", "D:\\home\\prestus_sim"),  # backslashes
    ("C:\\Users\\me\\demo", "c:/users/ME/demo/prestus_sim", "D:\\home/prestus_sim"),    # slashes, other case
    ("C:\\Users\\me\\demo", "C:\\Users\\me\\demo", "D:\\home"),                    # the folder itself
    ("C:\\Users\\me\\demo", "C:\\Users\\me\\demo2\\x", None),                     # negative: a sibling
    ("C:\\Users\\me\\demo", "/data/demo/prestus_sim", None),                      # negative: elsewhere
    ("/tmp/x/demo", "/tmp/x/demo/prestus_sim", "D:\\home/prestus_sim"),             # POSIX
    ("/tmp/x/demo", "/tmp/x/DEMO/prestus_sim", None),                               # POSIX keeps case
    ("/tmp/x/demo", "/tmp/x/demo2", None),                                          # negative: a sibling
])
def test_rebased_on_every_os(folder, value, expected):
    """Windows and POSIX paths on every runner, as strings, so the result does not depend
    on the OS the test runs on."""
    pytest.importorskip("PyQt6")
    from prestus_nexus.ui.run_page import RunPage
    assert RunPage._rebased(value, _Folder(folder), "D:\\home") == expected


def _mount_home(monkeypatch, home):
    monkeypatch.setattr(rmt, "mounted_shares", lambda max_age=10.0: [(str(home), "/home/grp/me")])


def _dialogs(monkeypatch, click=None, answer=None):
    from PyQt6.QtWidgets import QMessageBox
    shown, asked = [], []
    monkeypatch.setattr(QMessageBox, "exec", lambda self: shown.append(self) or 0)
    if click is not None:
        monkeypatch.setattr(QMessageBox, "clickedButton", lambda self: self.action_buttons.get(click))
    if answer is not None:
        monkeypatch.setattr(QMessageBox, "question", lambda *a, **k: asked.append(a[2]) or answer)
    return shown, asked


def test_remote_adds_mounted_shares_as_mappings(study, monkeypatch):
    page, _folder, _home = study
    page.r_map.add_row("/Volumes/jdoe", "/home/custom")              # the user's own row stays
    monkeypatch.setattr(rmt, "mounted_shares", lambda max_age=10.0: rmt.parse_mounts(MAC_MOUNTS))
    rows = page._remote().path_map
    assert ("/Volumes/jdoe", "/home/custom") in rows and ("/Volumes/jdoe", "/home/mygroup/jdoe") not in rows
    assert ("/Volumes/3000000.01-1", "/project/3000000.01") in rows
    assert ["/Volumes/3000000.01-1", "/project/3000000.01"] in page.window.session.get(rmt.MAP_KEY)


@pytest.mark.parametrize("local_only", ["default", "none"])
def test_save_to_cluster_home_moves_the_study_and_submits_from_there(study, monkeypatch, local_only):
    """Every path into the study folder moves, also one the plan keeps rather than blocks:
    with no local-only prefixes (a Linux workstation, the cluster's /scratch), path.sim,
    not made yet, is 'kept' while path.anat, which exists here, blocks."""
    from PyQt6.QtWidgets import QMessageBox
    page, folder, home = study
    if local_only == "none":
        if sys.platform == "win32":
            pytest.skip("a POSIX case: classify_value blocks every drive-letter path")
        monkeypatch.setattr(rmt, "LOCAL_ONLY", ())
        r = rmt.RemoteHost("me@login", path_map=[(str(home), "/home/grp/me")])
        kinds = {k: rmt.classify_value(r, k, page.model.get(k))[0] for k in ("path.sim", "path.anat")}
        assert kinds == {"path.sim": "kept", "path.anat": "blocked"}    # the case that failed
    _mount_home(monkeypatch, home)
    shown, asked = _dialogs(monkeypatch, click=page.HOME_SAVE, answer=QMessageBox.StandardButton.Yes)
    calls = []
    out = page._paths_for_host(page._remote(), [("", page.model)], runner=lambda a: calls.append(a) or (0, ""))
    assert out is page.RETRY and not calls                              # moved; nothing sent yet
    box, = shown
    assert page.HOME_SAVE in box.action_buttons
    assert asked and "limited quota" in asked[0] and str(home / "PRESTUS" / folder.name) in asked[0]
    dest = home / "PRESTUS" / folder.name
    m = page.model
    assert m.path == dest / "config_water_demo.yaml" and m.path.exists() and not m.unwritten
    assert m.get("path.sim") == str(dest / "prestus_sim") and m.get("path.anat") == str(dest)
    assert (str(home), "/home/grp/me") in page.r_map.rows()
    assert (folder / "config_water_demo.yaml").exists()                 # the old one is left alone
    shown.clear()
    out = page._paths_for_host(page._remote(), [("", m)], runner=lambda a: (0, "PRESTUS_CHECK_DONE\n"))
    assert out is not None and out is not page.RETRY and not shown      # now it goes through
    _r, over = out
    assert ("path.sim", "/home/grp/me/PRESTUS/prestus_water_demo/prestus_sim") in over[""]


def test_declining_the_move_changes_nothing(study, monkeypatch):
    from PyQt6.QtWidgets import QMessageBox
    page, folder, home = study
    _mount_home(monkeypatch, home)
    _dialogs(monkeypatch, click=page.HOME_SAVE, answer=QMessageBox.StandardButton.No)
    before = page.model.path
    assert page._paths_for_host(page._remote(), [("", page.model)], runner=lambda a: (0, "")) is None
    assert page.model.path == before and page.model.get("path.sim") == str(folder / "prestus_sim")
    assert not (home / "PRESTUS").exists()     # (the mounted home is a folder mapping either way)


@pytest.mark.parametrize("case", ["outside_folder", "sequential"])
def test_no_home_offer_when_the_study_would_not_move_whole(study, monkeypatch, tmp_path, case):
    page, folder, home = study
    _mount_home(monkeypatch, home)
    shown, _ = _dialogs(monkeypatch)
    models = [("", page.model)]
    if case == "outside_folder":
        other = tmp_path / "t1"
        other.mkdir()
        page.model.set("path.anat", str(other))                      # an input elsewhere would stay behind
    else:
        models.append((str(folder / "step2.yaml"), page.model))      # a chain: its configs would not move
    page._paths_for_host(page._remote(), models, runner=lambda a: (0, ""))
    box, = shown
    assert box.action_buttons == {}


def test_home_not_mounted_offers_to_connect_it_on_macos(study, monkeypatch):
    from PyQt6.QtWidgets import QMessageBox
    page, _folder, _home = study
    page.r_map.add_row("/Volumes", "/project")                      # the usual Donders mapping only
    monkeypatch.setattr(sys, "platform", "darwin")
    shown, _ = _dialogs(monkeypatch, click=page.HOME_CONNECT)
    told, opened = [], []
    monkeypatch.setattr(QMessageBox, "information", lambda *a, **k: told.append(a[2]))
    import subprocess
    monkeypatch.setattr(subprocess, "Popen", lambda argv, *a, **k: opened.append(argv))
    out = page._paths_for_host(page._remote(), [("", page.model)],
                               runner=lambda a: (0, "PRESTUS_HOME=/home/grp/me\n"))
    assert out is None and page.HOME_CONNECT in shown[0].action_buttons
    assert opened == [["open", "smb://me@fileserver.dccn.nl/home/grp/me"]]
    assert told and "submit again" in told[0]


def test_home_not_mounted_elsewhere_no_button(study, monkeypatch):
    page, _folder, _home = study
    page.r_map.add_row("/Volumes", "/project")
    monkeypatch.setattr(sys, "platform", "linux")
    shown, _ = _dialogs(monkeypatch)
    page._paths_for_host(page._remote(), [("", page.model)], runner=lambda a: (0, ""))
    assert shown[0].action_buttons == {}


# ── the free-water demo ─────────────────────────────────────────────────
@pytest.mark.parametrize("ssh_on, mounted, in_home", [(True, True, True), (True, False, False),
                                                      (False, True, False)])
def test_demo_goes_to_the_cluster_home_when_submitting_over_ssh(schema, prestus_root, tmp_path, monkeypatch,
                                                                ssh_on, mounted, in_home):
    pytest.importorskip("PyQt6")
    from PyQt6.QtWidgets import QApplication
    from prestus_nexus import demo
    from prestus_nexus.equipment import EquipmentLibrary
    from prestus_nexus.ui.main_window import START, MainWindow
    app = QApplication.instance() or QApplication([])
    home = tmp_path / "home_mount"
    home.mkdir()
    if mounted:
        _mount_home(monkeypatch, home)
    session = Session(tmp_path / "s.yaml")
    session.set("remote_enabled", ssh_on)
    session.set("remote_host", "me@login")
    w = MainWindow(ConfigModel(schema, EquipmentLibrary(prestus_root)), session, prestus_root)
    new = w.new_water_demo()
    expected = (home / "PRESTUS" / "prestus_water_demo") if in_home else \
        (Path.home() / "prestus_water_demo")
    assert new.model.path == expected.resolve() / demo.DEMO_NAME
    note = new.pages[START].folder_files.text()
    assert ("cluster home" in note) == in_home and ("limited quota" in note) == in_home
    for x in (new, w):
        x.dirty = False
        x.close()
    app.processEvents()
