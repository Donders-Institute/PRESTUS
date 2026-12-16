"""Submitting over SSH: every config path is translated, kept, or stops the submit
(remote.classify_paths); several folder mappings; the one-call host check."""

import shlex
import subprocess

import pytest

from prestus_nexus import remote as rmt
from prestus_nexus.model import ConfigModel
from prestus_nexus.session import Session

DCCN = [("/Volumes", "/project")]
PATH_KINDS = ("dir", "file", "path", "strlist")


def _path_keys(schema):
    """Every config key the schema calls a path (or a list of them)."""
    return [n.path for n in schema.nodes() if not n.is_group and n.kind in PATH_KINDS]


def _plan(model, path_map):
    return rmt.classify_paths(model, rmt.RemoteHost("h", path_map=path_map))


def _value(kind, text):
    return [text] if kind == "strlist" else text


# ── folder mappings ──────────────────────────────────────────────────────
def test_longest_mapping_wins_and_dccn_rule_covers_every_share():
    r = rmt.RemoteHost("h", path_map=[("/Volumes", "/project"),
                                      ("/Volumes/2425122.01/scratch", "/scratch/me")])
    assert r.map_value("/Volumes/2425122.01/data/sub-001") == "/project/2425122.01/data/sub-001"
    assert r.map_value("/Volumes/2423053.01/amythal_raw") == "/project/2423053.01/amythal_raw"
    assert r.map_value("/Volumes/2425122.01/scratch/run1") == "/scratch/me/run1"
    assert r.to_remote("/Volumes/2425122.01/scratch") == "/scratch/me"
    assert r.map_value("/Volumesx/a") is None


def test_session_mappings_list_and_legacy_pair(tmp_path):
    s = Session(tmp_path / "s.yaml")
    assert rmt.session_path_map(s) == []
    s.set("remote_local_prefix", "/Volumes/2425122.01")          # the single pair before the list
    s.set("remote_remote_prefix", "/project/2425122.01")
    assert rmt.session_path_map(s) == [("/Volumes/2425122.01", "/project/2425122.01")]
    rmt.set_session_path_map(s, [("/Volumes", "/project"), ("", "/x"), ("Z:\\p", "/project/p")])
    assert rmt.session_path_map(s) == [("/Volumes", "/project"), ("Z:\\p", "/project/p")]
    rmt.set_session_path_map(s, [])                               # emptied on purpose: no fallback
    assert rmt.session_path_map(s) == []
    s.set("remote_host", "me@login")
    s.set("remote_enabled", True)
    rmt.set_session_path_map(s, DCCN)
    assert rmt.host_from_session(s).path_map == DCCN


def test_dccn_suggestion_per_platform():
    assert rmt.suggested_mappings("darwin") == [("/Volumes", "/project")]
    (local, remote), = rmt.suggested_mappings("windows")
    assert remote == "/project"
    r = rmt.RemoteHost("h", path_map=[(local, remote)])
    assert r.map_value(local + "\\2425122.01\\data") == "/project/2425122.01/data"
    assert rmt.suggested_mappings("linux") == []


# ── every path key of the schema: translated, kept, or blocked ──────────
@pytest.mark.parametrize("case", ["mapped", "kept", "blocked", "template"])
def test_every_schema_path_key_is_classified(schema, case):
    nodes = {n.path: n for n in schema.nodes()}
    keys = _path_keys(schema)
    assert len(keys) > 30                                   # the schema's path keys, not a hand list
    for key in keys:
        kind = nodes[key].kind
        m = ConfigModel(schema)
        text = {"mapped": "/Volumes/2425122.01/a/b", "kept": "/project/2425122.01/a/b",
                "blocked": "/Users/me/a/b", "template": "m2m_sub-%03d/T1.nii.gz"}[case]
        m.set(key, _value(kind, text))
        plan = _plan(m, [("/Volumes/2425122.01", "/project/2425122.01")])
        if case == "mapped":
            assert (key, _value(kind, "/project/2425122.01/a/b")) in plan.mapped, key
            assert not plan.blocked, key
        elif case == "kept":
            assert not plan.mapped and not plan.blocked, key
            if kind != "strlist":
                assert (key, text) in plan.kept, key
        elif case == "blocked":
            want = f"{key}[1]" if kind == "strlist" else key
            assert [b.key for b in plan.blocked] == [want], key
            assert plan.blocked[0].value == text and plan.blocked[0].fix, key
            assert not plan.mapped, key
        else:                                               # relative templates stay as they are
            assert not plan.mapped and not plan.blocked and not plan.kept, key


def test_values_that_exist_here_block(schema, tmp_path):
    m = ConfigModel(schema)
    m.set("path.sim", str(tmp_path))                          # a folder on this computer
    m.set("startup.fsl_bin_path", "/home/nobody/not-here/fsl/bin")   # a cluster home: kept
    plan = _plan(m, DCCN)
    assert [b.key for b in plan.blocked] == ["path.sim"]
    assert ("startup.fsl_bin_path", "/home/nobody/not-here/fsl/bin") in plan.kept


def test_todays_three_keys_block_then_pass_with_dccn_rule(schema):
    """config_nexus_amythal_results: anat/seg on an unmapped share and the Mac SimNIBS."""
    m = ConfigModel(schema)
    m.set("path.anat", "/Volumes/2423053.01/amythal_sim/amythal_sim_pre/data/simnibs")
    m.set("path.seg", "/Volumes/2423053.01/amythal_sim/amythal_sim_pre/data/simnibs")
    m.set("path.sim", "/Volumes/2425122.01/PRESTUS_dev/data/tussim/legacy_amythal_post_localite")
    m.set("startup.simnibs_bin_path", "/Users/julian.kosciessa/SimNIBS/bin")
    plan = _plan(m, [("/Volumes/2425122.01", "/project/2425122.01")])
    assert sorted(b.key for b in plan.blocked) == ["path.anat", "path.seg", "startup.simnibs_bin_path"]
    fix = {b.key: b.fix for b in plan.blocked}
    assert "SimNIBS" in fix["startup.simnibs_bin_path"] and "mapping" in fix["path.seg"]
    plan = _plan(m, DCCN)
    assert [b.key for b in plan.blocked] == ["startup.simnibs_bin_path"]   # a mapping cannot fix it
    assert ("path.seg", "/project/2423053.01/amythal_sim/amythal_sim_pre/data/simnibs") in plan.mapped


def test_transducer_values_are_checked_per_transducer(schema):
    m = ConfigModel(schema)
    m.add_transducer()
    m.set("transducer(1).library_path", "/Volumes/2425122.01/lib")
    m.set("transducer(2).library_path", "/Users/me/lib")
    plan = _plan(m, DCCN)
    assert ("transducer(1).library_path", "/project/2425122.01/lib") in plan.mapped
    assert [b.key for b in plan.blocked] == ["transducer(2).library_path"]


def test_windows_paths(schema):
    m = ConfigModel(schema)
    m.set("path.anat", "Z:\\2425122.01\\anat")
    m.set("path.seg", "C:\\Users\\me\\seg")
    plan = _plan(m, [("Z:\\2425122.01", "/project/2425122.01")])
    assert ("path.anat", "/project/2425122.01/anat") in plan.mapped
    assert [b.key for b in plan.blocked] == ["path.seg"]


def test_negative_control_all_paths_mapped(schema):
    m = ConfigModel(schema)
    for key in ("path.anat", "path.seg", "path.sim", "path.localite_raw", "path.localite_t1"):
        m.set(key, f"/Volumes/2423053.01/{key}")
    m.set("startup.simnibs_bin_path", "/home/me/.conda/envs/simnibs/bin")
    m.set("startup.paths_to_add", ["/Volumes/2425122.01/tools/a", "/project/2425122.01/tools/b"])
    plan = _plan(m, DCCN)
    assert not plan.blocked
    assert ("startup.paths_to_add", ["/project/2425122.01/tools/a", "/project/2425122.01/tools/b"]) \
        in plan.mapped


def test_string_lists_reach_matlab_as_cells():
    cell = rmt._overrides_cell([("startup.paths_to_add", ["/project/a", "/project/b"]),
                                ("grid.size", [1, 2])])
    assert cell == "{'startup.paths_to_add', {'/project/a', '/project/b'}; 'grid.size', [1 2]}"


# ── host check: one ssh call ─────────────────────────────────────────────
def _localite_model(schema):
    m = ConfigModel(schema)
    m.set("subject_id", 1)
    m.set("path.anat", "/Volumes/2423053.01/simnibs")
    m.set("path.t1_pattern", "m2m_sub-%03d/T1.nii.gz")
    m.set("path.seg", "/Volumes/2423053.01/simnibs")
    m.set("path.sim", "/Volumes/2425122.01/tussim/run")
    m.set("path.localite_raw", "/Volumes/2423053.01/raw")
    m.set("path.localite_t1", "/Volumes/2423053.01/loc_t1")
    m.set("startup.simnibs_bin_path", "/home/me/simnibs/bin")
    return m


def test_host_checks_cover_inputs(schema):
    m = _localite_model(schema)
    checks = _plan(m, DCCN).checks
    assert ("path.anat", "/project/2423053.01/simnibs", "dir") in checks
    assert ("path.t1_pattern", "/project/2423053.01/simnibs/m2m_sub-001/T1.nii.gz", "file") in checks
    assert ("startup.simnibs_bin_path", "/home/me/simnibs/bin", "charm") in checks
    assert ("path.seg", "/project/2423053.01/simnibs", "parent") in checks
    assert not any(k.startswith("path.localite") for k, *_ in checks)    # placement is not localite
    m.set("placement.mode", "localite")
    keys = [k for k, *_ in _plan(m, DCCN).checks]
    assert "path.localite_raw" in keys and "path.localite_t1" in keys


def test_host_check_is_one_ssh_call_and_parses_missing(schema):
    plan = _plan(_localite_model(schema), DCCN)
    calls = []

    def runner(argv):
        calls.append(argv)
        return 0, ("PRESTUS_MISSING\tpath.anat\t/project/2423053.01/simnibs\tfolder not found\n"
                   "PRESTUS_CHECK_DONE\n")
    done, missing, err = rmt.run_host_check(rmt.RemoteHost("me@login", path_map=DCCN), plan.checks, runner)
    assert len(calls) == 1 and calls[0][0] == "ssh" and "me@login" in calls[0]
    assert done and missing == [("path.anat", "/project/2423053.01/simnibs", "folder not found")]
    done, missing, err = rmt.run_host_check(rmt.RemoteHost("me@login", path_map=DCCN), plan.checks,
                                            lambda argv: (255, "Permission denied (publickey)."))
    assert not done and "Permission denied" in err                   # no answer: blocks too
    assert rmt.run_host_check(rmt.RemoteHost("h"), [], runner) == (True, [], "")


@pytest.mark.posix
def test_host_check_script_runs_in_bash(tmp_path):
    (tmp_path / "simnibs").mkdir()
    (tmp_path / "ro").mkdir()
    (tmp_path / "ro").chmod(0o555)
    checks = [("path.anat", str(tmp_path), "dir"), ("path.t1_pattern", str(tmp_path / "no.nii"), "file"),
              ("startup.simnibs_bin_path", str(tmp_path / "simnibs"), "charm"),
              ("path.sim", str(tmp_path / "new" / "deeper"), "parent"),
              ("path.seg", str(tmp_path / "ro" / "new"), "parent"),
              ("path.x", str(tmp_path / "ro"), "parent")]
    argv = rmt.host_check_command(rmt.RemoteHost("h"), checks)
    script = shlex.split(argv[-1])[-1]                                   # what 'bash -lc' runs
    try:
        out = subprocess.run(["bash", "-c", script], capture_output=True, text=True).stdout
    finally:
        (tmp_path / "ro").chmod(0o755)
    done, missing = rmt.parse_host_check(out)
    assert done
    assert sorted(k for k, *_ in missing) == ["path.seg", "path.t1_pattern", "startup.simnibs_bin_path"]


# ── the Run page: blocks with a dialog, never submits ────────────────────
@pytest.fixture
def run_page(schema, prestus_root, tmp_path):
    pytest.importorskip("PyQt6")
    from PyQt6.QtWidgets import QApplication
    from prestus_nexus.ui.main_window import RUN, MainWindow
    QApplication.instance() or QApplication([])
    m = ConfigModel(schema)
    m.save(tmp_path / "config_r.yaml")
    window = MainWindow(m, Session(tmp_path / "s.yaml"), prestus_root)
    page = window._page(RUN)
    page.remote_toggle.setChecked(True)
    page.r_host.setText("me@login")
    return page


def test_run_page_blocks_unmapped_paths_without_submit_anyway(run_page, schema, monkeypatch):
    from PyQt6.QtWidgets import QMessageBox
    shown = []
    monkeypatch.setattr(QMessageBox, "exec", lambda self: shown.append(self) or 0)
    page = run_page
    page.r_map.suggestion = ("/Volumes", "/project")
    page.r_map.add_row("/Volumes/2425122.01", "/project/2425122.01")
    m = _localite_model(schema)
    m.set("startup.simnibs_bin_path", "/Users/me/SimNIBS/bin")
    r = page._remote()
    calls = []
    assert page._paths_for_host(r, [("", m)], runner=lambda a: calls.append(a) or (0, "")) is None
    assert not calls                                                    # stopped before any ssh
    box, = shown
    text = box.informativeText()
    assert "path.anat" in text and "startup.simnibs_bin_path" in text and "/Users/me/SimNIBS/bin" in text
    labels = [b.text() for b in box.buttons()]
    assert not any("anyway" in t.lower() for t in labels)
    assert box.add_button is not None and "/Volumes → /project" in box.add_button.text()


def test_run_page_offer_adds_dccn_mapping_then_checks_host(run_page, schema, monkeypatch):
    from PyQt6.QtWidgets import QMessageBox
    shown = []
    monkeypatch.setattr(QMessageBox, "exec", lambda self: shown.append(self) or 0)
    monkeypatch.setattr(QMessageBox, "clickedButton", lambda self: self.add_button)
    page = run_page
    page.r_map.suggestion = ("/Volumes", "/project")
    page.r_map.add_row("/Volumes/2425122.01", "/project/2425122.01")
    m = _localite_model(schema)
    out = page._paths_for_host(page._remote(), [("", m)],
                               runner=lambda a: (0, "PRESTUS_CHECK_DONE\n"))
    assert len(shown) == 1 and out is not None
    r, over = out
    assert ("/Volumes", "/project") in r.path_map
    assert ("path.anat", "/project/2423053.01/simnibs") in over[""]
    assert ["/Volumes", "/project"] in page.window.session.get(rmt.MAP_KEY)


def test_run_page_blocks_paths_missing_on_host(run_page, schema, monkeypatch):
    from PyQt6.QtWidgets import QMessageBox
    shown = []
    monkeypatch.setattr(QMessageBox, "exec", lambda self: shown.append(self) or 0)
    page = run_page
    page.r_map.add_row("/Volumes", "/project")
    m = _localite_model(schema)
    out = page._paths_for_host(page._remote(), [("", m)], runner=lambda a: (
        0, "PRESTUS_MISSING\tstartup.simnibs_bin_path\t/home/me/simnibs/bin\tno charm in this folder\n"
           "PRESTUS_CHECK_DONE\n"))
    assert out is None and "no charm" in shown[0].informativeText()
    shown.clear()
    out = page._paths_for_host(page._remote(), [("", m)], runner=lambda a: (0, "PRESTUS_CHECK_DONE\n"))
    assert out is not None and not shown                                # negative control


def test_mapping_editor_rows(run_page):
    ed = run_page.r_map
    ed.add_row("/Volumes/a", "/project/a")
    assert ed.add_row("/Volumes/a/", "/project/a") == -1               # same mapping once
    ed.add_row("", "")                                                  # an empty row is ignored
    assert ed.rows() == [("/Volumes/a", "/project/a")]
    ed.table.selectRow(0)
    ed.remove_selected()
    assert ed.rows() == []
