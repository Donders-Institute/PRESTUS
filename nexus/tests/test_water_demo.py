"""Free-water demo: the study config it writes, and the File menu / QuickStart route to it."""

import os
from pathlib import Path

import pytest

from prestus_nexus import demo, yamlio

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


def test_demo_takes_the_example_settings_and_fills_the_paths(prestus_root, tmp_path):
    example = yamlio.load_file(demo.example_path(prestus_root))
    path = demo.write_water_demo(prestus_root, tmp_path / "demo")
    got = yamlio.load_file(path)
    assert path == (tmp_path / "demo" / demo.DEMO_NAME).resolve()
    assert got["path"] == {"sim": str((tmp_path / "demo" / "prestus_sim").resolve()),
                           "anat": str((tmp_path / "demo").resolve()),
                           "seg": str((tmp_path / "demo").resolve())}
    assert "platform" not in got                                   # the default, 'auto'
    for key in ("simulation", "grid", "modules", "transducer", "timing", "io"):
        assert got[key] == example[key]                            # nothing else changed
    assert got["simulation"]["medium"] == "water"
    assert got["simulation"]["live_view"] == 1 and got["modules"]["run_heating_sims"] == 1


def test_demo_config_has_no_errors(prestus_root, schema, tmp_path):
    from prestus_nexus import checks
    from prestus_nexus.equipment import EquipmentLibrary
    from prestus_nexus.model import ConfigModel
    path = demo.write_water_demo(prestus_root, tmp_path)
    model = ConfigModel.from_file(schema, path, EquipmentLibrary(prestus_root))
    errors = [f"{i.path}: {i.message}" for i in checks.all_issues(model) if i.level == "error"]
    assert errors == []


def test_menu_and_quickstart_open_the_demo_as_a_study(prestus_root, schema, tmp_path, monkeypatch):
    pytest.importorskip("PyQt6")
    from PyQt6.QtWidgets import QApplication, QFileDialog

    from prestus_nexus.equipment import EquipmentLibrary
    from prestus_nexus.model import ConfigModel
    from prestus_nexus.session import Session
    from prestus_nexus.ui.main_window import RUN, START, MainWindow

    app = QApplication.instance() or QApplication([])
    w = MainWindow(ConfigModel(schema, EquipmentLibrary(prestus_root)), Session(tmp_path / "s.yaml"),
                   prestus_root)
    names = [a.text() for a in w.menuBar().actions()[0].menu().actions()]
    assert "New free-water demo" in names and "New study from a head image" in names
    start = w.pages[START]
    assert start.own_btn.property("current") and not start.water_btn.property("current")   # a head study
    assert start.step_folder.isHidden()

    def no_dialog(*a, **k):
        raise AssertionError("the demo must not open a dialog unasked")
    monkeypatch.setattr(QFileDialog, "getExistingDirectory", no_dialog)
    start.water_btn.click()                                       # the QuickStart chooser: a ready study
    new = next(x for x in QApplication.topLevelWidgets()
               if isinstance(x, MainWindow) and x is not w and x.isVisible())
    m = new.model
    assert m.get("simulation.medium") == "water" and m.unwritten and new.dirty
    assert m.path == Path.home().resolve() / "prestus_water_demo" / demo.DEMO_NAME and not m.path.exists()
    s = new.pages[START]
    assert new.tabs.currentWidget() is s
    assert s.water_btn.property("current") and not s.own_btn.property("current")
    assert s.step_image.isHidden() and s.step_target.isHidden()    # water: Folder, Transducer, Check and run
    assert [x.badge.property("n") for x in (s.step_folder, s.step_tx, s.step_run)] == ["1", "2", "3"]
    assert s.tx_manual_lbl.isVisibleTo(s) and "250 kHz" in s.tx_manual_lbl.text()

    s.set_folder(tmp_path / "d")                                  # the Folder step (Change… sets it)
    assert m.path == (tmp_path / "d" / demo.DEMO_NAME).resolve()
    assert m.get("path.sim") == str((tmp_path / "d" / "prestus_sim").resolve())
    assert s.folder_edit.text() == str((tmp_path / "d").resolve())
    assert s.step_folder.state == "done" and s.step_tx.state == "done" and s.step_run.state == "done"
    s.run_btn.click()                                             # Check and run: saves, opens Run
    assert m.path.exists() and not m.unwritten and not new.dirty
    assert new.run_side.currentWidget() is new.pages[RUN]
    got = yamlio.load_file(m.path)
    assert got["simulation"]["medium"] == "water" and got["path"]["sim"] == m.get("path.sim")

    s.own_btn.click()                                             # the way back: a fresh head study
    back = next(x for x in QApplication.topLevelWidgets()
                if isinstance(x, MainWindow) and x not in (w, new) and x.isVisible())
    assert back.model.path is None and back.model.get("simulation.medium") == "layered"
    bs = back.pages[START]
    assert bs.own_btn.property("current") and bs.step_folder.isHidden()
    assert [x.badge.property("n") for x in (bs.step_image, bs.step_tx, bs.step_target, bs.step_run)] == \
        ["1", "2", "3", "4"]
    assert not bs.tx_manual_lbl.isVisibleTo(bs)
    back.close()
    app.processEvents()


def test_demo_asks_before_replacing_an_existing_config(prestus_root, schema, tmp_path, monkeypatch):
    pytest.importorskip("PyQt6")
    from PyQt6.QtWidgets import QApplication, QMessageBox

    from prestus_nexus.equipment import EquipmentLibrary
    from prestus_nexus.model import ConfigModel
    from prestus_nexus.session import Session
    from prestus_nexus.ui.main_window import START, MainWindow

    app = QApplication.instance() or QApplication([])
    existing = tmp_path / demo.DEMO_NAME
    existing.write_text("subject_id: 7\n")
    w = MainWindow(ConfigModel(schema, EquipmentLibrary(prestus_root)), Session(tmp_path / "s.yaml"),
                   prestus_root)
    new = w.new_water_demo(tmp_path)
    assert "you are asked before it is replaced" in new.pages[START].folder_files.text()   # said up front
    asked = []
    monkeypatch.setattr(QMessageBox, "question",
                        lambda *a, **k: asked.append(a[2]) or QMessageBox.StandardButton.No)
    assert new.save() is False
    assert asked and existing.read_text() == "subject_id: 7\n"     # declined: left alone
    new.dirty = False
    new.close()
    app.processEvents()


@pytest.mark.parametrize("open_name, expected", [
    (demo.DEMO_NAME, "demo"),                          # a demo again: its own folder, not demo/prestus_water_demo
    ("config_study.yaml", "demo/prestus_water_demo"),  # any other study: beside it
])
def test_demo_folder_from_the_open_study(prestus_root, schema, tmp_path, open_name, expected):
    pytest.importorskip("PyQt6")
    from PyQt6.QtWidgets import QApplication

    from prestus_nexus.equipment import EquipmentLibrary
    from prestus_nexus.model import ConfigModel
    from prestus_nexus.session import Session
    from prestus_nexus.ui.main_window import MainWindow

    app = QApplication.instance() or QApplication([])
    w = MainWindow(ConfigModel(schema, EquipmentLibrary(prestus_root)), Session(tmp_path / "s.yaml"),
                   prestus_root)
    w.model.path = (tmp_path / "demo" / open_name).resolve()
    new = w.new_water_demo()
    assert new.model.path == (tmp_path / expected / demo.DEMO_NAME).resolve()
    for x in (new, w):
        x.dirty = False
        x.close()
    app.processEvents()


@pytest.mark.parametrize("medium, space, needs_t1", [
    ("water", "voxel", False),     # voxel positions in free water: no head images read
    ("water", "ras", True),        # mm positions are converted through the T1
    ("water", "mni", True),
    ("layered", "voxel", True),    # a head grid is built from the T1
])
def test_manual_placement_needs_a_t1_unless_voxels_in_water(schema, prestus_root, tmp_path, medium, space,
                                                           needs_t1):
    from prestus_nexus import checks
    from prestus_nexus.equipment import EquipmentLibrary
    from prestus_nexus.model import ConfigModel
    m = ConfigModel(schema, EquipmentLibrary(prestus_root))
    m.set("subject_id", 1)
    m.set("path.anat", str(tmp_path))                              # no T1 in it
    m.set("simulation.medium", medium)
    m.set("placement.mode", "manual")
    m.set("placement.manual.coordinate_space", space)
    checks._status_cache.clear()
    assert (checks.placement_mode_status(m)["manual"].state == "unavailable") == needs_t1
    blocked = any(i.path == "placement.mode" and i.level == "error" for i in checks.placement_issues(m))
    assert blocked == needs_t1


@pytest.mark.parametrize("medium, ttype, dims, pos, ok", [
    ("water", "matrix", [73, 128], [37, 5], True),          # 2D water grid: [x, z]
    ("water", "matrix", [73, 128], [37, 37, 5], False),     # three numbers on a 2D water grid
    ("water", "matrix", [72, 72, 128], [36, 36, 5], True),
    ("water", "matrix", [72, 72, 128], [36, 5], False),     # two numbers on a 3D grid
    ("water", "annular", [73, 128], [37, 37, 5], True),     # annular in water: positions unused (info)
    ("water", "annular", [72, 72, 128], [36, 5], True),
    ("phantom", "annular", [140, 240], [70, 1], True),
    ("phantom", "annular", [140, 240], [70, 70, 1], True),  # 3D phantom cut to a plane: PRESTUS decides
    ("layered", "annular", [73, 128], [37, 5], False),      # head grids are 3D (T1 voxels)
    ("layered", "annular", "auto", [100, 120, 90], True),
])
def test_grid_position_length_matches_the_grid(schema, prestus_root, medium, ttype, dims, pos, ok):
    from prestus_nexus import checks
    from prestus_nexus.equipment import EquipmentLibrary
    from prestus_nexus.model import ConfigModel
    m = ConfigModel(schema, EquipmentLibrary(prestus_root))
    m.set("simulation.medium", medium)
    m.set("transducer.type", ttype)
    m.set("grid.default_dims", dims)
    m.set("transducer.trans_pos", pos)
    m.set("transducer.focus_pos", pos)
    assert checks.check_value(schema.get("transducer.trans_pos"), pos) is None    # the kind takes 2 or 3
    issues = [i for i in checks.grid_position_issues(m)]
    bad = [i for i in issues if i.level == "error"]
    assert (not bad) == ok, bad
    unused = medium == "water" and ttype == "annular"
    assert any(i.level == "info" and "centres an annular transducer" in i.message for i in issues) == unused
    assert checks.check_value(schema.get("transducer.trans_pos"), [1, 2, 3, 4]) is not None


def test_quickstart_solver_choice_and_run_load(prestus_root, schema, tmp_path):
    pytest.importorskip("PyQt6")
    from PyQt6.QtWidgets import QApplication

    from prestus_nexus.equipment import EquipmentLibrary
    from prestus_nexus.model import ConfigModel
    from prestus_nexus.session import Session
    from prestus_nexus.ui.main_window import START, MainWindow

    app = QApplication.instance() or QApplication([])
    path = demo.write_water_demo(prestus_root, tmp_path)
    w = MainWindow(ConfigModel.from_file(schema, path, EquipmentLibrary(prestus_root)),
                   Session(tmp_path / "s.yaml"), prestus_root)
    s = w.pages[START]
    s.refresh()
    assert s.backend.currentData() == "kwave" and s.code_type.currentData() == "matlab_cpu"
    assert s.code_type.isVisibleTo(s)
    s.code_type.setCurrentIndex(s.code_type.findData("cpp_cpu"))
    assert w.model.get("simulation.code_type") == "cpp_cpu"
    s.backend.setCurrentIndex(s.backend.findData("jwave"))
    assert w.model.get("acoustic_backend") == "jwave"
    assert not s.code_type.isVisibleTo(s) and not s.code_type_lab.isVisibleTo(s)   # k-Wave only
    s.backend.setCurrentIndex(s.backend.findData("kwave"))
    assert s.code_type.isVisibleTo(s)
    assert s.load_footer.isVisibleTo(s)                           # expected run load, as on other tabs
    w.dirty = False                                               # edited above: no save prompt on close
    w.close()
    app.processEvents()


@pytest.mark.parametrize("medium, ttype, warned", [
    ("water", "annular", False),     # PRESTUS centres an annular transducer in free water
    ("water", "matrix", True),
    ("layered", "annular", True),
])
def test_manual_positions_needed_unless_annular_in_water(schema, prestus_root, medium, ttype, warned):
    from prestus_nexus import checks
    from prestus_nexus.equipment import EquipmentLibrary
    from prestus_nexus.model import ConfigModel
    m = ConfigModel(schema, EquipmentLibrary(prestus_root))
    m.set("simulation.medium", medium)
    m.set("transducer.type", ttype)
    m.set("placement.mode", "manual")
    got = any(i.message == "Needed for manual placement" for i in checks.all_issues(m))
    assert got == warned


@pytest.mark.parametrize("fd, pos, error", [
    ({}, {}, True),                                                    # nothing to place the focus: PRESTUS stops
    ({"transducer.focal_distance_bowl": 59}, {}, False),
    ({"transducer.focal_distance_ep": 50}, {}, False),
    ({}, {"transducer.trans_pos": [37, 5], "transducer.focus_pos": [37, 64]}, False),   # distance sets it
    ({}, {"transducer.trans_pos": [37, 5]}, True),                     # one position is not a distance
])
def test_free_water_annular_needs_a_focal_distance(schema, prestus_root, fd, pos, error):
    from prestus_nexus import checks
    from prestus_nexus.equipment import EquipmentLibrary
    from prestus_nexus.model import ConfigModel
    m = ConfigModel(schema, EquipmentLibrary(prestus_root))
    m.set("simulation.medium", "water")
    m.set("transducer.type", "annular")
    m.set("grid.default_dims", [73, 128])
    for k, v in {**fd, **pos}.items():
        m.set(k, v)
    got = any(i.level == "error" and i.path == "transducer.focal_distance_bowl"
              for i in checks.grid_position_issues(m))
    assert got == error
