"""Config values that are lists of mappings (neuronav.coil_map, neuronav.target_labels) open
in the Nexus: the field shows them as flow YAML and reads the text back unchanged."""

import os

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
pytest.importorskip("PyQt6")

from PyQt6.QtWidgets import QApplication  # noqa: E402

from prestus_nexus import yamlio  # noqa: E402
from prestus_nexus.model import ConfigModel  # noqa: E402
from prestus_nexus.session import Session  # noqa: E402
from prestus_nexus.ui import fields  # noqa: E402
from prestus_nexus.ui.main_window import MainWindow  # noqa: E402

NESTED = {
    "neuronav.coil_map": [{"coil": 0, "target": "L_MD"}, {"coil": 1, "target": "R_MD"}],
    "neuronav.target_labels": [{"target": "L_V1", "labels": ["LEFT V1", "L_V*"]}],
}


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.mark.parametrize("key, value", NESTED.items())
def test_display_text_round_trip(key, value):
    assert yamlio.load(fields.display_text(value)) == value


@pytest.mark.parametrize("with_nested", [True, False])     # False: negative control
def test_window_opens_config_with_nested_lists(app, schema, prestus_root, tmp_path, with_nested):
    cfg = tmp_path / "config_nested.yaml"
    body = {"subject_id": 1, "neuronav": {}}
    if with_nested:
        body["neuronav"] = {k.split(".", 1)[1]: v for k, v in NESTED.items()}
    cfg.write_text(yamlio.dump(body))
    model = ConfigModel.from_file(schema, str(cfg)) if hasattr(ConfigModel, "from_file") else None
    if model is None:
        pytest.skip("ConfigModel.from_file not available")
    w = MainWindow(model, Session(tmp_path / "session.yaml"), prestus_root)   # raised TypeError before
    try:
        for key, value in NESTED.items():
            assert model.get(key) == (value if with_nested else [])
    finally:
        w.dirty = False
        w.close()
