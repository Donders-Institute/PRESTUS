"""The Nexus reads every fixed UTE -> HU line from pct_create_pseudoCT.sh."""

import re
from pathlib import Path

from prestus_nexus.pct_lines import SCRIPT, read_script

ROOT = Path(__file__).resolve().parents[2]


def _fixed_branches():
    """Names of the script's skull-mapping branches that apply a fixed fslmaths line, from
    every `case "$skullmapping"` block (the script also has others, e.g. for deprecation
    warnings, which apply no line)."""
    text = (ROOT / SCRIPT).read_text(encoding="utf-8")
    fixed = []
    for part in text.split('case "$skullmapping" in')[1:]:
        block = part[:part.index("esac")]
        for name in re.findall(r"^\s*([A-Za-z0-9_]+)\)\s*$", block, flags=re.M):
            body = block[block.index(f"{name})"):].split(";;")[0]
            if re.search(r'fslmaths "\$ute_norm"\s+-(?:mul|add|sub|div)\s+-?[0-9]', body):
                fixed.append(name)
    return fixed


def test_every_fixed_line_is_parsed():
    lines = read_script(ROOT)["lines"]
    branches = _fixed_branches()
    assert "cph2025" in branches            # a name with digits
    assert sorted(lines) == sorted(branches)


def test_known_coefficients():
    lines = read_script(ROOT)["lines"]
    assert lines["miscouridou"] == (-2085.0, 2329.0)
    assert lines["cph2025"] == (-2080.02235771, 2133.22867303)
    assert lines["wiesinger"] == (-2000.0, 2042.0)   # -2000 (UTE - 1) + 42


# ── UTE sequence -> its published settings (functions/pct/pct_ute_preset.m) ──

import json

import pytest

from prestus_nexus.checks import check_value
from prestus_nexus.model import ConfigModel
from prestus_nexus.pct_lines import PRESETS, resolved, ute_line, ute_sequence


def _model(schema, tmp_path, name, sidecar=None, **keys):
    (tmp_path / name).write_bytes(b"")
    if sidecar is not None:
        (tmp_path / (name.split(".nii")[0] + ".json")).write_text(json.dumps(sidecar))
    m = ConfigModel(schema)
    m.set("path.anat", str(tmp_path))
    m.set("subject_id", 1)
    m.set("path.t2_pattern", "sub-%03d_ute.nii.gz" if name.startswith("sub-001_ute") else name)
    for k, v in keys.items():
        m.set(k.replace("__", "."), v)
    return m


@pytest.mark.parametrize("sidecar, name, expected", [
    ({"SequenceName": "*petra3d1"}, "sub-001_ute.nii.gz", "petra"),            # sidecar field
    ({"ProtocolName": "oZTEo_head"}, "sub-001_ute.nii.gz", "zte"),            # another field, any case
    ({"SequenceName": "tfl"}, "sub-001_acq-petra_T1w.nii.gz", "petra"),       # sidecar silent: file name
    (None, "sub-001_acq-zte_T1w.nii", "zte"),                                 # no sidecar: file name
    ({"SeriesDescription": "petra vs zte"}, "sub-001_ute.nii.gz", ""),        # both named: unknown
    (None, "sub-001_ute.nii.gz", ""),                                         # nothing: unknown
])
def test_sequence_inferred(schema, tmp_path, sidecar, name, expected):
    m = _model(schema, tmp_path, name, sidecar)
    assert ute_sequence(m)[0] == expected
    want = PRESETS[expected]["pct.skull_mapping"] if expected else None
    assert resolved(m, "pct.skull_mapping") == want


def test_explicit_values_win(schema, tmp_path):
    m = _model(schema, tmp_path, "sub-001_acq-zte_T1w.nii.gz",
               pct__ute_sequence="petra", pct__ute_normalisation="soft_tissue_peak")
    assert ute_sequence(m) == ("petra", "pct.ute_sequence")                    # key beats the file name
    assert resolved(m, "pct.skull_mapping") == "cph2025"
    assert resolved(m, "pct.ute_normalisation") == "soft_tissue_peak"          # set: kept
    assert resolved(m, "pct.ute_invert") == 0
    m.set("pct.skull_mapping", "treeby")
    assert resolved(m, "pct.skull_mapping") == "treeby"


def test_presets_do_not_invert():
    # neither sequence inverts by default: the lines expect bone darker than soft tissue, as acquired
    assert PRESETS["petra"]["pct.ute_invert"] == 0 and PRESETS["zte"]["pct.ute_invert"] == 0


@pytest.mark.parametrize("mapping, norm", [
    ("cph2025", "image_histogram_peaks"),     # PETRA line
    ("miscouridou", "brain_percentile"),      # ZTE line
    ("treeby", None),                         # negative control: no sequence of its own
    ("wiesinger", None),
])
def test_line_names_sequence_when_unknown(schema, tmp_path, mapping, norm):
    m = _model(schema, tmp_path, "sub-001_ute.nii.gz", pct__skull_mapping=mapping)
    assert ute_sequence(m)[0] == ""
    assert resolved(m, "pct.ute_normalisation") == norm
    assert resolved(m, "pct.ute_invert") == (0 if norm else None)
    m.set("pct.ute_normalisation", "soft_tissue_peak")                        # set: kept
    assert resolved(m, "pct.ute_normalisation") == "soft_tissue_peak"


def test_known_sequence_beats_line(schema, tmp_path):
    m = _model(schema, tmp_path, "sub-001_acq-zte_T1w.nii.gz", pct__skull_mapping="cph2025")
    assert resolved(m, "pct.ute_normalisation") == "brain_percentile"


def test_unknown_sequence_has_no_line(schema, tmp_path, prestus_root):
    m = _model(schema, tmp_path, "sub-001_ute.nii.gz")
    line = ute_line(m, prestus_root, None)
    assert line.slope is None and "pct.ute_sequence" in line.source


def test_defaults_are_by_sequence(schema):
    for key in ("pct.skull_mapping", "pct.ute_normalisation", "pct.ute_invert"):
        assert schema.get(key).default in ("", None)
    assert schema.get("pct.ute_sequence").default == "auto"


def test_legacy_mappings_accepted_not_offered(schema):
    node = schema.get("pct.skull_mapping")
    for v in ("carpino", "kosciessa"):
        assert v not in node.choices and check_value(node, v) is None
    assert check_value(node, "nonsense") is not None                          # negative control
