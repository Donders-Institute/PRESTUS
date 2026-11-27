"""The Nexus reads every fixed UTE -> HU line from pct_create_pseudoCT.sh."""

import re
from pathlib import Path

from prestus_nexus.pct_lines import SCRIPT, read_script

ROOT = Path(__file__).resolve().parents[2]


def _fixed_branches():
    """Names of the script's skull-mapping branches that apply a fixed fslmaths line."""
    text = (ROOT / SCRIPT).read_text(encoding="utf-8")
    block = text[text.index('case "$skullmapping" in'):]
    block = block[:block.index("esac")]
    names = re.findall(r"^\s*([A-Za-z0-9_]+)\)\s*$", block, flags=re.M)
    fixed = []
    for name in names:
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
