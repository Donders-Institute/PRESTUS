"""The UTE -> pseudo-HU step of the pseudo-CT, read from functions/pct/pct_create_pseudoCT.sh
(the code that applies it), so the Nexus never restates the coefficients:

- the mapping: pct.skull_mapping, or when empty the one for the UTE sequence (pct.ute_sequence,
  read from the UTE image's JSON sidecar or file name with 'auto'; functions/pct/pct_ute_preset.m);
- the linear map of each pct.skull_mapping, from the fslmaths chain of its 'case' branch
  (e.g. miscouridou: fslmaths "$ute_norm" -mul -2085 -add 2329 ...) as HU = slope * UTE + intercept
  on the normalised UTE (pct.ute_normalisation);
- 'custom': pct.custom_slope / pct.custom_intercept;
- 'kosciessa': fitted per subject; the fit is read from <pct folder>/debug_pct/pCT_skull_mapping.txt
  (slope on line 1, intercept on line 2) once a pseudo-CT has been generated;
- the fixed soft-tissue and air values (pCT_soft_val, pCT_air_val).
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass
from pathlib import Path

from .model import is_empty
from .paths import resolve_pattern

SCRIPT = Path("functions") / "pct" / "pct_create_pseudoCT.sh"


@dataclass
class UteLine:
    mapping: str
    slope: float | None            # HU per normalised UTE unit; None: not known yet (kosciessa before a fit)
    intercept: float | None
    source: str                    # where the numbers come from, for the caption


def _fslmaths_linear(ops: str) -> tuple[float, float] | None:
    """slope, intercept of an fslmaths chain on x made of -mul/-add/-sub/-div steps."""
    a, b = 1.0, 0.0
    for op, val in re.findall(r"-(mul|add|sub|div)\s+(-?[0-9.]+)", ops):
        v = float(val)
        if op == "mul":
            a, b = a * v, b * v
        elif op == "add":
            b += v
        elif op == "sub":
            b -= v
        else:
            a, b = a / v, b / v
    return a, b


def read_script(prestus_root: str | Path) -> dict:
    """{'lines': {mapping: (slope, intercept)}, 'soft': HU, 'air': HU} from the script."""
    text = (Path(prestus_root) / SCRIPT).read_text(encoding="utf-8", errors="replace")
    lines: dict[str, tuple[float, float]] = {}
    # a branch:  name)\n  fslmaths "$ute_norm" -mul ... -mul "$skull_mask_PVC_dil" "$pCT_skull" ;;
    for name, ops in re.findall(r'^\s*([a-z][a-z0-9_]*)\)\s*\n\s*fslmaths "\$ute_norm"((?:\s+-(?:mul|add|sub|div)\s+-?[0-9.]+)+)',
                                text, flags=re.M):
        lines[name] = _fslmaths_linear(ops)
    soft = re.search(r"pCT_soft_val=(-?[0-9.]+)", text)
    air = re.search(r"pCT_air_val=(-?[0-9.]+)", text)
    return {"lines": lines, "soft": float(soft.group(1)) if soft else None,
            "air": float(air.group(1)) if air else None}


# Published pseudo-CT settings per UTE sequence (functions/pct/pct_ute_preset.m): PETRA, petra2density
# line with the petra-to-ct normalisation; ZTE, Miscouridou et al. (2022), not inverted (bone is dark)
PRESETS = {"petra": {"pct.skull_mapping": "cph2025", "pct.ute_normalisation": "image_histogram_peaks",
                     "pct.ute_invert": 0},
           "zte": {"pct.skull_mapping": "miscouridou", "pct.ute_normalisation": "brain_percentile",
                   "pct.ute_invert": 0}}
# Sequence unknown: a set skull_mapping that is one of these lines names it (pct_ute_preset.m)
LINE_SEQUENCE = {"cph2025": "petra", "miscouridou": "zte"}
SIDECAR_FIELDS = ("SequenceName", "PulseSequenceName", "PulseSequenceDetails", "ProtocolName", "SeriesDescription")


def _match_sequence(text: str) -> str:
    """'petra' or 'zte' when exactly one of them occurs in text (case-insensitive), else ''."""
    t = text.lower()
    petra, zte = "petra" in t, "zte" in t
    return "petra" if petra and not zte else ("zte" if zte and not petra else "")


def ute_sequence(model) -> tuple[str, str]:
    """(sequence, where it came from) as pct_ute_preset.m: pct.ute_sequence, or with 'auto' the
    UTE image's JSON sidecar, then its file name; ('', '') when unknown."""
    seq = str(model.get("pct.ute_sequence") or "auto").strip().lower()
    if seq != "auto":
        return seq, "pct.ute_sequence"
    anat, pattern = model.get("path.anat"), model.get("path.t2_pattern")
    if is_empty(anat) or is_empty(pattern):
        return "", ""
    try:
        sid = int(model.get("subject_id") or 0)
    except (TypeError, ValueError):
        return "", ""
    hits = resolve_pattern(str(anat), str(pattern), sid)
    if not hits:
        return "", ""
    ute = hits[0]
    sidecar = ute.with_name(re.sub(r"\.nii(\.gz)?$", "", ute.name) + ".json")
    if sidecar != ute and sidecar.is_file():
        try:
            js = json.loads(sidecar.read_text(encoding="utf-8", errors="replace"))
        except (OSError, ValueError):  # best-effort: an unreadable sidecar falls back to the file name
            js = {}
        text = " ".join(str(js[f]) for f in SIDECAR_FIELDS if isinstance(js, dict) and isinstance(js.get(f), str))
        found = _match_sequence(text)
        if found:
            return found, f"JSON sidecar {sidecar.name}"
    found = _match_sequence(ute.name)
    return (found, f"file name {ute.name}") if found else ("", "")


def resolved(model, key: str):
    """pct.skull_mapping / pct.ute_normalisation / pct.ute_invert as PRESTUS runs it: the set
    value, else the preset of the UTE sequence (when the sequence is unknown, of the sequence that a
    set cph2025 or miscouridou line belongs to); None when neither is known."""
    value = model.get(key)
    if not is_empty(value):
        return value
    seq, _ = ute_sequence(model)
    if not seq:
        mapping = model.get("pct.skull_mapping")
        seq = LINE_SEQUENCE.get(str(mapping).lower(), "") if not is_empty(mapping) else ""
    return PRESETS.get(seq, {}).get(key)


def ute_line(model, prestus_root: str | Path, pct_dir: Path | None) -> UteLine:
    """The UTE -> HU line the configured pct.skull_mapping applies."""
    mapping = resolved(model, "pct.skull_mapping")
    if mapping is None:
        return UteLine("by UTE sequence", None, None, "UTE sequence unknown: set pct.ute_sequence")
    mapping = str(mapping)
    if mapping == "custom":
        s, i = model.get("pct.custom_slope"), model.get("pct.custom_intercept")
        ok = all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in (s, i))
        return UteLine(mapping, float(s) if ok else None, float(i) if ok else None,
                       "pct.custom_slope / pct.custom_intercept")
    if mapping == "kosciessa":
        fit = pct_dir / "debug_pct" / "pCT_skull_mapping.txt" if pct_dir is not None else None
        if fit is not None and fit.is_file():
            try:
                vals = [float(ln.split()[0]) for ln in fit.read_text().splitlines() if ln.strip()][:2]
                return UteLine(mapping, vals[0], vals[1], f"this subject's fit ({fit.name})")
            except (ValueError, IndexError):  # best-effort: malformed fit file: the per-subject fit is described generically
                pass
        return UteLine(mapping, None, None, "fitted per subject from the UTE histograms when the pseudo-CT is made")
    try:
        line = read_script(prestus_root)["lines"].get(mapping)
    except OSError:
        line = None
    if line is None:
        return UteLine(mapping, None, None, f"not found in {SCRIPT.name}")
    return UteLine(mapping, line[0], line[1], SCRIPT.name)
