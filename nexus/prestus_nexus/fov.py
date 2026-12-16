"""Whole head or partial acoustic FOV, as PRESTUS decides it (resolve_acoustic_fov_params.m,
has_acoustic_fov): the acoustic simulation is cropped to a box along each beam only when
grid.acoustic_fov_diameter_mm and grid.acoustic_fov_length_mm are both set, each to a number
or 'auto'. With either one empty the run uses the whole head grid, and a single set key is
ignored. No Qt, no numpy: the model, checks, workload and the UI share these rules."""

from __future__ import annotations

DIAMETER = "grid.acoustic_fov_diameter_mm"
LENGTH = "grid.acoustic_fov_length_mm"
KEYS = (DIAMETER, LENGTH)

WHOLE_HEAD, PARTIAL, INCOMPLETE = "whole_head", "partial", "incomplete"
CHOICES = (WHOLE_HEAD, PARTIAL)
LABELS = {WHOLE_HEAD: "Whole head", PARTIAL: "Partial FOV"}
ICONS = {WHOLE_HEAD: "fov_whole_head", PARTIAL: "fov_partial"}
NOTES = {
    WHOLE_HEAD: "The acoustic simulation covers the whole head grid (PRESTUS default).",
    PARTIAL: "The acoustic simulation runs in a box along each beam, then is placed back on the "
             "whole grid: faster and lighter. 'auto' sizes the box from the device and the focus.",
}


def is_auto(v) -> bool:
    return isinstance(v, str) and v.strip().lower() == "auto"


def is_set(v) -> bool:
    """A size PRESTUS uses: a number or 'auto' (a flag is not a size)."""
    return is_auto(v) or (isinstance(v, (int, float)) and not isinstance(v, bool))


def state(diameter, length) -> str:
    """WHOLE_HEAD (neither set), PARTIAL (both set) or INCOMPLETE (one set: PRESTUS runs the
    whole head and ignores it)."""
    n = is_set(diameter) + is_set(length)
    return PARTIAL if n == 2 else INCOMPLETE if n == 1 else WHOLE_HEAD


def model_state(model) -> str:
    return state(model.get(DIAMETER), model.get(LENGTH))


def values_for(choice: str, diameter, length) -> tuple:
    """(diameter, length) to write for a choice: [] each for the whole head; for a partial FOV
    the sizes already set are kept and the missing ones become 'auto'."""
    if choice == WHOLE_HEAD:
        return [], []
    return (diameter if is_set(diameter) else "auto", length if is_set(length) else "auto")


def apply(model, choice: str) -> bool:
    """Write a choice to the model as one edit; False when nothing changes."""
    d, ln = values_for(choice, model.get(DIAMETER), model.get(LENGTH))
    cur = (model.get(DIAMETER), model.get(LENGTH))
    same = all((not is_set(a) and not is_set(b)) if choice == WHOLE_HEAD else a == b
               for a, b in zip((d, ln), cur))
    if same and (choice != WHOLE_HEAD or state(*cur) == WHOLE_HEAD):
        return False
    with model.edit(f"Acoustic FOV: {LABELS[choice]}"):
        model.set(DIAMETER, d)
        model.set(LENGTH, ln)
    return True


def incomplete_note(model) -> str:
    """Why a config with one size set still runs the whole head; '' otherwise."""
    if model_state(model) != INCOMPLETE:
        return ""
    have, missing = (DIAMETER, LENGTH) if is_set(model.get(DIAMETER)) else (LENGTH, DIAMETER)
    return (f"Only {have.split('.')[-1]} is set, so PRESTUS ignores it and runs the whole head. "
            f"Choose Partial FOV to set {missing.split('.')[-1]} too.")
