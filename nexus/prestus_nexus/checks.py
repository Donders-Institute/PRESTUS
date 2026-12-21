"""Validation of a study config before it is handed to MATLAB.

Checks mirror what PRESTUS itself enforces (with the MATLAB source noted),
so that problems show up while editing instead of at submission.
MATLAB's load_parameters stays the final authority.
"""

from __future__ import annotations

import math

import os
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from . import fov, placement as pl, simnibs as sn
from .model import TX, ConfigModel, Issue, is_empty
from .paths import m2m_dir, resolve_pattern
from .schema import Node


def _is_num(v: Any) -> bool:
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def check_value(node: Node, value: Any) -> str | None:
    """Problem with a single value for its schema kind, or None."""
    kind = node.kind
    if kind in ("yaml",) or node.derived:
        return None
    if node.choices and any(value == c and type(value) is type(c) for c in node.choices):
        return None                     # one of the node's own choices, whatever its kind
    if kind == "int":
        if is_empty(value):
            return None
        if not _is_num(value) or float(value) != int(value):
            return "must be an integer"
        if node.minimum is not None and value < node.minimum:
            return f"must be ≥ {node.minimum}"
        if node.maximum is not None and value > node.maximum:
            return f"must be ≤ {node.maximum}"
        return None
    if kind in ("number", "float"):
        return None if is_empty(value) or _is_num(value) else "must be a number"
    if kind == "numbers":
        if is_empty(value) or _is_num(value):
            return None
        if isinstance(value, list) and all(_is_num(v) or isinstance(v, list) for v in value):
            return None
        return "must be a number or a list of numbers"
    if kind == "vec3":
        if is_empty(value):
            return None
        if isinstance(value, list) and len(value) == 3 and all(_is_num(v) for v in value):
            return None
        return "must be three numbers [x, y, z]"
    if kind == "gridpos":               # a grid position: [x, z] on 2D grids (grid_position_issues)
        if is_empty(value):
            return None
        if isinstance(value, list) and len(value) in (2, 3) and all(_is_num(v) for v in value):
            return None
        return "must be three numbers [x, y, z], or two [x, z] on a 2D grid"
    if kind == "flag":
        return None if value in (0, 1) else "must be 0 or 1"
    if kind == "bool":
        return None if isinstance(value, bool) or is_empty(value) else "must be true or false"
    if kind == "tristate":
        return None if value is None or isinstance(value, bool) else "must be true, false, or ~ (auto)"
    if kind == "strlist":
        if is_empty(value) or isinstance(value, str):
            return None
        if isinstance(value, list) and all(isinstance(v, str) for v in value):
            return None
        return "must be a list of strings"
    if kind in ("str", "dir", "file", "path"):
        if is_empty(value):
            return None
        if not isinstance(value, str):
            return "must be text"
        if node.choices and value not in node.choices and value not in node.legacy_choices:
            return f"'{value}' is not one of: {', '.join(map(str, node.choices))}"
    return None


def value_issues(model: ConfigModel) -> list[Issue]:
    """Type/choice problems in every overridden value."""
    issues: list[Issue] = []

    def walk(data: dict, prefix: str, ti: int | None) -> None:
        for key, value in data.items():
            path = f"{prefix}.{key}" if prefix else key
            node = model.schema.get(path)
            if node is None:
                continue
            if node.is_group:
                if isinstance(value, dict):
                    walk(value, path, ti)
                continue
            problem = check_value(node, value)
            if problem:
                level = "warning" if node.choices and node.path == "io.overwrite_files" else "error"
                issues.append(Issue(level, path, problem, ti))
            if node.derived:
                issues.append(Issue("info", path, "Derived by PRESTUS; the value set here is overwritten", ti))

    walk(model.overrides, "", None)
    for ti, t in enumerate(model.tx):
        walk(t, TX, ti)
    return issues


class _KeyRecorder:
    """The model, recording which keys get() reads (subject_issues' cache key)."""

    def __init__(self, model: ConfigModel):
        self._model = model
        self.read: dict[tuple, str] = {}

    def get(self, path: str, ti: int = 0):
        value = self._model.get(path, ti)
        self.read[(path, ti)] = repr(value)
        return value

    def __getattr__(self, name):
        return getattr(self._model, name)


# subject_issues looks for folders and files (~1 s on a network drive) and runs after every
# edit. Its answer is reused for _STATUS_TTL_S while every setting it read is unchanged, so
# typing in an unrelated field does no file I/O.
_subject_cache: list[tuple[float, dict[tuple, str], tuple, list[Issue]]] = []


def _simnibs_context() -> tuple:
    """What the SimNIBS checks read besides the config: the SSH host and its scanned installs."""
    return sn.remote_host(), sn.remote_generation()


def subject_issues(model: ConfigModel) -> list[Issue]:
    """Subject, path and environment checks (Setup tab inputs)."""
    now = time.monotonic()
    ctx = _simnibs_context()
    for stamp, read, c, issues in _subject_cache:
        if now - stamp < _STATUS_TTL_S and c == ctx and \
                all(repr(model.get(k, ti)) == v for (k, ti), v in read.items()):
            return list(issues)
    rec = _KeyRecorder(model)
    issues = _subject_issues(rec)
    _subject_cache[:] = [(time.monotonic(), rec.read, ctx, issues)]
    return list(issues)


def _subject_issues(model: ConfigModel) -> list[Issue]:
    issues: list[Issue] = []
    g = model.get
    sid = g("subject_id")
    layered = g("simulation.medium") == "layered"

    if not _is_num(sid) or float(sid) != int(sid) or sid < 0:
        issues.append(Issue("error", "subject_id", "Subject ID must be a non-negative integer"))
        sid = None
    elif (sid := int(sid)) > 999:
        issues.append(Issue("warning", "subject_id", "IDs above 999 do not fit the sub-%03d naming"))

    sim = g("path.sim")
    if is_empty(sim):
        issues.append(Issue("error", "path.sim", "Choose a folder for the results"))
    elif not os.path.isabs(sim):
        issues.append(Issue("warning", "path.sim",
                            "Relative path: PRESTUS resolves it against MATLAB's working folder"))
    elif not Path(sim).is_dir():
        parent = Path(sim).parent
        level = "info" if parent.is_dir() else "warning"
        issues.append(Issue(level, "path.sim", "Folder does not exist yet; PRESTUS will create it"))

    anat = g("path.anat")
    if layered:
        if is_empty(anat):
            issues.append(Issue("error", "path.anat", "Choose the participant's T1 image (it sets this folder)"))
        elif not Path(anat).is_dir():
            issues.append(Issue("error", "path.anat", f"Folder not found: {anat}"))
        elif sid is not None:
            hits = resolve_pattern(anat, g("path.t1_pattern") or "", sid)
            if not hits:
                issues.append(Issue("error", "path.t1_pattern", "No T1 image matches this pattern"))
            elif len(hits) > 1:
                issues.append(Issue("warning", "path.t1_pattern",
                                    f"{len(hits)} files match; PRESTUS uses {hits[0].name}"))
            else:
                issues.append(Issue("info", "path.t1_pattern", f"T1: {hits[0]}"))
            t2 = g("path.t2_pattern")
            if not is_empty(t2) and not resolve_pattern(anat, t2, sid):
                issues.append(Issue("warning", "path.t2_pattern", "No T2 image matches this pattern"))
            ct = g("path.ct_pattern")
            if g("pct.enabled") in (1, True) and not is_empty(ct):
                ct_hits = resolve_pattern(anat, ct, sid)
                if not ct_hits:
                    issues.append(Issue("error", "path.ct_pattern", "No CT image matches this pattern"))
                else:
                    issues.append(Issue("info", "path.ct_pattern",
                                        f"Measured CT: {ct_hits[0]} (must be co-registered to the T1)"))
            if g("pct.enabled") in (1, True) and is_empty(ct):
                from .pct_lines import ute_sequence      # pct_ute_preset.m
                seq, src = ute_sequence(model)
                if not seq and is_empty(g("pct.skull_mapping")):
                    issues.append(Issue("warning", "pct.ute_sequence",
                                        "UTE sequence not found in the UTE image's JSON sidecar or file name: "
                                        "set petra or zte"))
                elif seq and src != "pct.ute_sequence":
                    issues.append(Issue("info", "pct.ute_sequence", f"UTE sequence {seq.upper()}, from the {src}"))

    seg = g("path.seg")
    seg_root = anat if is_empty(seg) else seg      # load_parameters: seg defaults to anat
    mode = g("placement.mode")
    needs_m2m = layered or mode in SEGMENTATION_MODES or \
        g("placement.manual.coordinate_space") == "mni"
    if needs_m2m and sid is not None and not is_empty(seg_root):
        m2m = m2m_dir(seg_root, sid)
        simnibs = g("startup.simnibs_bin_path")
        if m2m.is_dir():
            issues.append(Issue("info", "path.seg", f"Segmentation found: {m2m}"))
            issues += _air_cavity_issues(model, m2m)
            mesh = m2m / f"sub-{sid:03d}.msh"
            if mode == "plantus" and not mesh.is_file():
                issues.append(Issue("error", "path.seg",
                                    f"PlanTUS needs the SimNIBS mesh {mesh.name}, not found in {m2m.name}"))
        elif is_empty(simnibs):
            issues.append(Issue("error", "startup.simnibs_bin_path",
                                f"No SimNIBS segmentation yet ({m2m.name}), and SimNIBS is not set to "
                                "create it: set the SimNIBS bin folder"))
        else:
            issues.append(Issue("info", "path.seg", f"{m2m.name} not found; charm will run"))
        issues += _simnibs_issues(model, m2m)
    if is_empty(g("startup.simnibs_bin_path")) and \
            not any(i.level == "error" and i.path == "startup.simnibs_bin_path" for i in issues):
        needs = simnibs_tool_needs(model)
        if needs:
            issues.append(Issue("error", "startup.simnibs_bin_path",
                                "; ".join(needs)))
    return issues


def _module_on(model: ConfigModel, name: str) -> bool:
    """As module_on in check_tool_availability.m: unset counts as on; text is on unless it says off."""
    v = model.get(f"modules.{name}")
    if is_empty(v):
        return True
    if isinstance(v, str):
        return v.strip().lower() not in ("0", "off", "false", "no", "never")
    if isinstance(v, (list, tuple)):
        return any(_on(x) for x in v)
    return _on(v)


def simnibs_tool_needs(model: ConfigModel) -> list[str]:
    """SimNIBS tools besides charm that the run calls, as check_tool_availability.m requires
    them at submit: subject2mni for MNI-space maps, mni2subject_coords for MNI placement."""
    g = model.get
    out = []
    save_mni = g("io.save_MNI")
    warp = g("analysis.mni_warp_method")
    if g("simulation.medium") == "layered" and _module_on(model, "run_nifti_creation") and \
            (is_empty(save_mni) or _on(save_mni)) and \
            (is_empty(warp) or str(warp).lower() == "simnibs"):
        out.append("MNI-space maps (io.save_MNI) need SimNIBS subject2mni: set the SimNIBS bin folder, "
                   "or turn io.save_MNI off")
    if _module_on(model, "run_transducer_placement"):
        mode = str(g("placement.mode") or "").lower()
        space = str(g("placement.manual.coordinate_space") or "").lower()
        if mode == "mni" or (mode == "manual" and space == "mni"):
            out.append("Placement from MNI coordinates needs SimNIBS mni2subject_coords: set the SimNIBS bin folder")
    return out


def _air_cavity_issues(model: ConfigModel, m2m: Path) -> list[Issue]:
    """headmodel.air_cavities.source 'simnibs' reads charm's atlas labelling
    (air_cavity_charm.m). charm writes it with every segmentation, so an existing m2m
    folder lacks it only when it was removed afterwards."""
    g = model.get
    if g("simulation.medium") != "layered" or g("headmodel.air_cavities.source") != "simnibs":
        return []
    if not (m2m / "final_tissues.nii.gz").is_file() or g("io.overwrite_simnibs") in (1, True):
        return []                                   # charm runs first and writes it
    if (m2m / "segmentation" / "labeling.nii.gz").is_file():
        return []
    return [Issue("warning", "headmodel.air_cavities.source",
                  f"{m2m.name} has no segmentation/labeling.nii.gz, so the air-cavity check is skipped: "
                  "re-run the SimNIBS segmentation, or choose CT HU window or Off")]


def _simnibs_issues(model: ConfigModel, m2m: Path) -> list[Issue]:
    """The SimNIBS environment (SimNIBS 4: charm), the charm settings, and an existing
    segmentation that another version or other settings made (segmentation_check_existing.m)."""
    g = model.get
    out: list[Issue] = []
    bin_path, settings = g("startup.simnibs_bin_path"), g("segmentation.settings_file")
    inst = None
    host = sn.remote_host()             # runs submitted over SSH: the install may be on the cluster
    if not is_empty(bin_path):
        if Path(bin_path).is_dir():
            inst = sn.install_info(bin_path)
            if inst is None:
                out.append(Issue("error", "startup.simnibs_bin_path", "No charm in this folder (SimNIBS bin folder)"))
        else:
            inst = sn.lookup(bin_path)
            if inst is None and host and not sn.was_scanned(host):
                out.append(Issue("warning", "startup.simnibs_bin_path",
                                 f"Not checked on {host} yet: Connect under QuickStart › Infrastructure, "
                                 "and the Nexus looks for the SimNIBS installs there"))
            elif inst is None and host:
                out.append(Issue("warning", "startup.simnibs_bin_path",
                                 f"Not on this computer, nor among the SimNIBS installs found on {host}: "
                                 "choose one, or scan the cluster again on Medium › Segmentation"))
            elif inst is None:
                out.append(Issue("error", "startup.simnibs_bin_path",
                                 f"Folder not found on this computer: {bin_path}. A folder on a cluster? "
                                 "Choose Cluster over SSH under QuickStart › Infrastructure"))
        if inst is not None and inst.supported is False:
            out.append(Issue("error", "startup.simnibs_bin_path",
                             f"SimNIBS {inst.version}: PRESTUS segments with charm from SimNIBS 4 or later"))
        for key, value in sn.linked_mismatches(g, inst):
            out.append(Issue("warning", key,
                             f"Belongs to another SimNIBS install than startup.simnibs_bin_path ({inst.bin}); "
                             "leave it empty to follow the selected environment"))
        if g("segmentation.deface") in (1, True) and inst is not None and inst.pydeface is False:
            out.append(Issue("warning", "segmentation.deface",
                             f"pydeface not found in {inst.bin}: no defaced copy is made "
                             "(install it in the SimNIBS environment)"))
    if not is_empty(settings):
        sp = Path(settings)
        if not sp.is_file():
            out.append(Issue("warning" if host else "error", "segmentation.settings_file",
                             "Not found on this computer" + (f"; charm on {host} needs it there" if host else "")))
        elif sp.resolve().parent == m2m.resolve():
            out.append(Issue("error", "segmentation.settings_file",
                             "charm deletes the m2m folder when it re-runs: keep the settings file outside it"))
    state = sn.segmentation_state(m2m)
    rerun = g("io.overwrite_simnibs") in (1, True)
    if state.exists and rerun:
        out.append(Issue("warning", "io.overwrite_simnibs",
                         f"charm deletes {m2m.name} (incl. toMNI/T1_to_MNI_post-hoc) and segments again"))
    elif state.exists:
        for d in sn.differences(state, inst, None if is_empty(settings) else str(settings)):
            out.append(Issue("warning", "path.seg",
                             f"{m2m.name} {d}; it is reused as is (Re-run SimNIBS segmentation to replace it)"))
    return out


# ── Placement modes: availability for the configured subject ─────────────

PLACEMENT_MODES = ("manual", "localite", "heuristic", "mni", "plantus", "tus_entry")
# Modes that read the SimNIBS m2m folder (segmentation and/or MNI transforms)
SEGMENTATION_MODES = ("mni", "heuristic", "plantus", "tus_entry")
_RANK = {"ready": 0, "pending": 1, "unavailable": 2}


@dataclass(frozen=True)
class ModeStatus:
    """Whether a placement mode can run for the configured subject.

    state  'ready'        all inputs found
           'pending'      selectable: something runs first (SimNIBS charm) or a setting
                          of the mode itself is still to be filled in (see reason)
           'unavailable'  an input is missing that PRESTUS cannot produce (no T1; no
                          segmentation and no SimNIBS to make one; no recorded poses)
    Settings that are only shown once the mode is selected (tool paths, targets)
    never make a mode unavailable, or it could not be selected to fill them in.
    """
    state: str
    reason: str = ""


def _worst(*parts: ModeStatus) -> ModeStatus:
    state = max((p.state for p in parts), key=_RANK.__getitem__)
    reasons = [p.reason for p in parts if p.state != "ready" and p.reason]
    if state == "ready":
        reasons = [p.reason for p in parts if p.reason]
    return ModeStatus(state, ". ".join(reasons))          # each reason is a sentence


def _subject_id(model: ConfigModel) -> int | None:
    sid = model.get("subject_id")
    return int(sid) if _is_num(sid) and float(sid) == int(sid) and sid >= 0 else None


def _t1_status(model: ConfigModel) -> ModeStatus:
    g = model.get
    sid, anat = _subject_id(model), g("path.anat")
    if sid is None or is_empty(anat):
        return ModeStatus("pending", "Set the subject ID and the anatomical images folder, so the T1 "
                                     "image can be found")
    if not resolve_pattern(anat, g("path.t1_pattern") or "", sid):
        return ModeStatus("unavailable", "No T1 image found: check the anatomical images folder and the "
                                         "T1 file pattern")
    return ModeStatus("ready")


def _segmentation_status(model: ConfigModel, mesh: bool = False) -> ModeStatus:
    """The SimNIBS m2m folder: tissue labels, MNI warps and (mesh=True) the head mesh."""
    g = model.get
    sid = _subject_id(model)
    seg_root = g("path.seg") if not is_empty(g("path.seg")) else g("path.anat")
    if sid is None or is_empty(seg_root):
        return ModeStatus("pending", "Set the subject ID and the SimNIBS segmentations folder")
    m2m = m2m_dir(seg_root, sid)
    need = [m2m / "final_tissues.nii.gz", m2m / "toMNI" / "MNI2Conform_nonl.nii.gz"]
    if mesh:
        need.append(m2m / f"sub-{sid:03d}.msh")
    missing = [p.relative_to(m2m).as_posix() for p in need if not p.is_file()]
    if not missing:
        return ModeStatus("ready")
    simnibs = g("startup.simnibs_bin_path")
    if "final_tissues.nii.gz" in missing:
        what = f"No SimNIBS segmentation yet for subject {sid}"
    elif missing == [f"sub-{sid:03d}.msh"]:
        what = f"The SimNIBS segmentation has no head mesh (sub-{sid:03d}.msh)"
    else:
        what = f"The SimNIBS segmentation is incomplete ({', '.join(missing)} missing)"
    if not is_empty(simnibs) and Path(simnibs).is_dir():
        return ModeStatus("pending", f"{what}; SimNIBS charm runs first to create it")
    return ModeStatus("unavailable", f"{what}, and SimNIBS is not set to create it: set the SimNIBS "
                                     "bin folder")


def _localite_status(model: ConfigModel) -> ModeStatus:
    from .localite import post_root, raw_root   # avoids an import cycle at module load
    g = model.get
    f = g("placement.localite.file")
    if not is_empty(f):
        return ModeStatus("ready") if Path(str(f)).is_file() else \
            ModeStatus("pending", f"Localite pose file not found: {f}")
    sid = _subject_id(model)
    if sid is None:
        return ModeStatus("pending", "Set the subject ID, so the recorded poses can be found")
    sub = f"sub-{sid:03d}"
    post, raw = post_root(model), raw_root(model)
    if post and (Path(post) / sub).is_dir():
        return ModeStatus("ready", f"ingested poses in {Path(post) / sub}")
    if raw and (Path(raw) / sub).is_dir():
        return ModeStatus("ready", f"raw exports in {Path(raw) / sub}; ingested on first use")
    if not post and not raw:
        # Nothing says where the poses are yet: a setting of the mode itself, so the
        # mode stays selectable (see ModeStatus)
        return ModeStatus("pending", "Set where the recorded Localite poses are: one exported pose file, "
                                     "the Localite exports folder, or the ingested poses folder")
    looked = "; ".join(f"{k} = {v}" for k, v in (("path.localite_raw", raw), ("path.localite_post", post)) if v)
    return ModeStatus("unavailable", f"No recorded poses for subject {sid}: no {sub} folder in {looked}")


def _tool_status(model: ConfigModel, mode: str) -> ModeStatus:
    """External tools: only 'pending' (to be set or fixed in the mode's own settings)."""
    g = model.get
    todo = []
    if mode == "plantus":
        if is_empty(g("placement.plantus.script_path")) or \
                (is_empty(g("placement.plantus.env_path")) and is_empty(g("startup.simnibs_bin_path"))):
            todo.append("Set the PlanTUS script and its Python environment (or the SimNIBS bin folder)")
        if is_empty(g("placement.plantus.focal_distance_list")):
            todo.append("Set the focal distances and FLHM values PlanTUS may choose from")
    elif mode == "tus_entry":
        if is_empty(g("placement.tus_entry.script_path")) or is_empty(g("placement.tus_entry.env_path")):
            todo.append("Set the TUS_entry script and its R environment")
    return ModeStatus("pending", ". ".join(todo)) if todo else ModeStatus("ready")


# Settings placement_mode_status reads. Its answer is reused for _STATUS_TTL_S while
# these are unchanged: it looks for files (T1, m2m, poses), ~1 s on a network drive, and
# the Issues panel and the Placement card both ask after every edit.
_STATUS_KEYS = ("subject_id", "path.anat", "path.t1_pattern", "path.seg", "startup.simnibs_bin_path",
                "placement.manual.coordinate_space", "placement.localite.file", "path.localite_post",
                "path.localite_raw", "path.localite", "placement.plantus.script_path",
                "placement.plantus.env_path", "placement.plantus.focal_distance_list",
                "placement.tus_entry.script_path", "placement.tus_entry.env_path", "simulation.medium")
_STATUS_TTL_S = 5.0
_status_cache: dict[tuple, tuple[float, dict]] = {}


def clear_status_cache() -> None:
    _status_cache.clear()
    _followup_cache.clear()
    _subject_cache.clear()


def placement_mode_status(model: ConfigModel) -> dict[str, ModeStatus]:
    """Availability of every placement mode for the configured subject
    (preproc_transducer_placement.m and the position_transducer_* functions)."""
    key = tuple(repr(model.get(k)) for k in _STATUS_KEYS)
    hit = _status_cache.get(key)
    if hit is not None and time.monotonic() - hit[0] < _STATUS_TTL_S:
        return hit[1]
    status = _placement_mode_status(model)
    _status_cache.clear()
    _status_cache[key] = (time.monotonic(), status)
    return status


def _placement_mode_status(model: ConfigModel) -> dict[str, ModeStatus]:
    t1 = _t1_status(model)
    seg = _segmentation_status(model)
    space = model.get("placement.manual.coordinate_space") or "voxel"
    manual = t1
    if space == "mni":
        manual = _worst(t1, seg)
    elif space == "voxel" and model.get("simulation.medium") == "water":
        # voxel positions are used as given (preproc_transducer_placement.m), and free water
        # builds its grid without the head images: no T1 needed
        manual = ModeStatus("ready")
    return {
        "manual":    manual,
        "localite":  _worst(t1, _localite_status(model)),
        "heuristic": _worst(t1, seg),
        "mni":       _worst(t1, seg),
        "plantus":   _worst(t1, _segmentation_status(model, mesh=True), _tool_status(model, "plantus")),
        "tus_entry": _worst(t1, seg, _tool_status(model, "tus_entry")),
    }


def placement_issues(model: ConfigModel) -> list[Issue]:
    """The selected placement mode: availability and its tool settings
    (position_transducer_plantus.m, position_transducer_tus_entry.m)."""
    issues: list[Issue] = []
    g = model.get
    mode = g("placement.mode") or "manual"
    st = placement_mode_status(model).get(mode)
    if st is not None and st.state == "unavailable":
        from . import labels
        node = model.schema.get("placement.mode")
        name = labels.choice(node, mode) if node is not None else mode
        issues.append(Issue("error", "placement.mode", f"{name} cannot run yet. {st.reason}"))

    if mode == "plantus":
        script, env = g("placement.plantus.script_path"), g("placement.plantus.env_path")
        if is_empty(script):
            issues.append(Issue("error", "placement.plantus.script_path", "Required for PlanTUS"))
        elif Path(script).is_dir():
            if not (Path(script) / "code" / "PlanTUS.py").is_file():
                issues.append(Issue("error", "placement.plantus.script_path", "code/PlanTUS.py not found here"))
        else:
            _add(issues, _path_issue("placement.plantus.script_path", script, "dir"))
        if is_empty(env):
            # empty: the Python of the SimNIBS install in startup.simnibs_bin_path
            inst = sn.lookup(g("startup.simnibs_bin_path"))
            if is_empty(g("startup.simnibs_bin_path")):
                issues.append(Issue("error", "placement.plantus.env_path",
                                    "Required without startup.simnibs_bin_path: the SimNIBS Python environment"))
            elif inst is not None and not inst.python:
                issues.append(Issue("warning", "placement.plantus.env_path",
                                    f"No Python found for the SimNIBS install {inst.bin}: set the environment here"))
        else:
            _add(issues, _path_issue("placement.plantus.env_path", env, "dir"))
        wb = g("placement.plantus.connectome_wb_path")
        if not is_empty(wb):
            _add(issues, _path_issue("placement.plantus.connectome_wb_path", wb, "dir", level="warning",
                                      host_checked=False))
        fd, flhm = g("placement.plantus.focal_distance_list"), g("placement.plantus.flhm_list")
        if is_empty(fd):
            issues.append(Issue("error", "placement.plantus.focal_distance_list",
                                "Required: focal depth(s) of the transducer [mm]"))
        elif not is_empty(flhm):
            n_fd = len(fd) if isinstance(fd, list) else 1
            n_fl = len(flhm) if isinstance(flhm, list) else 1
            if n_fd != n_fl:
                issues.append(Issue("error", "placement.plantus.flhm_list",
                                    f"{n_fl} value(s) for {n_fd} focal distance(s)"))
        lo, hi = g("placement.plantus.min_distance_mm"), g("placement.plantus.max_distance_mm")
        if _is_num(lo) and _is_num(hi) and lo >= hi:
            issues.append(Issue("error", "placement.plantus.max_distance_mm",
                                "Must be larger than min_distance_mm"))
        if is_empty(g("placement.plantus.mni_target_mm")) and \
                all(is_empty(t.get("focus_pos")) for t in model.effective_transducers()):
            issues.append(Issue("error", "placement.plantus.mni_target_mm",
                                "Set the target: mni_target_mm or transducer.focus_pos"))

    if mode == "tus_entry":
        script, env = g("placement.tus_entry.script_path"), g("placement.tus_entry.env_path")
        if is_empty(script):
            issues.append(Issue("error", "placement.tus_entry.script_path", "Required for TUS_entry"))
        else:
            _add(issues, _path_issue("placement.tus_entry.script_path", script, "file"))
        if is_empty(env):
            issues.append(Issue("error", "placement.tus_entry.env_path",
                                "Required: conda environment with Rscript"))
        elif not Path(env).is_dir():
            _add(issues, _path_issue("placement.tus_entry.env_path", env, "dir"))
        elif not any((Path(env) / p).is_file() for p in ("bin/Rscript", "Rscript", "bin/Rscript.exe")):
            issues.append(Issue("warning", "placement.tus_entry.env_path", "No Rscript found in this environment"))
        for key in ("scalp_mask", "target_mask", "exclu_mask"):
            v = g(f"placement.tus_entry.{key}")
            if not is_empty(v):     # a missing exclusion mask is ignored (warning)
                _add(issues, _path_issue(f"placement.tus_entry.{key}", v, "file",
                                         level="warning" if key == "exclu_mask" else "error",
                                         host_checked=key != "exclu_mask"))
        if is_empty(g("placement.tus_entry.target_mask")) and is_empty(g("placement.tus_entry.mni_target_mm")) \
                and all(is_empty(t.get("focus_pos")) for t in model.effective_transducers()):
            issues.append(Issue("error", "placement.tus_entry.mni_target_mm",
                                "Set the target: target_mask, mni_target_mm, or transducer.focus_pos"))
        lo, hi = g("placement.tus_entry.minimal_distance_cm"), g("placement.tus_entry.maximal_distance_cm")
        if _is_num(lo) and _is_num(hi) and lo >= hi:
            issues.append(Issue("error", "placement.tus_entry.maximal_distance_cm",
                                "Must be larger than minimal_distance_cm"))
    return issues


def rule_issues(model: ConfigModel) -> list[Issue]:
    """Cross-field rules PRESTUS enforces at load or run time."""
    issues: list[Issue] = []
    g = model.get

    # load_parameters.m: backend combinations
    ab, tb = g("acoustic_backend"), g("thermal_backend")
    if tb == "babelbrain" and ab != "babelbrain":
        issues.append(Issue("error", "thermal_backend",
                            "thermal_backend 'babelbrain' requires acoustic_backend 'babelbrain'"))

    # babelbrain_check_geometry.m: BabelBrain simulates one beam, along the grid z axis
    if "babelbrain" in (ab, tb):
        key = "acoustic_backend" if ab == "babelbrain" else "thermal_backend"
        if len(model.effective_transducers()) > 1:
            issues.append(Issue("error", key,
                                "The BabelBrain backend supports one transducer per run; "
                                "use kwave or jwave for multi-transducer runs"))
        if g("grid.mode") == "ras_plus":
            issues.append(Issue("error", "grid.mode",
                                "grid.mode 'ras_plus' leaves the beam off the grid z axis, which the "
                                "BabelBrain backend cannot simulate; use 'focal_axis'"))

    # coherent_drive_calibration.m / multi_isppa_pipeline.m: coherent multi-transducer
    # runs set each drive from one target per transducer; a sweep needs one run per point
    txs_all = model.effective_transducers()
    if len(txs_all) > 1 and g("simulation.transducer_coupling") != "async":
        for ti, t in enumerate(txs_all):
            v = t.get("target_isppa_wcm2")
            if isinstance(v, (list, tuple)) and len([x for x in v if _is_num(x)]) > 1:
                issues.append(Issue("error", "transducer.target_isppa_wcm2",
                                    "Coherent multi-transducer runs take one target per transducer "
                                    "(each sweep point needs its own simulation); use async coupling "
                                    "for a sweep", ti))
                break

    # prestus_pipeline.m: mm positions need the placement stage
    cs = g("placement.manual.coordinate_space")
    if g("placement.mode") == "manual" and cs in ("ras", "mni") and \
            g("modules.run_transducer_placement") != 1:
        issues.append(Issue("error", "modules.run_transducer_placement",
                            f"coordinate_space '{cs}' needs the placement stage to convert positions"))

    # load_transducer_parameters.m (151-157): transducers at different frequencies run as
    # separate single-frequency simulations (async: in turn; coherent: together), so mixed
    # frequencies are allowed
    txs = model.effective_transducers()

    # load_parameters.m (restore_struct_arrays): identical fields in every element
    first_keys = set(txs[0].keys())
    for ti, t in enumerate(model.tx[1:], start=1):
        extra = sorted(set(t) - first_keys)
        if extra:
            issues.append(Issue("error", f"{TX}.{extra[0]}",
                                f"Set {', '.join(extra)} on transducer 1 as well; "
                                "PRESTUS requires the same fields for every transducer", ti))

    for ti, t in enumerate(txs):
        if is_empty(t.get("serial")) and is_empty(t.get("type")):
            issues.append(Issue("warning", f"{TX}.type",
                                "Set a transducer type (or an equipment serial)", ti))
        if is_empty(t.get("serial")) and is_empty(t.get("freq_hz")):
            issues.append(Issue("warning", f"{TX}.freq_hz", "Frequency not set", ti))
        water_annular = g("simulation.medium") == "water" and t.get("type") == "annular"
        if g("placement.mode") == "manual" and not water_annular:   # PRESTUS centres it in water
            for key in ("trans_pos", "focus_pos"):
                if is_empty(t.get(key)):
                    issues.append(Issue("warning", f"{TX}.{key}",
                                        "Needed for manual placement", ti))

    if g("placement.mode") == "plantus":
        names = ["skin_target_distances", "skin_target_angles", "skin_target_intersections",
                 "skin_skull_angles", "skull_thickness"]
        weights = [g(f"placement.plantus.weight_{n}") for n in names]
        if all(_is_num(w) for w in weights) and abs(sum(weights) - 1) > 1e-6:
            issues.append(Issue("warning", "placement.plantus.weight_skull_thickness",
                                f"PlanTUS weights sum to {sum(weights):.3g}, expected 1"))
    return issues


def library_issues(model: ConfigModel) -> list[Issue]:
    """Equipment/calibration library rules (resolve_transducer_from_serial.m)."""
    issues: list[Issue] = []
    if model.library is None:
        return issues
    model._sync_library()                  # equipment entries in transducer.library_path
    for ti, t in enumerate(model.effective_transducers()):
        serial = t.get("serial")
        if is_empty(serial):
            continue
        dev = model.library.get(serial)
        if dev is None:
            fallback = model.library.model_for(serial)
            if fallback is None:
                issues.append(Issue("error", f"{TX}.serial",
                                    f"'{serial}' is not in config/equipment or the study's library_path", ti))
                continue
            issues.append(Issue("warning", f"{TX}.serial",
                                f"'{serial}' is not in config/equipment; PRESTUS uses its model "
                                f"'{fallback}' (model geometry, geometric calibration)", ti))
            serial, dev = fallback, model.library.get(fallback)
        if dev.deprecated or dev.excluded:
            alt = f"; use '{dev.superseded_by}' for new studies" if dev.superseded_by else ""
            issues.append(Issue("warning", f"{TX}.serial",
                                f"'{serial}' is {dev.status} (kept for earlier studies){alt}", ti))
        ds =(t.get("combo") or {}).get("ds_serial") if isinstance(t.get("combo"), dict) else None
        is_model = dev.model == dev.serial and not dev.combos   # no driving systems to list
        if not is_empty(ds) and ds not in dev.combos and not is_model:
            issues.append(Issue("warning", f"{TX}.combo.ds_serial",
                                f"'{ds}' is not a listed driving system for {serial} "
                                f"({', '.join(dev.combos) or 'none listed'})", ti))
        # focal_distance_ep, or focal_distance_bowl converted (focal_distance_calculation.m)
        ep = pl.resolve_focal_distance_ep(t, pl.Bowl.from_transducer(t))
        if _is_num(ep):
            if _is_num(dev.min_foc) and ep < dev.min_foc:
                issues.append(Issue("warning", f"{TX}.focal_distance_ep",
                                    f"{ep:g} mm is below the hardware steering range (min_foc {dev.min_foc:g} mm)", ti))
            if _is_num(dev.max_foc) and ep > dev.max_foc:
                issues.append(Issue("warning", f"{TX}.focal_distance_ep",
                                    f"{ep:g} mm is beyond the hardware steering range (max_foc {dev.max_foc:g} mm)", ti))
        if t.get("type") != "annular":
            continue
        ann = t.get("annular") or {}
        if not is_empty(ann.get("elem_phase_deg")) and not is_empty(ann.get("elem_p_amp")):
            continue            # fully specified inline: no library lookup
        isppa = t.get("target_isppa_wcm2")
        derived = None if _is_num(ep) else _ep_from_placement(model, ti)
        if derived and not is_empty(isppa):
            issues.append(Issue("info", f"{TX}.focal_distance_ep",
                                f"Set after placement ({derived}); the library drive is looked up "
                                "at that depth", ti))
            continue
        if not _is_num(ep) or is_empty(isppa):
            issues.append(Issue("error", f"{TX}.focal_distance_ep",
                                "Phases/amplitude come from the calibration library, which needs "
                                "focal_distance_ep and target_isppa_wcm2", ti))
            continue
        cal = model.library.calibration(serial, None if is_empty(ds) else ds,
                                        t.get("library_path") or None)
        if not cal.found:
            issues.append(Issue("error", f"{TX}.combo.ds_serial",
                                f"No calibration entry ({cal.key}.yaml or {serial}.yaml); "
                                "set phases and amplitude inline or build the library", ti))
        elif cal.fallback:
            issues.append(Issue("warning", f"{TX}.combo.ds_serial",
                                f"No entry for {cal.key}; PRESTUS falls back to {cal.path.name}", ti))
        elif cal.depths_mm and not min(cal.depths_mm) <= ep <= max(cal.depths_mm):
            issues.append(Issue("warning", f"{TX}.focal_distance_ep",
                                f"{ep:g} mm is outside the calibrated depths "
                                f"{min(cal.depths_mm):g}–{max(cal.depths_mm):g} mm", ti))
    return issues


def isppa_issues(model: ConfigModel) -> list[Issue]:
    """Whether transducer.target_isppa_wcm2 can be met (needs_water_baseline.m,
    isppa_scale_factor.m): the free-water baseline must run unless the library
    calibration supplies a matching ISPPA."""
    issues: list[Issue] = []
    mode = model.get("modules.run_water_baseline")
    off = mode in (0, False, "0")
    for ti, t in enumerate(model.effective_transducers()):
        target = t.get("target_isppa_wcm2")
        if not _is_num(target):
            continue                       # empty (drive level) or a multi-ISPPA vector
        ann = t.get("annular") or {}
        inline_drive = isinstance(ann, dict) and not is_empty(ann.get("elem_p_amp"))
        library_drive = not is_empty(t.get("serial")) and not inline_drive
        if library_drive:
            continue                       # calibration ISPPA from the library
        if off:
            level = "warning" if not is_empty(t.get("serial")) else "error"
            issues.append(Issue(level, "modules.run_water_baseline",
                                f"target_isppa_wcm2 = {target:g} W/cm² needs a free-water baseline "
                                "(this transducer has no library calibration), but "
                                "run_water_baseline is 0: PRESTUS stops with prestus:isppa:noBaseline. "
                                "Use 'auto', or set target_isppa_wcm2: [] to report the drive level", ti))
        elif mode != 1:
            issues.append(Issue("info", f"{TX}.target_isppa_wcm2",
                                f"An extra free-water simulation runs to scale the field to "
                                f"{target:g} W/cm² (no library calibration; run_water_baseline: auto). "
                                "Set target_isppa_wcm2: [] to report the elem_p_amp drive level", ti))
    return issues


def defaults_issues(model: ConfigModel) -> list[Issue]:
    """A project copy of config_default.yaml that predates toolbox keys (load_parameters.m)."""
    schema = model.schema
    if schema.project_path is None or not schema.stale_keys:
        return []
    shown = ", ".join(schema.stale_keys[:4]) + (", …" if len(schema.stale_keys) > 4 else "")
    return [Issue("warning", "",
                  f"The project's config_default.yaml lacks {len(schema.stale_keys)} key(s) added to "
                  f"PRESTUS since it was copied ({shown}); they use the toolbox defaults. "
                  "Tools ▸ Update project defaults… refreshes the copy")]


STAIRCASE_MM = 0.75     # coarser grids: staircased skull and tissue boundaries in head media


def grid_position_issues(model: ConfigModel) -> list[Issue]:
    """transducer.trans_pos / focus_pos against the grid: two numbers [x, z] only on a 2D grid
    (two-element grid.default_dims, water or phantom; grid_tissue_setup.m), three otherwise.
    An annular transducer in free water ignores them (grid_transducer_location.m): info only.
    A 2D phantom grid may take a 3D phantom (axisymmetric plane cut), so three numbers are left
    to PRESTUS there."""
    issues: list[Issue] = []
    medium = str(model.get("simulation.medium") or "")
    dims = model.get("grid.default_dims")
    grid_2d = isinstance(dims, list) and len(dims) == 2 and medium in ("water", "phantom")
    for ti in range(len(model.tx)):
        if medium == "water" and model.get(f"{TX}.type", ti) == "annular":
            # grid_transducer_location.m centres the bowl, beam along the last axis, and puts the focus at
            # focal_distance_bowl; without one it is derived from the trans_pos -> focus_pos distance
            # (focal_distance_calculation.m), else PRESTUS stops (PRESTUS:grid:noFocalDistance)
            has_fd = any(not is_empty(model.get(f"{TX}.{k}", ti))
                         for k in ("focal_distance_ep", "focal_distance_bowl"))
            set_pos = [k for k in ("trans_pos", "focus_pos") if not is_empty(model.get(f"{TX}.{k}", ti))]
            if not has_fd and len(set_pos) < 2:
                issues.append(Issue("error", f"{TX}.focal_distance_bowl", "Free water needs a focal distance: "
                                    "set focal_distance_ep or focal_distance_bowl, or trans_pos and focus_pos "
                                    "(their distance sets it)", ti))
            for key in set_pos:
                issues.append(Issue("info", f"{TX}.{key}", "In free water PRESTUS centres an annular transducer; "
                                    + ("the focal distance set here is used instead" if has_fd else
                                       "only the distance between trans_pos and focus_pos is used, as the focal distance"),
                                    ti))
            continue
        for key in ("trans_pos", "focus_pos"):
            v = model.get(f"{TX}.{key}", ti)
            if not isinstance(v, list) or len(v) not in (2, 3):
                continue
            if len(v) == 2 and not grid_2d:
                issues.append(Issue("error", f"{TX}.{key}", "two numbers [x, z] need a 2D grid: a water or "
                                    "phantom medium with two values in grid.default_dims", ti))
            elif len(v) == 3 and grid_2d and medium == "water":
                issues.append(Issue("error", f"{TX}.{key}", "grid.default_dims is 2D: give [x, z]", ti))
    return issues


def fov_issues(model: ConfigModel) -> list[Issue]:
    """One acoustic FOV size without the other: PRESTUS ignores it and runs the whole head
    (resolve_acoustic_fov_params.m, fov.py)."""
    note = fov.incomplete_note(model)
    if not note:
        return []
    path = fov.DIAMETER if fov.is_set(model.get(fov.DIAMETER)) else fov.LENGTH
    return [Issue("warning", path, note)]


def grid_issues(model: ConfigModel) -> list[Issue]:
    """Grid resolution against the wavelength and the head geometry.

    PPW as source_sensor_setup.m checks it: the slowest sound speed of the modelled tissues
    over the fundamental frequency, at least grid.min_ppw (default 6) points per wavelength;
    below that PRESTUS warns, and errors for jwave (its absorption diverges). For head and
    phantom media, a grid coarser than STAIRCASE_MM staircases the tissue transitions."""
    issues: list[Issue] = []
    g = model.get
    dx = g("grid.resolution_mm")
    if not _is_num(dx) or dx <= 0:
        return issues
    freqs = [t.get("freq_hz") for t in model.effective_transducers()]
    freqs = [float(f[0] if isinstance(f, (list, tuple)) and f else f) for f in freqs
             if _is_num(f) or (isinstance(f, (list, tuple)) and f and _is_num(f[0]))]
    medium = g("simulation.medium") or "layered"
    props = g("medium_properties") or {}
    tissues = ["water"] if medium == "water" else list(props)
    speeds = [(props.get(t, {}) or {}).get("sound_speed") for t in tissues if isinstance(props.get(t), dict)]
    speeds = [(float(c), t) for c, t in zip(speeds, tissues) if _is_num(c) and c > 0]
    min_ppw = g("grid.min_ppw")
    min_ppw = float(min_ppw) if _is_num(min_ppw) and min_ppw > 0 else 6.0
    if freqs and speeds:
        f = max(freqs)
        c, tissue = min(speeds)
        ppw = c / (f * dx / 1e3)
        if ppw < min_ppw:
            need = c / (f * min_ppw) * 1e3
            jwave = str(g("acoustic_backend") or "").startswith("jwave")
            issues.append(Issue(
                "error" if jwave else "warning", "grid.resolution_mm",
                f"{ppw:.1f} points per wavelength at {f / 1e3:.0f} kHz in {tissue} ({c:.0f} m/s), "
                f"below the minimum of {min_ppw:g}: set {need:.2f} mm or finer"
                + (" (jwave diverges below the minimum)" if jwave else "")))
    if medium in ("layered", "phantom") and dx > STAIRCASE_MM:
        issues.append(Issue(
            "warning", "grid.resolution_mm",
            f"Above {STAIRCASE_MM} mm, staircasing at the head tissue transitions (skull, scalp) "
            "may affect the results; use 0.75 mm or finer for results you report"))
    return issues


def uncertainty_issues(model: ConfigModel) -> list[Issue]:
    """uncertainty_medium_layer.m errors on a missing bounds file or an invalid edit
    (badOverride); edited bounds are a warning, as uncertainty_pipeline.m logs (editedBounds)."""
    if model.get("simulation.uncertainty") is not True:
        return []
    if str(model.get("simulation.medium") or "") == "water":      # uncertainty_pipeline.m
        return [Issue("error", "simulation.uncertainty",
                      "Uncertainty analysis does not apply to free water: the variants change tissue "
                      "properties only. Turn it off, or choose a layered or phantom medium.")]
    from .uncertainty import OVERRIDES_KEY, VARIANT_SHORT, override_errors, property_sets
    issues = [Issue("error", OVERRIDES_KEY, f"Edited uncertainty bounds: {why}") for why in override_errors(model)]
    if issues:
        return issues
    sets = property_sets(model, model.schema.toolbox_path.parent.parent)
    issues = [Issue("error", "simulation.uncertainty", f"{VARIANT_SHORT[variant]} variant: {why}")
              for variant, why in sets.errors.items()]
    n = sets.n_edits()
    if n:
        which = ", ".join(VARIANT_SHORT[v] for v in sets.edits)
        issues.append(Issue("warning", OVERRIDES_KEY,
                            f"{n} uncertainty bound value{'s' if n != 1 else ''} edited ({which}): these "
                            "variants no longer bracket the ITRUSST tissue-property bounds; report the "
                            "values you used"))
    return issues


def _path_issue(key: str, path, need: str, level: str = "error",
                host_checked: bool = True) -> Issue | None:
    """A placement tool's folder ('dir') or file ('file') that is not on this computer.
    Runs submitted to a cluster over SSH read it there: the submit tests it on the host
    (remote.host_check_command, host_checked) or not, so here it is only noted or left
    out. Without a cluster, a missing path is reported at the given level."""
    p = Path(str(path))
    if p.is_dir() if need == "dir" else p.is_file():
        return None
    noun = "Folder" if need == "dir" else "File"
    host = sn.remote_host()
    if host:
        return Issue("info", key, f"{noun} not on this computer; the submit checks it on {host}") \
            if host_checked else None
    return Issue(level, key, f"{noun} not found on this computer: {path}. A path on a cluster? "
                             "Choose Cluster over SSH under QuickStart › Infrastructure")


def _add(issues: list[Issue], issue: Issue | None) -> None:
    if issue is not None:
        issues.append(issue)


def _ep_from_placement(model: ConfigModel, ti: int) -> str | None:
    """How PRESTUS sets an empty focal_distance_ep of transducer ti after placement, or
    None when it cannot (preproc_transducer_placement.m, focal_distance_calculation.m):
    PlanTUS and TUS_entry from the target depth along the chosen axis; manual and MNI
    placement from the trans_pos -> focus_pos distance. Localite and heuristic placement
    need it as input."""
    mode = str(model.get("placement.mode") or "manual")
    if mode == "plantus":
        return "PlanTUS: exit plane to target along the chosen axis"
    if mode == "tus_entry":
        return "TUS_entry: exit plane to target"
    if mode == "mni":
        return "from the placement.mni trans_pos_mm -> focus_pos_mm distance"
    if mode == "manual" and all(not is_empty(model.get(f"{TX}.{k}", ti))
                                for k in ("trans_pos", "focus_pos")):
        return "from the trans_pos -> focus_pos distance"
    return None


def drive_issues(model: ConfigModel) -> list[Issue]:
    """A custom annular transducer (no library serial) is driven by its focal depth setting
    and target ISPPA (fill_annular_drive.m): without phases it needs focal_distance_ep (or
    _bowl), without an amplitude a target ISPPA. Flat rings keep needing phases."""
    issues: list[Issue] = []
    for ti, t in enumerate(model.effective_transducers()):
        if t.get("type") != "annular" or not is_empty(t.get("serial")):
            continue
        ann = t.get("annular") or {}
        if not isinstance(ann, dict):
            continue
        no_phase = is_empty(ann.get("elem_phase_deg")) and is_empty(ann.get("elem_phase_rad"))
        depth = not is_empty(t.get("focal_distance_ep")) or not is_empty(t.get("focal_distance_bowl"))
        flat = _is_num(ann.get("curv_radius_mm")) and not math.isfinite(ann["curv_radius_mm"])
        if no_phase and (flat or not depth):
            issues.append(Issue("error", f"{TX}.focal_distance_ep",
                                "No steering: set the focal depth setting"
                                + (" (flat rings need element phases)" if flat else "")
                                + ", or element phases from calibration (advanced)", ti))
        if is_empty(ann.get("elem_p_amp")) and is_empty(t.get("target_isppa_wcm2")):
            issues.append(Issue("error", f"{TX}.target_isppa_wcm2",
                                "No drive level: set the target free-water ISPPA, or element "
                                "pressure amplitudes from calibration (advanced)", ti))
    return issues


# followup_issues reads files (the pressure map's sidecar); its answer is reused for
# _STATUS_TTL_S while the overrides and the lineage are unchanged.
_followup_cache: list[tuple[float, str, list[Issue]]] = []


def followup_issues(model: ConfigModel) -> list[Issue]:
    """Starting from earlier outputs: path.acoustic_input (load_acoustic_input.m: file,
    sidecar, medium, grid, transducers; the sidecar signature, check_sidecar_signature.m),
    io.adopted_* (thermal_simulation.m:163,292,306 skip a missing file silently) and a
    follow-up's parent config (followup.py lineage)."""
    from . import followup as fu
    key = repr((model.override_dict(), getattr(model, "lineage", None), str(model.path)))
    now = time.monotonic()
    for stamp, k, issues in _followup_cache:
        if k == key and now - stamp < _STATUS_TTL_S:
            return list(issues)
    issues: list[Issue] = []
    value = model.get("path.acoustic_input")
    if isinstance(value, str) and value.strip():
        p = fu.resolve(model, value.strip())
        if not Path(value).expanduser().is_absolute():
            issues.append(Issue("info", "path.acoustic_input",
                                f"Relative path: MATLAB resolves it against its working folder "
                                f"(the Nexus launcher uses the config's folder: {p.parent})"))
        if not str(p).lower().endswith((".nii", ".nii.gz")):
            issues.append(Issue("warning", "path.acoustic_input",
                                "Expected a NIfTI pressure map (*_T1w*_pressure.nii.gz)"))
        issues += fu.pressure_issues(model, p, need_level=False)
    issues += fu.adopted_issues(model) + fu.lineage_issues(model)
    _followup_cache[:] = [(time.monotonic(), key, issues)]
    return list(issues)


def _on(v: Any) -> bool:
    """A 0/1 flag or bool config value that is set."""
    return v is True or (_is_num(v) and v != 0)


def multitransducer_issues(model: ConfigModel) -> list[Issue]:
    """Multi-transducer and grid-orientation combinations PRESTUS refuses or reduces."""
    issues: list[Issue] = []
    g = model.get
    n = len(model.effective_transducers())
    axisym = _on(g("grid.axisymmetric"))
    is_async = n > 1 and g("simulation.transducer_coupling") == "async"     # is_async_mode.m
    medium = g("simulation.medium") or "layered"

    # grid_transducer_location.m:50-57: non-layered media keep transducer(1) only
    if n > 1 and not is_async and "layered" not in str(medium):
        issues.append(Issue("warning", "simulation.medium",
                            f"'{medium}' simulations model only transducer 1; the other "
                            f"{n - 1} transducer(s) are dropped. Use a layered medium for several "
                            "transducers"))
    # source_create.m:241-244: axisymmetric kWaveArray sources take one transducer
    if n > 1 and axisym and not is_async and g("grid.use_kWaveArray") not in (0, False):
        issues.append(Issue("error", "grid.axisymmetric",
                            "Axisymmetric simulations support one transducer; switch "
                            "grid.axisymmetric off for several transducers"))
    # combine_async_intensity.m:134-139: async fields must be 3-D
    if is_async and axisym:
        issues.append(Issue("error", "grid.axisymmetric",
                            "Async coupling combines 3-D fields; axisymmetric (2-D) results "
                            "cannot be combined. Switch grid.axisymmetric off"))
    # grid_axisymmetry.m:84-90: axisymmetry needs the beam on the grid z axis
    if g("grid.mode") == "ras_plus" and axisym:
        issues.append(Issue("error", "grid.mode",
                            "grid.mode 'ras_plus' is incompatible with grid.axisymmetric: the "
                            "beam must lie on the grid z axis ('focal_axis')"))
    return issues


def heating_issues(model: ConfigModel) -> list[Issue]:
    """Timing and thermal grid checks load_parameters.m runs when run_heating_sims is on
    (it calls thermal_parameters.m), and the thermal FOV against the acoustic FOV."""
    issues: list[Issue] = []
    g = model.get
    if _on(g("modules.run_heating_sims")):
        # thermal_parameters.m (whole_count): ptd/pri (pulses per train) and ptrd/ptri
        # (trains) must be whole numbers, and pri, ptri > 0 (the defaults are 0). Time
        # steps need no such check: periods are fitted to whole numbers of steps
        for total, interval, what in (("timing.ptd", "timing.pri", "pulses per pulse train"),
                                      ("timing.ptrd", "timing.ptri", "pulse trains")):
            v, t = g(interval), g(total)
            if not _is_num(v) or v <= 0:
                issues.append(Issue("error", interval,
                                    f"Heating is on but {interval} is not set (> 0): PRESTUS stops. "
                                    "Set the timing protocol (Timing tab)"))
            elif _is_num(t) and abs(t / v - round(t / v)) > 1e-6:
                lo = math.floor(t / v)
                near = f"{lo * v:g} or {(lo + 1) * v:g} s" if lo >= 1 else f"{v:g} s"
                issues.append(Issue("error", total,
                                    f"{total} / {interval} = {t:g} / {v:g} = {t / v:.3g} {what}; "
                                    f"PRESTUS needs a whole number. Nearest: {near}"))
        # thermal_parameters.m:64/:76/:81: pd, ptd or ptrd 0 leaves no sonication time
        zero = [k for k in ("timing.pd", "timing.ptd", "timing.ptrd") if _is_num(g(k)) and g(k) == 0]
        if zero:
            issues.append(Issue("warning", zero[0],
                                f"Heating is on but {', '.join(zero)} = 0: the thermal model has "
                                "no sonication time, so no heating"))
        # thermal_grid_setup.m:75-78: one thermal FOV extent per grid dimension
        thermal_fov = g("grid.thermal_fov_mm")
        if not is_empty(thermal_fov) and not _on(g("grid.axisymmetric")):
            if not (isinstance(thermal_fov, list) and len(thermal_fov) == 3 and all(_is_num(x) for x in thermal_fov)):
                issues.append(Issue("error", "grid.thermal_fov_mm",
                                    "Needs three extents [x, y, z] in mm (one per grid dimension)"))
    # resolve_acoustic_fov_params.m: the acoustic FOV is on only with both diameter and
    # length set; thermal_stage.m:89-91: thermal_use_acoustic_fov needs it
    diam, length = g("grid.acoustic_fov_diameter_mm"), g("grid.acoustic_fov_length_mm")
    fov_on = fov.state(diam, length) == fov.PARTIAL
    if _on(g("grid.thermal_use_acoustic_fov")) and not fov_on:
        issues.append(Issue("info", "grid.thermal_use_acoustic_fov",
                            "Has no effect without an acoustic FOV (set both "
                            "grid.acoustic_fov_diameter_mm and acoustic_fov_length_mm)"))
    # thermal_grid_setup.m:79-80: thermal_fov_mm is clamped to the grid the thermal stage
    # starts from, which is the acoustic FOV box when thermal_use_acoustic_fov is on
    thermal_fov = g("grid.thermal_fov_mm")
    if fov_on and _on(g("grid.thermal_use_acoustic_fov")) and len(model.effective_transducers()) == 1 \
            and isinstance(thermal_fov, list) and len(thermal_fov) == 3 and all(_is_num(x) for x in thermal_fov) \
            and _is_num(diam) and _is_num(length) and g("grid.mode") != "ras_plus":
        if max(thermal_fov[0], thermal_fov[1]) > diam or thermal_fov[2] > length:
            issues.append(Issue("info", "grid.thermal_fov_mm",
                                f"Larger than the acoustic FOV ({diam:g} mm across, {length:g} mm "
                                "long) that the thermal model runs in here; PRESTUS clamps it to "
                                "that box"))
    return issues


def _pichardo_shear_fit(f0: float) -> tuple[float, float]:
    """medium_elastic_properties.m pichardo_shear_fit: cS = a*rho + b, linear in frequency
    through the 270 and 836 kHz fits (extrapolated outside)."""
    t = (f0 - 270e3) / (836e3 - 270e3)
    return 0.458 + t * (0.386 - 0.458), 545.52 + t * (815.51 - 545.52)


def elastic_issues(model: ConfigModel) -> list[Issue]:
    """medium_elastic_properties.m:155-165: warning when the slowest shear wave has fewer
    than elastic.min_ppw_shear (default 6) points per wavelength. Predicted from the layered
    skull densities; pseudo-CT densities are only known at run time."""
    g = model.get
    if g("acoustic_backend") != "kwave_elastic" or (g("elastic.shear_mapping") or "pichardo") != "pichardo":
        return []
    if (g("simulation.medium") or "layered") != "layered" or _on(g("pct.enabled")):
        return []
    dx = g("grid.resolution_mm")
    txs = model.effective_transducers()
    f = txs[0].get("freq_hz") if txs else None
    f = f[0] if isinstance(f, list) and f else f
    if not _is_num(dx) or dx <= 0 or not _is_num(f) or f <= 0:
        return []
    rho_min = g("elastic.shear_density_min")
    rho_min = float(rho_min) if _is_num(rho_min) else 1200.0
    nu = g("elastic.poisson_min")
    nu = float(nu) if _is_num(nu) else 0.1
    a, b = _pichardo_shear_fit(float(f))
    props = g("medium_properties") or {}
    speeds = []
    for tissue in ("skull", "skull_cortical", "skull_trabecular"):    # tissuemask_binary skull
        p = props.get(tissue)
        if not isinstance(p, dict) or not _is_num(p.get("density")) or p["density"] <= rho_min:
            continue
        cs = a * p["density"] + b
        if _is_num(p.get("sound_speed")):                               # Poisson-ratio cap
            cs = min(cs, p["sound_speed"] * math.sqrt((1 - 2 * nu) / (2 * (1 - nu))))
        speeds.append((cs, tissue))
    if not speeds:
        return []
    cs, tissue = min(speeds)
    need = g("elastic.min_ppw_shear")
    need = float(need) if _is_num(need) else 6.0
    ppw = cs / (f * dx * 1e-3)
    if ppw >= need:
        return []
    return [Issue("warning", "grid.resolution_mm",
                  f"Shear waves in {tissue} (about {cs:.0f} m/s at {f / 1e3:.0f} kHz) get {ppw:.1f} "
                  f"points per wavelength, below elastic.min_ppw_shear = {need:g}: set "
                  f"{cs / (f * need) * 1e3:.2f} mm or finer")]


def _protocol_key(message: str) -> str:
    m = message.lower()
    if "ramp shape" in m:
        return "timing.pulse_ramp_shape"
    if "ramp" in m:
        return "timing.pulse_ramp_dur"
    if "'pulses'" in m or "'trains'" in m or "'custom'" in m:
        return "timing.async_schedule"
    return "timing.pd"


def protocol_issues(model: ConfigModel) -> list[Issue]:
    """What the Sonication protocol card lists in red (timing.py Protocol.problems and
    AsyncSchedule.problems, also for each transducer's own timing): a protocol PRESTUS cannot
    run as set. Run and Submit refuse to start while there is one. No pulse duration is not
    listed here (heating_issues covers the runs that need one)."""
    from . import timing as tm
    from .sequence import has_together_steps
    base = tm.Protocol.from_model(model.get)
    if not base.has_pulse:
        return []
    own = base.problems()
    issues = [Issue("error", _protocol_key(m), f"Sonication protocol: {m}") for m in own]
    sched = tm.AsyncSchedule.from_model(model)
    if sched is not None:
        issues += [Issue("error", "timing.async_schedule", f"Sonication protocol: {m}")
                   for m in sched.problems(has_together_steps(model))]
        for i, src in enumerate(sched.sources):
            if not src.overridden:
                continue
            for m in src.protocol.problems():
                if m not in own:
                    issues.append(Issue("error", f"{TX}.timing.pd" if "ramp" in m.lower() else _protocol_key(m),
                                        f"Sonication protocol, transducer {i + 1}: {m}", i))
    return issues


def sequence_issues(model: ConfigModel) -> list[Issue]:
    """A sonication sequence (sequence.py) that cannot run as planned automatically."""
    from .sequence import sequence_issues as _seq
    return _seq(model)


def gpu_issues(model: ConfigModel, remote: bool = False) -> list[Issue]:
    """A GPU code type (simulation.code_type, default matlab_gpu) for a run on this computer
    that has no NVIDIA GPU: MATLAB would stop at the start of the run (check_tool_availability.m).
    The run is local with platform 'matlab', or 'auto' where no scheduler is found, unless
    it is submitted over SSH (`remote`). The fix offered is matlab_cpu."""
    from . import jobs, labels, workload
    code = str(model.get("simulation.code_type") or "")
    if ("gpu" not in code or remote or not is_empty(model.get("hpc.gpu"))
            or not str(model.get("acoustic_backend") or "kwave").startswith("kwave")):
        return []
    platform = str(model.get("platform") or "auto")
    if not (platform == "matlab" or (platform == "auto" and jobs.scheduler() is None)):
        return []
    if workload.local_gpu() is not None:
        return []
    node = model.schema.get("simulation.code_type")
    return [Issue("error", "simulation.code_type",
                  f"This computer has no NVIDIA GPU, so “{labels.choice(node, code)}” cannot run here: "
                  f"use “{labels.choice(node, 'matlab_cpu')}”, or submit the run to a cluster",
                  fix=("simulation.code_type", "matlab_cpu"))]


def not_started(model: ConfigModel) -> bool:
    """A new study nobody has filled in yet: no config file, not the free-water demo, and no
    value set (no T1, transducer, or target). Its missing paths are expected then, so the
    window shows "Not set up yet" instead of colouring the header and tabs."""
    return (model.path is None and not model.overrides
            and not any(t for t in model.tx) and model.get("simulation.medium") != "water")


def all_issues(model: ConfigModel) -> list[Issue]:
    order = {"error": 0, "warning": 1, "info": 2}
    issues = (value_issues(model) + model.unknown_keys()
              + subject_issues(model) + rule_issues(model) + placement_issues(model)
              + library_issues(model) + isppa_issues(model) + defaults_issues(model)
              + uncertainty_issues(model) + grid_issues(model) + fov_issues(model) + grid_position_issues(model)
              + drive_issues(model)
              + followup_issues(model)
              + multitransducer_issues(model) + heating_issues(model) + elastic_issues(model)
              + protocol_issues(model) + sequence_issues(model))
    return sorted(issues, key=lambda i: order.get(i.level, 3))
