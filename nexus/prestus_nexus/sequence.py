"""Stances, the combinations that fire at the same time, and the sequence of combinations.

The user describes a multi-transducer design in three layers:

- stances: a transducer setup (device, position, focus, depth). One stance may appear in
  several steps; each appearance is one transducer entry, and entries with the same settings
  apart from their timing, name, and target ISPPA count as one stance (stance_ids). PRESTUS
  simulates a repeated stance's acoustic field once (acoustic_store_key.m).
- steps (combinations): the stances on at the same time. A step with several stances fires
  them 'together' (in sync, one clock: their fields interfere) or lets them take turns,
  pulse by pulse ('pulses') or train by train ('trains'), so their fields never overlap and
  only their heat adds.
- the sequence: steps one after another, each with its own pulse timing and a pause after it.

simulation.transducer_coupling and timing.async_schedule follow from that (write()):
one step of all transducers together is a coherent run; one step taking turns is an async
run with the 'pulses' or 'trains' schedule; anything else is an async run with the 'custom'
schedule, where transducer(i).timing_offset_s is when the transducer starts and
transducer(i).timing.* its pulse timing where it differs from the timing block, which holds
the protocol of the step that contains transducer 1 (thermal_schedule.m). In a 'custom'
step the transducers that take turns start PRI/N (or PTRI/N) apart, which is exactly the
'pulses' (or 'trains') schedule, and transducers that start at the same time with the same
timing form one firing group (firing_groups.m).

Two ways to simulate a plan (plan() picks one and says why):

- joint: the config runs as it is, one async run. Each stance gets its own acoustic
  simulation; one thermal simulation covers the whole sequence (async_transducer_pipeline.m).
  The transducers of a step fire together as a firing group (firing_groups.m): their complex
  fields are summed, so they interfere (on per-transducer grids after resampling them with
  the carrier removed, remap_complex_field.m).
- chain: one config per step, run as sequential follow-ups (sequential_pipeline.m). A step
  with several transducers is one coherent run. Each step starts from the previous step's
  end temperature and CEM43 maps, written after its post_ptri_dur (thermal_simulation.m),
  so the pause before step k+1 becomes step k's timing.post_ptri_dur. Each step gets its
  own grid (io.preproc_affix); sequential_pipeline.m would otherwise reuse step 1's grid.

Qt-free.
"""

from __future__ import annotations

import copy
import datetime as _dt
import math
from dataclasses import dataclass, field
from pathlib import Path

from .fsio import write_text_atomic
from .merge import mergestruct
from .model import TX, ConfigModel, Issue, iter_leaves
from .study import sanitize_affix
from .timing import TIMING_OVERRIDES, AsyncSchedule, Protocol

TOL = 1e-6                                   # s: offsets closer than this start together
BACKENDS = ("auto", "joint", "chain")
BACKEND_LABELS = {"auto": "Automatic", "joint": "One joint run", "chain": "Chain of runs"}
SESSION_KEY = "sequence_backend"             # session: resolved study path -> backend
STEP_KEYS = ("timing_offset_s", "timing")   # per-transducer keys a step config drops
STANCE_IGNORE = STEP_KEYS + ("name", "target_isppa_wcm2")   # not part of a stance's identity

# how the stances of one step fire
MODES = ("together", "pulses", "trains")
CHOICES = MODES + ("custom",)                # offered in the card; 'custom' asks for the delays
MODE_LABELS = {"together": "Together, in sync", "pulses": "Take turns, pulse by pulse",
               "trains": "Take turns, train by train", "custom": "Take turns, own start delays"}
MODE_HELP = {
    "together": "All stances fire every pulse at the same time from one clock (a phase-locked "
                "system): their pressure fields add and interfere.",
    "pulses": "The stances fire in turn within each pulse repetition interval, PRI/N apart: "
              "their fields never overlap, only their heat adds. Needs N × PD ≤ PRI.",
    "trains": "The stances fire in turn within each pulse train repetition interval, PTRI/N "
              "apart: their fields never overlap, only their heat adds. Needs N × PTD ≤ PTRI.",
    "custom": "Each stance starts after its own delay within the step, typed by hand "
              "(transducer.timing_offset_s). Pulses that overlap interfere while both are on "
              "(timing.overlap_phase)."}


class SequenceError(ValueError):
    """The plan cannot be run with the chosen backend (its errors, joined)."""


def _num(v) -> float | None:
    if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
        return None
    return float(v)


def _close(a, b) -> bool:
    a, b = _num(a), _num(b)
    if a is None or b is None:
        return a is None and b is None
    return abs(a - b) <= TOL * max(1.0, abs(a), abs(b))


def fmt_s(v: float) -> str:
    """'90 s', '2.5 min', '1.5 h', '250 ms'."""
    if v is None or not math.isfinite(v):
        return "–"
    a = abs(v)
    if a == 0:
        return "0 s"
    if a < 1:
        return f"{v * 1e3:.3g} ms"
    if a < 120:
        return f"{v:.3g} s"
    if a < 7200:
        return f"{v / 60:.3g} min"
    return f"{v / 3600:.3g} h"


# ── reading ────────────────────────────────────────────────────────────────────

def is_sequence(model: ConfigModel) -> bool:
    """Several transducers on the async 'custom' schedule (thermal_schedule.m)."""
    return (model.n_transducers > 1 and model.get("simulation.transducer_coupling") == "async"
            and str(model.get("timing.async_schedule") or "") == "custom")


@dataclass
class Step:
    transducers: list[int]                   # 0-based transducer indices, in firing order
    start_s: float
    protocol: Protocol
    freqs: list[float] = field(default_factory=list)
    mixed: bool = False                      # its transducers have different timing
    offsets: list[float] = field(default_factory=list)   # each one's start after start_s [s]
    mode: str = "together"                   # MODES, or 'custom' (irregular start delays)

    @property
    def duration_s(self) -> float:
        """How long each stance of the step sonicates: its PTRD, as one run spans timing.ptrd."""
        return self.protocol.total_duration_s

    @property
    def span_s(self) -> float:
        """Start of the step's last stance after its first (taking turns) [s]."""
        return max(self.offsets, default=0.0)

    @property
    def end_s(self) -> float:
        return self.start_s + self.span_s + self.duration_s

    @property
    def multi(self) -> bool:
        return len(self.transducers) > 1

    @property
    def together(self) -> bool:
        """Several stances firing in sync: their fields are summed coherently."""
        return self.multi and self.mode == "together"

    def timing(self) -> dict[str, float]:
        return {f: float(getattr(self.protocol, f)) for f in TIMING_OVERRIDES}


def _same_protocol(a: Protocol, b: Protocol) -> bool:
    return all(_close(getattr(a, f), getattr(b, f)) for f in TIMING_OVERRIDES)


def _turn_window(p: Protocol) -> float:
    """Latest start after a step's first stance at which another stance still takes a turn
    in the same step (one PTRI, or one PRI without train repetition) [s]."""
    return p.ptri if p.has_repetition else (p.pri if p.has_train else 0.0)


def turn_offsets(mode: str, p: Protocol, n: int) -> list[float]:
    """Start of each of n stances after the first, as thermal_schedule.m's 'pulses' and
    'trains' schedules lay them out (0 for 'together')."""
    if n < 2 or mode not in ("pulses", "trains"):
        return [0.0] * n
    period = p.pri if mode == "pulses" else p.ptri
    return [j * period / n for j in range(n)]


def default_delays(p: Protocol, n: int) -> list[float]:
    """Start delays to begin typing from: the 'pulses' layout when it fits, else 'trains'."""
    if p.has_train and n * p.pd <= p.pri * (1 + 1e-9):
        return turn_offsets("pulses", p, n)
    if p.has_repetition:
        return turn_offsets("trains", p, n)
    return [0.0] * n


def delay_problem(p: Protocol, offsets: list[float]) -> str:
    """Why ``offsets`` cannot be one step's own start delays ('' when they can). A stance that
    starts one turn window (PTRI, or PRI without train repetition) or later after the step's
    first stance is read back as a step of its own (steps())."""
    w = _turn_window(p)
    if w <= 0:
        return "Own start delays need a pulse train (PRI) to take turns in"
    if any(o < 0 for o in offsets):
        return "A delay cannot be negative"
    if offsets and min(offsets) > TOL:
        return "One stance starts the step: give it a delay of 0"
    late = [o for o in offsets if o >= w - TOL]
    if late:
        what = "pulse train repetition interval (PTRI" if p.has_repetition else "pulse repetition interval (PRI"
        return (f"A delay of {fmt_s(max(late))} reaches the next {what} = {fmt_s(w)}): that stance "
                "would start a step of its own. Use Add step for a later sonication")
    return ""


def _classify(offsets: list[float], p: Protocol) -> str:
    n = len(offsets)
    if n < 2 or all(abs(o) <= TOL for o in offsets):
        return "together"
    for mode, ok in (("pulses", p.has_train), ("trains", p.has_repetition)):
        if ok and all(_close(o, e) for o, e in zip(offsets, turn_offsets(mode, p, n))):
            return mode
    return "custom"


def steps(model: ConfigModel) -> list[Step]:
    """The steps of a sequence (async 'custom' schedule) in start order ([] when the config is
    not one). A transducer joins the step before it when it starts at the same time, or with
    the same timing within one turn window (it takes turns with that step's stances)."""
    if not is_sequence(model):
        return []
    sched = AsyncSchedule.from_model(model)
    order = sorted(range(sched.n), key=lambda i: (sched.sources[i].offset, i))
    out: list[Step] = []
    for i in order:
        src = sched.sources[i]
        if out:
            step = out[-1]
            rel = src.offset - step.start_s
            same = _same_protocol(step.protocol, src.protocol)
            if rel <= TOL or (same and not step.mixed and rel < _turn_window(step.protocol) - TOL):
                step.transducers.append(i)
                step.offsets.append(max(0.0, rel))
                step.freqs.append(src.freq_hz)
                step.mixed = step.mixed or not same
                continue
        out.append(Step([i], src.offset, src.protocol, [src.freq_hz], offsets=[0.0]))
    for s in out:
        s.mode = _classify(s.offsets, s.protocol)
        if s.mode == "together":
            order_ = sorted(range(len(s.transducers)), key=lambda j: s.transducers[j])
            s.transducers = [s.transducers[j] for j in order_]
            s.freqs = [s.freqs[j] for j in order_]
            s.offsets = [s.offsets[j] for j in order_]
    return out


def combinations(model: ConfigModel) -> list[Step]:
    """The steps of any config: a sequence's steps, else one step of every transducer, firing
    together (coherent) or taking turns (async 'pulses' / 'trains')."""
    n = model.n_transducers
    if n == 0:
        return []
    if is_sequence(model):
        return steps(model)
    p = Protocol.from_model(model.get)
    freqs = [_num(model.get(f"{TX}.freq_hz", i)) or 0.0 for i in range(n)]
    every = list(range(n))
    if n > 1 and model.get("simulation.transducer_coupling") == "async":
        mode = str(model.get("timing.async_schedule") or "pulses")
        mode = mode if mode in ("pulses", "trains") else "pulses"
        return [Step(every, 0.0, p, freqs, offsets=turn_offsets(mode, p, n), mode=mode)]
    return [Step(every, 0.0, p, freqs, offsets=[0.0] * n, mode="together")]


# ── stances ────────────────────────────────────────────────────────────────────

def _canon(v):
    if isinstance(v, dict):
        return tuple(sorted((str(k), _canon(x)) for k, x in v.items()))
    if hasattr(v, "tolist"):
        v = v.tolist()
    if isinstance(v, (list, tuple)):
        return tuple(_canon(x) for x in v)
    if isinstance(v, float):
        return round(v, 9)
    return v


def stance_ids(model: ConfigModel) -> list[int]:
    """Stance of each transducer (0, 1, … in order of first appearance): transducers with the
    same settings apart from STANCE_IGNORE are one stance."""
    keys: list = []
    out = []
    for t in model.effective_transducers():
        sig = _canon({k: v for k, v in (t or {}).items() if k not in STANCE_IGNORE})
        if sig not in keys:
            keys.append(sig)
        out.append(keys.index(sig))
    return out


def stance_letter(i: int) -> str:
    """'A', 'B', … 'Z', 'A2', …"""
    return chr(ord("A") + i % 26) + (str(i // 26 + 1) if i >= 26 else "")


def stance_label(model: ConfigModel, ti: int, ids: list[int] | None = None) -> str:
    ids = stance_ids(model) if ids is None else ids
    return stance_letter(ids[ti]) if 0 <= ti < len(ids) else "?"


def stance_mates(model: ConfigModel, ti: int) -> list[int]:
    """The other transducers with transducer ti's stance (its repeats)."""
    ids = stance_ids(model)
    return [j for j, s in enumerate(ids) if s == ids[ti] and j != ti] if 0 <= ti < len(ids) else []


def stances(model: ConfigModel) -> list[int]:
    """One transducer per stance (its first appearance), in stance order."""
    ids = stance_ids(model)
    return [ids.index(s) for s in range(max(ids, default=-1) + 1)]


def pauses(stps: list[Step]) -> list[float]:
    """Pause after each step but the last [s]; negative when the next starts early."""
    return [b.start_s - a.end_s for a, b in zip(stps, stps[1:])]


# ── planning ───────────────────────────────────────────────────────────────────

@dataclass
class Plan:
    steps: list[Step]
    pauses: list[float]
    post_s: float                            # timing.post_ptri_dur, after the last step
    preference: str                          # 'auto' | 'joint' | 'chain'
    backend: str                             # 'joint' | 'chain' | '' (cannot run)
    reason: str
    issues: list[Issue] = field(default_factory=list)

    @property
    def n(self) -> int:
        return len(self.steps)

    @property
    def total_s(self) -> float:
        return (max(s.end_s for s in self.steps) if self.steps else 0.0) + max(0.0, self.post_s)

    @property
    def errors(self) -> list[Issue]:
        return [i for i in self.issues if i.level == "error"]


def _issue(level: str, path: str, message: str, ti: int | None = None) -> Issue:
    return Issue(level, path, message, ti)


def mode_issues(stps: list[Step]) -> list[Issue]:
    """Steps whose stances cannot take turns with their timing (thermal_schedule.m)."""
    out = []
    for k, s in enumerate(stps):
        n, p = len(s.transducers), s.protocol
        if n < 2:
            continue
        if s.mode == "pulses" and (not p.has_train or n * p.pd > p.pri * (1 + 1e-9)):
            out.append(_issue("error", "timing.pd",
                              f"Step {k + 1}: {n} stances taking turns pulse by pulse need "
                              f"{n} × PD ≤ PRI ({n} × {fmt_s(p.pd)} > {fmt_s(p.pri)}). Shorten "
                              "the pulse, let them take turns train by train, or fire them together",
                              s.transducers[0]))
        if s.mode == "trains" and (not p.has_repetition or n * p.ptd > p.ptri * (1 + 1e-9)):
            out.append(_issue("error", "timing.ptd",
                              f"Step {k + 1}: {n} stances taking turns train by train need "
                              f"{n} × PTD ≤ PTRI ({n} × {fmt_s(p.ptd)} > {fmt_s(p.ptri)}). Shorten "
                              "the pulse train, let them take turns pulse by pulse, or fire them together",
                              s.transducers[0]))
    return out


def plan(model: ConfigModel, preference: str = "auto") -> Plan | None:
    """How the sequence of ``model`` is simulated, with what stops it (None: no sequence)."""
    stps = steps(model)
    if not stps:
        return None
    preference = preference if preference in BACKENDS else "auto"
    g = model.get
    gaps = pauses(stps)
    post = _num(g("timing.post_ptri_dur")) or 0.0
    issues: list[Issue] = []
    heating = g("modules.run_heating_sims") in (1, True)

    together = [k for k, s in enumerate(stps) if s.together]
    overlap = [k for k, p in enumerate(gaps) if p < -TOL]
    per_tx_grid = g("grid.async_layout") == "per_transducer"

    # what each backend needs: a step firing together is summed coherently in one joint
    # run (firing_groups.m); a chain runs it as one coherent run
    if preference == "chain":
        backend = "chain"
        reason = ("Chosen here: the steps run one after another, each on its own grid, and each "
                  "starts from the previous step's end temperature and thermal dose")
    else:
        backend = "joint"
        reason = ("Each stance gets its own acoustic simulation (a repeated stance once), "
                  "stances that fire together are summed coherently, and one thermal simulation "
                  "covers the whole sequence" if together else
                  "Each stance gets its own acoustic simulation (a repeated stance once) and one "
                  "thermal simulation covers the whole sequence")

    issues += mode_issues(stps)
    for s in stps:
        if backend == "chain" and s.mode == "custom":
            issues.append(_issue("error", "transducer.timing_offset_s",
                                 f"Step {stps.index(s) + 1} has its own start delays; a chain runs "
                                 "each step as a plain run, so its stances fire together or take "
                                 "turns pulse by pulse or train by train", s.transducers[-1]))
        if s.mixed:
            names = ", ".join(f"T{i + 1}" for i in s.transducers)
            issues.append(_issue("error", "transducer.timing", f"{names} start together but have "
                                 "different pulse timing. Transducers that fire together share one "
                                 "timing; give them the same timing or different start times",
                                 s.transducers[-1]))
        p = s.protocol
        if heating and p.has_repetition and abs(p.ptrd / p.ptri - round(p.ptrd / p.ptri)) > 1e-6:
            issues.append(_issue("error", "transducer.timing.ptrd",
                                 f"Step {stps.index(s) + 1} sonicates {fmt_s(p.ptrd)}, which is not a "
                                 f"whole number of pulse train repetitions ({fmt_s(p.ptri)}); "
                                 "thermal_parameters.m stops the run", s.transducers[0]))

    if backend == "chain":
        for k in overlap:
            issues.append(_issue("error", "transducer.timing_offset_s",
                                 f"Step {k + 2} starts {fmt_s(-gaps[k])} before step {k + 1} ends. "
                                 "A chain needs each step to finish first", stps[k + 1].transducers[0]))
        # a pause becomes its step's post_ptri_dur; thermal_parameters.m fits it to the
        # nearest whole number of post_pt_timestep steps, so any length runs
        if g("simulation.uncertainty") is True:
            issues.append(_issue("error", "simulation.uncertainty",
                                 "Uncertainty mode cannot run a sequence as a chain: its variants "
                                 "share one preprocessing cache (uncertainty_pipeline.m), and the "
                                 "steps' stances need their own"))
        multi = [i + 1 for i, t in enumerate(model.effective_transducers())
                 if isinstance(t.get("target_isppa_wcm2"), list)
                 and len([x for x in t["target_isppa_wcm2"] if _num(x)]) > 1]
        if multi:
            issues.append(_issue("error", "transducer.target_isppa_wcm2",
                                 "A chain passes the end state of plain runs only; a list of target "
                                 f"ISPPAs (transducer {multi[0]}) makes a step a multi-ISPPA run",
                                 multi[0] - 1))
    elif backend == "joint":
        if per_tx_grid:
            issues.append(_issue("warning", "grid.async_layout",
                                 "With one grid per transducer, the heat of later stances is "
                                 "resampled onto transducer 1's grid and dropped outside it. The "
                                 "shared grid, or a chain of runs, keeps it"))
        if per_tx_grid and together:
            issues.append(_issue("warning", "grid.async_layout",
                                 f"Step {together[0] + 1} fires several transducers together: their "
                                 "complex fields are resampled onto transducer 1's grid with the "
                                 "carrier removed, which is accurate along the beam but less so in "
                                 "the skull. The shared grid needs no resampling"))

    if not heating:
        issues.append(_issue("warning", "modules.run_heating_sims",
                             "Heating is off: the pauses and durations of a sequence only matter "
                             "for the thermal simulation"))
    order = {"error": 0, "warning": 1, "info": 2}
    issues.sort(key=lambda i: order.get(i.level, 3))
    return Plan(stps, gaps, post, preference, backend, reason, issues)


# ── editing ────────────────────────────────────────────────────────────────────

@dataclass
class StepSpec:
    """A step as the card edits it: who fires (in firing order), how, with which timing, and
    the pause after it."""
    transducers: list[int]
    timing: dict[str, float]
    pause_after: float = 0.0
    mode: str = "together"
    offsets: list[float] | None = None       # 'custom': each one's start after the step's


def specs(model: ConfigModel) -> list[StepSpec]:
    stps = combinations(model)
    gaps = pauses(stps) + [0.0]
    return [StepSpec(list(s.transducers), s.timing(), max(0.0, p), s.mode, list(s.offsets))
            for s, p in zip(stps, gaps)]


def _rel_offsets(s: StepSpec) -> list[float]:
    n = len(s.transducers)
    if s.mode == "custom" and s.offsets and len(s.offsets) == n:
        return [max(0.0, float(o)) for o in s.offsets]
    p = Protocol(**{f: float(s.timing.get(f, 0.0)) for f in TIMING_OVERRIDES})
    return turn_offsets(s.mode, p, n)


def _reset(model: ConfigModel, path: str, ti: int = 0) -> None:
    if model.is_overridden(path, ti):
        model.reset(path, ti)


def _clear_step_keys(model: ConfigModel, ti: int) -> None:
    for key in ("timing_offset_s",) + tuple(f"timing.{f}" for f in TIMING_OVERRIDES):
        _reset(model, f"{TX}.{key}", ti)


def write(model: ConfigModel, spec: list[StepSpec], label: str = "Edit sequence") -> None:
    """Store the steps with PRESTUS' keys. One step of every transducer is a plain run:
    coherent when its stances fire together, async 'pulses' / 'trains' when they take turns.
    Otherwise the steps are laid out back to back with their pauses on the async 'custom'
    schedule: start times into transducer.timing_offset_s (PRI/N or PTRI/N apart for stances
    taking turns), the timing of the step with transducer 1 into the timing block, and every
    other step's differences from it into transducer.timing.*."""
    with model.edit(label):
        if len(spec) == 1 and spec[0].mode in MODES:
            s = spec[0]
            for f in TIMING_OVERRIDES:
                model.set(f"timing.{f}", float(s.timing[f]))
            for ti in range(model.n_transducers):
                _clear_step_keys(model, ti)
            if model.n_transducers < 2 or len(s.transducers) < 2:
                _reset(model, "simulation.transducer_coupling")
                _reset(model, "timing.async_schedule")
            elif s.mode == "together":
                model.set("simulation.transducer_coupling", "coherent")
                _reset(model, "timing.async_schedule")
            else:
                model.set("simulation.transducer_coupling", "async")
                model.set("timing.async_schedule", s.mode)
            return
        model.set("simulation.transducer_coupling", "async")
        model.set("timing.async_schedule", "custom")
        assigned: dict[int, dict[str, float]] = {}
        start = 0.0
        for s in spec:
            rel = _rel_offsets(s)
            for ti, r in zip(s.transducers, rel):
                assigned[ti] = {"timing_offset_s": start + r,
                                **{f"timing.{f}": float(s.timing[f]) for f in TIMING_OVERRIDES}}
            start += max(rel, default=0.0) + float(s.timing.get("ptrd", 0.0)) + max(0.0, float(s.pause_after))
        if 0 in assigned:
            for f in TIMING_OVERRIDES:
                model.set(f"timing.{f}", assigned[0][f"timing.{f}"])
        for ti in sorted(assigned):
            for key, value in assigned[ti].items():
                if ti == 0:
                    inherited = 0.0 if key == "timing_offset_s" else _num(model.get(key))
                else:
                    inherited = assigned.get(0, {}).get(key)
                path = f"{TX}.{key}"
                if _close(value, inherited):
                    _reset(model, path, ti)
                else:
                    model.set(path, value, ti)


def _new_transducer(model: ConfigModel, repeat: int | None) -> int:
    """Append a transducer: a repeat of transducer ``repeat``'s stance (its settings but not
    its timing), or a new stance, which starts at transducer 1's settings until placed."""
    ti = model.add_transducer()
    if repeat is not None and 0 < repeat < ti:
        for sub, value in list(iter_leaves(copy.deepcopy(model.tx[repeat]))):
            if sub.split(".")[0] not in STEP_KEYS:
                model.set(f"{TX}.{sub}", value, ti)
    return ti


def make_sequence(model: ConfigModel) -> None:
    """Fire the existing transducers one after another (each its own step, no pause),
    keeping a sequence that is already set up."""
    if is_sequence(model):
        return
    spec = []
    for s in specs(model):
        for ti in s.transducers:
            spec.append(StepSpec([ti], dict(s.timing)))
    write(model, spec, "Fire the transducers one after another")


def add_step(model: ConfigModel, pause_s: float = 0.0, repeat: int | None = None) -> int:
    """Append a step of one stance (new, or a repeat of transducer ``repeat``'s stance) after
    the last step, with the last step's timing; return its transducer index."""
    with model.edit("Add a step"):
        spec = specs(model)
        ti = _new_transducer(model, repeat)
        spec[-1].pause_after = max(0.0, float(pause_s))
        spec.append(StepSpec([ti], dict(spec[-1].timing)))
        write(model, spec, "Add a step")
    return ti


def add_to_step(model: ConfigModel, k: int, repeat: int | None = None, mode: str | None = None) -> int:
    """Add a stance (new, or a repeat of transducer ``repeat``'s) to step k, firing with its
    stances (together unless the step takes turns, or ``mode``); return its transducer index."""
    with model.edit(f"Add a stance to step {k + 1}"):
        spec = specs(model)
        k = min(max(0, k), len(spec) - 1)
        ti = _new_transducer(model, repeat)
        s = spec[k]
        s.transducers.append(ti)
        if mode in MODES:
            s.mode = mode
        elif s.mode == "custom":
            s.offsets = (s.offsets or [0.0] * (len(s.transducers) - 1)) + [0.0]
        write(model, spec, f"Add a stance to step {k + 1}")
    return ti


def set_mode(model: ConfigModel, k: int, mode: str) -> None:
    """How the stances of step k fire: MODES."""
    if mode not in MODES:
        return
    spec = specs(model)
    if 0 <= k < len(spec):
        spec[k].mode = mode
        write(model, spec, f"Step {k + 1}: {MODE_LABELS[mode].lower()}")


def set_delays(model: ConfigModel, k: int, offsets: list[float]) -> None:
    """Start delays of step k's stances after the step's start, in the order of
    Step.transducers (its 'custom' mode). Delays that match PRI/N or PTRI/N read back as
    'pulses' or 'trains', all zero as 'together'. Raises ValueError (delay_problem)."""
    spec = specs(model)
    if not 0 <= k < len(spec) or len(offsets) != len(spec[k].transducers):
        return
    s = spec[k]
    p = Protocol(**{f: float(s.timing.get(f, 0.0)) for f in TIMING_OVERRIDES})
    why = delay_problem(p, offsets)
    if why:
        raise ValueError(why)
    s.mode = _classify([float(o) for o in offsets], p)     # regular delays: a plain schedule
    s.offsets = [float(o) for o in offsets] if s.mode == "custom" else None
    write(model, spec, f"Step {k + 1}: start delays")


def set_pause(model: ConfigModel, k: int, seconds: float) -> None:
    spec = specs(model)
    spec[k].pause_after = max(0.0, float(seconds))
    write(model, spec, f"Pause after step {k + 1}")


def set_timing(model: ConfigModel, k: int, values: dict[str, float]) -> None:
    """Change step k's timing (pd, pri, ptd, ptri, ptrd); later steps move, pauses stay."""
    spec = specs(model)
    spec[k].timing.update({f: float(v) for f, v in values.items() if f in TIMING_OVERRIDES})
    write(model, spec, f"Timing of step {k + 1}")


def whole_trains(duration: float, ptri: float) -> float:
    """``duration`` rounded to a whole number (>= 1) of pulse train repetitions."""
    if not ptri or ptri <= 0:
        return duration
    return max(1, math.floor(duration / ptri + 0.5)) * ptri     # half up, not to even


def join_previous(model: ConfigModel, k: int) -> None:
    """Fire step k with step k-1 (with step k-1's timing): together, unless step k-1's
    stances take turns."""
    spec = specs(model)
    if k <= 0 or k >= len(spec):
        return
    prev = spec[k - 1]
    prev.transducers += spec[k].transducers
    if prev.mode not in ("pulses", "trains"):
        prev.mode, prev.offsets = "together", None
    prev.pause_after = spec[k].pause_after
    del spec[k]
    write(model, spec, f"Fire step {k + 1} with step {k}")


def separate(model: ConfigModel, k: int) -> None:
    """Give each transducer of step k its own step, one after another."""
    spec = specs(model)
    s = spec[k]
    if len(s.transducers) < 2:
        return
    parts = [StepSpec([ti], dict(s.timing)) for ti in s.transducers]
    parts[-1].pause_after = s.pause_after
    spec[k:k + 1] = parts
    write(model, spec, f"Separate step {k + 1}")


def remove_transducers(model: ConfigModel, gone: list[int], label: str = "Remove stance") -> None:
    """Remove transducers (not transducer 1) and the steps they leave empty; later steps move
    earlier, the pauses stay."""
    gone = sorted({ti for ti in gone if 0 < ti < model.n_transducers})
    if not gone:
        return
    spec = specs(model)
    with model.edit(label):
        for s in spec:
            keep = [j for j, ti in enumerate(s.transducers) if ti not in gone]
            if s.offsets is not None and len(s.offsets) == len(s.transducers):
                s.offsets = [s.offsets[j] for j in keep]
            s.transducers = [s.transducers[j] for j in keep]
        spec = [s for s in spec if s.transducers]
        for ti in reversed(gone):
            model.remove_transducer(ti)
        for s in spec:
            s.transducers = [ti - sum(1 for g in gone if g < ti) for ti in s.transducers]
        write(model, spec, label)


def remove_step(model: ConfigModel, k: int) -> None:
    """Remove step k and its transducers; not the step with transducer 1."""
    spec = specs(model)
    if not 0 <= k < len(spec) or 0 in spec[k].transducers:
        return
    remove_transducers(model, spec[k].transducers, f"Remove step {k + 1}")


# ── chain of runs ──────────────────────────────────────────────────────────────

def _raw_affix(affix: str) -> str:
    return affix[len("_desc-"):] if affix.startswith("_desc-") else affix.lstrip("_")


def step_affix(model: ConfigModel, k: int) -> str:
    """Raw io.output_affix of step k (1-based): the plan's label plus 'step<k>'."""
    base = _raw_affix(sanitize_affix(model.get("io.output_affix") or ""))
    return f"{base}_step{k}" if base else f"step{k}"


def step_path(plan_path: Path, k: int) -> Path:
    plan_path = Path(plan_path)
    return plan_path.with_name(f"{plan_path.stem}_step-{k}{plan_path.suffix or '.yaml'}")


def chain_configs(model: ConfigModel, pl: Plan) -> list[ConfigModel]:
    """One plain config per step (step 1 runs first; the rest are its sequential
    follow-ups). Raises SequenceError when the plan has errors or is not a chain."""
    if pl.backend != "chain" or pl.errors:
        raise SequenceError("; ".join(i.message for i in pl.errors) or "The sequence is not a chain")
    out = []
    created = _dt.datetime.now().replace(microsecond=0).isoformat()
    for k, (s, after) in enumerate(zip(pl.steps, pl.pauses + [pl.post_s]), start=1):
        child = ConfigModel(model.schema, model.library)
        child.load_dict(model.override_dict())
        txs = []
        for ti in s.transducers:
            t = copy.deepcopy(model.tx[0]) if ti == 0 else mergestruct(model.tx[0], model.tx[ti])
            for key in STEP_KEYS:
                t.pop(key, None)
            txs.append(t)
        child.tx = txs or [{}]
        child.tx_as_list = len(txs) > 1
        for f in TIMING_OVERRIDES:
            child.set(f"timing.{f}", float(getattr(s.protocol, f)))
        child.set("timing.post_ptri_dur", max(0.0, float(after)))
        child.reset("timing.async_schedule")
        child.reset("grid.async_layout")
        if s.together:
            child.set("simulation.transducer_coupling", "coherent")
        elif s.multi:                               # taking turns: thermal_schedule.m lays them out
            child.set("simulation.transducer_coupling", "async")
            child.set("timing.async_schedule", s.mode)
        else:
            child.reset("simulation.transducer_coupling")
        child.set("modules.run_heating_sims", 1)
        child.set("modules.run_nifti_creation", 1)
        for key in ("io.acoustic_cache_affix", "io.thermal_cache_affix", "io.preproc_affix"):
            child.reset(key)
        affix = step_affix(model, k)
        child.set("io.output_affix", affix)
        if k > 1:
            # own grid: sequential_pipeline.m would reuse step 1's (another stance)
            child.set("io.preproc_affix", sanitize_affix(affix))
            for key in ("io.adopted_heatmap", "io.adopted_cem43", "io.adopted_cem43_iso"):
                child.reset(key)                       # set by sequential_pipeline.m
        parent = str(model.path.resolve()) if model.path is not None else ""
        child.lineage = {"parent_config": parent, "type": "sequence_step", "step": k,
                         "steps": pl.n, "created": created}
        out.append(child)
    return out


HEADER = ("Step {k} of {n} of the sonication sequence in {plan}. Written by the PRESTUS Nexus "
          "when the sequence is run; edit the sequence there, not this file.")


def write_chain(model: ConfigModel, pl: Plan) -> list[Path]:
    """Write the step configs next to the plan config; return their paths in order."""
    if model.path is None:
        raise SequenceError("Save the config first")
    paths = []
    for k, child in enumerate(chain_configs(model, pl), start=1):
        p = step_path(model.path, k)
        write_text_atomic(p, child.to_yaml(HEADER.format(k=k, n=pl.n, plan=model.path.name)))
        child.path = p
        paths.append(p)
    return paths


def launch_target(model: ConfigModel, options, preference: str = "auto"):
    """(config to run, pipeline options, notes) for the Run tab. A chained sequence runs
    its step 1 with steps 2.. (and then the study's own follow-ups) as its sequential
    chain; everything else runs the config itself. Raises SequenceError for a sequence
    that cannot run."""
    pl = plan(model, preference)
    if pl is None:
        return model.path, options, []
    if pl.errors:
        raise SequenceError("The sonication sequence cannot run: " +
                            "; ".join(i.message for i in pl.errors))
    if pl.backend != "chain":
        return model.path, options, []
    paths = write_chain(model, pl)
    opts = copy.deepcopy(options)
    opts.sequential_configs = [str(p.resolve()) for p in paths[1:]] + \
        [c for c in options.sequential_configs if c not in {str(p.resolve()) for p in paths}]
    notes = [f"Sequence: {pl.n} steps as a chain of runs, starting with {paths[0].name}"]
    return paths[0], opts, notes


# ── backend preference (Nexus setting, per study, in the session) ───────────────

def load_backend(session, study: Path | None) -> str:
    if session is None or study is None:
        return "auto"
    store = session.get(SESSION_KEY) or {}
    v = store.get(str(Path(study).resolve())) if isinstance(store, dict) else None
    return v if v in BACKENDS else "auto"


def save_backend(session, study: Path, backend: str) -> None:
    store = dict(session.get(SESSION_KEY) or {})
    key = str(Path(study).resolve())
    if backend == "auto" or backend not in BACKENDS:
        store.pop(key, None)
    else:
        store[key] = backend
    session.set(SESSION_KEY, store)


def sequence_issues(model: ConfigModel) -> list[Issue]:
    """Issues of the sequence under the automatic backend (checks.all_issues)."""
    pl = plan(model)
    return list(pl.issues) if pl is not None else []


def describe(model: ConfigModel, preference: str = "auto") -> str | None:
    """One line for the Run tab: how the sequence runs ('3 steps as a chain of 3 runs; step 2
    fires T2 + T3 together'); None without a sequence."""
    pl = plan(model, preference)
    if pl is None:
        return None
    together = [f"step {k + 1} fires " + " + ".join(f"T{i + 1}" for i in s.transducers)
                + (" together" if s.together else " with their own start delays"
                   if s.mode == "custom" else " in turn")
                for k, s in enumerate(pl.steps) if s.multi]
    how = {"joint": "as one joint run", "chain": f"as a chain of {pl.n} runs"}.get(pl.backend, "(cannot run)")
    order = ("overlapping in time" if any(p < -TOL for p in pl.pauses) else "one after another")
    return f"{pl.n} step{'s' if pl.n != 1 else ''}, {order}, {how}" + ("; " + ", ".join(together) if together else "")


def has_together_steps(model: ConfigModel) -> bool:
    return any(s.together for s in steps(model))


# the simulation grid: grid.async_layout, named after stances
GRID_LAYOUTS = ("shared", "per_transducer")
GRID_LABELS = {"shared": "One grid for all stances", "per_transducer": "One grid per stance"}
GRID_HELP = {
    "shared": "One grid sized for every stance and oriented by the grid orientation setting. "
              "Fields that fire together or overlap are summed without resampling.",
    "per_transducer": "Each stance gets its own grid, aligned with its beam and cropped to it, "
                      "as a run of that stance alone would. A repeated stance reuses its grid. "
                      "The fields are resampled onto stance A's grid to combine them, and heat "
                      "outside that grid is dropped."}


@dataclass
class GridChoice:
    """How the design's grid is set: ``text`` says what PRESTUS builds; ``choice`` is True
    when grid.async_layout applies (the Nexus compiles the design to an async run)."""
    text: str
    choice: bool


def grid_choice(model: ConfigModel, preference: str = "auto") -> GridChoice:
    """The simulation grid of the stances as the Nexus compiles them (write()): one stance or a
    run where all stances fire together is one coherent run on one grid; a chain gives each
    step its own run (chain_configs resets grid.async_layout); every other design is an async
    run, whose grid layout is the user's choice."""
    if len(stances(model)) <= 1:
        return GridChoice("One grid, oriented by the grid orientation setting: there is one stance.",
                          False)
    pl = plan(model, preference)
    if pl is not None and pl.backend == "chain":
        return GridChoice("Each step of the chain is its own run, on one grid for that step's "
                          "stances.", False)
    if model.get("simulation.transducer_coupling") != "async":
        return GridChoice("One grid for all stances, oriented by the grid orientation setting: "
                          "stances that fire together are simulated in one run.", False)
    return GridChoice("Each stance is simulated on its own; choose the grid they share or "
                      "get each.", True)


__all__ = ["Plan", "Step", "StepSpec", "SequenceError", "MODES", "CHOICES", "MODE_LABELS", "MODE_HELP",
           "is_sequence", "steps", "combinations", "turn_offsets", "stance_ids", "stance_letter",
           "stance_label", "stance_mates", "stances", "plan", "mode_issues", "specs", "write",
           "make_sequence", "add_step", "add_to_step", "set_mode", "set_delays", "default_delays", "delay_problem", "set_pause", "set_timing",
           "join_previous", "separate", "remove_transducers", "remove_step", "chain_configs", "write_chain", "launch_target",
           "load_backend", "save_backend", "sequence_issues", "whole_trains", "fmt_s",
           "GridChoice", "GRID_LAYOUTS", "GRID_LABELS", "GRID_HELP", "grid_choice"]
