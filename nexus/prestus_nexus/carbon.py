"""Energy use and CO2 emissions of a PRESTUS run: predicted from the workload prediction, or
from the stage times a finished run recorded in run_stats.jsonl.

Model (Green Algorithms; Lannelongue, Grealey & Inouye 2021, Adv. Sci. 8:2100707):
    energy [kWh] = PUE x hours x (GPU W + cores x W per core + memory GB x W per GB) / 1000
    CO2 [g]      = energy x grid carbon intensity [g CO2e / kWh]

The same model and constants as the post-job report (functions/hpc/hpc_job_report.m): the
job's GPU counts for the whole run, as allocated, also while the job does CPU work, at its
rated board power (NVIDIA spec, `watts` in throughput.yaml `bandwidth`, which
gpu_rated_power.m reads too; a MIG slice its share of the card). Rated power is an
upper bound: k-Wave is memory-bound and draws less. Memory: the requested allocation
(hpc.memorylimit) for a prediction, the peak RAM for a finished run (as the report). The
constants are in throughput.yaml `energy`, with their sources; --carbon and --pue override them.

Not counted: untimed stages (segmentation, pseudo-CT), queue wait, storage, network, and
the embodied emissions of the hardware.

Headless:
    python -m prestus_nexus.carbon study.yaml                      # predicted
    python -m prestus_nexus.carbon records <run_stats.jsonl> [...] [--csv out.csv]
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from dataclasses import dataclass, field
from pathlib import Path

from . import workload as w
from .model import ConfigModel

# Used when throughput.yaml has no energy section (sources there)
DEFAULTS = {"carbon_g_per_kwh": 270.0, "pue": 1.67, "core_w": 12.0, "mem_w_per_gb": 0.3725,
            "gpu_w_unknown": 300.0, "region": "Netherlands"}
NOT_COUNTED = "untimed stages, queue wait, storage, and the hardware's embodied emissions"


@dataclass
class Constants:
    carbon_g_per_kwh: float
    pue: float
    core_w: float
    mem_w_per_gb: float
    gpu_w_unknown: float
    region: str = ""

    def basis(self) -> str:
        where = f"{self.region} grid " if self.region else "grid "
        return f"{where}{self.carbon_g_per_kwh:g} g CO2e/kWh, PUE {self.pue:g}"


def constants(table: dict | None = None, carbon: float | None = None, pue: float | None = None) -> Constants:
    """The energy constants of throughput.yaml (else DEFAULTS); carbon and pue override."""
    e = {**DEFAULTS, **{k: v for k, v in ((table or {}).get("energy") or {}).items() if v is not None}}
    if carbon is not None:
        e["carbon_g_per_kwh"] = carbon
    if pue is not None:
        e["pue"] = pue
    return Constants(float(e["carbon_g_per_kwh"]), float(e["pue"]), float(e["core_w"]),
                     float(e["mem_w_per_gb"]), float(e["gpu_w_unknown"]), str(e.get("region") or ""))


def gpu_watts(name_hint: str, table: dict | None, k: Constants) -> tuple[float, str]:
    """(rated W, label) of the GPU a hint names (hpc.gpu / partition, or gpuDevice name);
    the unknown-GPU default when no bandwidth entry with watts matches."""
    hint = w._norm(name_hint)
    spec = w._best_match([e for e in (table or {}).get("bandwidth") or [] if w._num(e.get("watts"))], hint) \
        if hint.strip("-") else None
    if spec is None:
        return k.gpu_w_unknown, f"GPU not identified: {k.gpu_w_unknown:g} W assumed"
    return float(spec["watts"]), f"{spec.get('name') or spec['match'][0]} {float(spec['watts']):g} W (rated)"


@dataclass
class Footprint:
    """Energy and CO2 as (expected, low, high), from the time range; power held fixed."""
    kwh: tuple[float, float, float]
    co2_g: tuple[float, float, float]
    basis: list[str] = field(default_factory=list)
    partial: bool = False                   # some stage untimed: a lower bound

    def line(self) -> str:
        more = " plus untimed stages" if self.partial else ""
        return (f"Energy: ~{_kwh(self.kwh)}, CO2: ~{_co2(self.co2_g)}{more}; "
                + "; ".join(self.basis))

    def short(self) -> str:
        return f"~{fmt_co2(self.co2_g[0])} CO2e"


def fmt_kwh(x: float) -> str:
    return f"{x:.2f} kWh" if x < 10 else f"{x:.0f} kWh"


def fmt_co2(g: float) -> str:
    if g >= 1000:
        return f"{g / 1000:.1f} kg"
    return f"{g:.0f} g" if g >= 10 else f"{g:.1f} g"


def _kwh(s) -> str:
    lo, hi = fmt_kwh(s[1]), fmt_kwh(s[2])
    return fmt_kwh(s[0]) if lo == hi else f"{fmt_kwh(s[0])} ({lo.split()[0]}-{hi})"


def _co2(s) -> str:
    lo, hi = fmt_co2(s[1]), fmt_co2(s[2])
    return fmt_co2(s[0]) if lo == hi else f"{fmt_co2(s[0])} ({lo}-{hi})"


def _energy(secs: tuple, watts: float, k: Constants):
    """kWh and g CO2 for job seconds at a power draw [W]."""
    kwh = tuple(k.pue * s * watts / 3.6e6 for s in secs)
    return kwh, tuple(x * k.carbon_g_per_kwh for x in kwh)


def host_power(cores: int, mem_gb: float, k: Constants) -> float:
    return cores * k.core_w + mem_gb * k.mem_w_per_gb


# ── predicted ────────────────────────────────────────────────────────────
def predict(model: ConfigModel, pred: "w.Prediction", table: dict | None = None,
            k: Constants | None = None) -> Footprint | None:
    """Footprint of the run a workload prediction describes; None while a simulation is untimed."""
    table = table if table is not None else w.load_throughput()
    k = k or constants(table)
    secs = [(p.label, p.seconds()) for p in pred.parts] + [(s.label, s.seconds()) for s in pred.stages]
    if not secs or any(s is None for _, s in secs):
        return None
    gpu = w._device_kind(model) == "gpu"
    job_s = tuple(sum(s[i] for _, s in secs) for i in range(3))
    cores = w.model_cores(model)[0]
    mem = w._num(model.get("hpc.memorylimit")) or 0.0
    basis = []
    gpu_w = 0.0
    if gpu:
        hint, detected = w.device_hint(model)
        gpu_w, label = gpu_watts(detected or hint, table, k)
        basis.append(label)
    basis.append(f"{cores} core{'s' if cores != 1 else ''} x {k.core_w:g} W, {mem:g} GB x {k.mem_w_per_gb:g} W")
    basis.append(k.basis())
    kwh, co2 = _energy(job_s, gpu_w + host_power(cores, mem, k), k)
    return Footprint(kwh, co2, basis, partial=bool(pred.untimed))


# ── finished runs ────────────────────────────────────────────────────────
def record(r: dict, table: dict | None = None, k: Constants | None = None) -> dict | None:
    """Energy and CO2 of one run_stats record from its own stage times; None without total_s."""
    table = table if table is not None else w.load_throughput()
    k = k or constants(table)
    total = w._num(r.get("total_s"))
    if total is None:
        return None
    gpu = "gpu" in str(r.get("code_type") or "")
    sim_s = sum(w._num(r.get(f)) or 0.0 for f in ("acoustic_s", "thermal_s", "stage_freefield_baseline_s",
                                                    "stage_posthoc_water_s"))
    cores = w.record_cores(r) or 1
    mem = w._num(r.get("peak_ram_gb")) or 0.0
    gpu_w, label = gpu_watts(str(r.get("gpu_model") or r.get("hpc_partition") or ""), table, k) if gpu else (0.0, "")
    kwh, co2 = _energy((total,), gpu_w + host_power(cores, mem, k), k)
    return {"study": r.get("study", ""), "timestamp": r.get("timestamp", ""), "code_type": r.get("code_type", ""),
            "acoustic_backend": r.get("acoustic_backend", ""), "medium": r.get("medium", ""),
            "resolution_mm": r.get("resolution_mm", ""), "gpu": r.get("gpu_model", "") if gpu else "",
            "gpu_w": gpu_w, "cores": cores, "peak_ram_gb": round(mem, 2),
            "sim_s": round(sim_s, 1), "total_s": round(total, 1), "kwh": round(kwh[0], 4),
            "co2_g": round(co2[0], 2), "gpu_basis": label, "constants": k.basis()}


CSV_FIELDS = ["study", "timestamp", "code_type", "acoustic_backend", "medium", "resolution_mm", "gpu", "gpu_w",
              "cores", "peak_ram_gb", "sim_s", "total_s", "kwh", "co2_g", "gpu_basis", "constants"]


def _model_for(study: str, prestus_root: str | None) -> ConfigModel | None:
    from .paths import base_default_for, find_prestus_root, toolbox_default
    from .schema import Schema
    root = find_prestus_root(prestus_root)
    if root is None:
        return None
    schema = Schema(base_default_for(study, root), toolbox_path=toolbox_default(root))
    return ConfigModel.from_file(schema, study)


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--carbon", type=float, help="grid carbon intensity [g CO2e/kWh] (default: throughput.yaml)")
    common.add_argument("--pue", type=float, help="data-centre PUE (default: throughput.yaml)")
    if argv[:1] == ["records"]:
        ap = argparse.ArgumentParser(prog="python -m prestus_nexus.carbon records", parents=[common],
                                     description="Energy and CO2 of finished runs from their run_stats.jsonl")
        ap.add_argument("files", nargs="+", help="run_stats.jsonl files (the parent folder names the study)")
        ap.add_argument("--csv", help="write one row per run here")
        a = ap.parse_args(argv[1:])
        table = w.load_throughput()
        k = constants(table, a.carbon, a.pue)
        rows = []
        for f in a.files:
            for r in w.read_records(f):
                r.setdefault("study", Path(f).parent.name)
                if (row := record(r, table, k)) is not None:
                    rows.append(row)
        if a.csv:
            with open(a.csv, "w", newline="", encoding="utf-8") as fh:
                wr = csv.DictWriter(fh, fieldnames=CSV_FIELDS)
                wr.writeheader()
                wr.writerows(rows)
        kwh = sum(r["kwh"] for r in rows)
        print(f"{len(rows)} runs: {fmt_kwh(kwh)}, {fmt_co2(kwh * k.carbon_g_per_kwh)} CO2e ({k.basis()})")
        return 0
    ap = argparse.ArgumentParser(prog="python -m prestus_nexus.carbon", parents=[common],
                                 description="Predicted energy and CO2 of a study config's run")
    ap.add_argument("study", help="study YAML")
    ap.add_argument("--prestus-root", help="PRESTUS checkout (default: this one)")
    ap.add_argument("--json", action="store_true")
    a = ap.parse_args(argv)
    model = _model_for(a.study, a.prestus_root)
    if model is None:
        print("PRESTUS root not found; pass --prestus-root.", file=sys.stderr)
        return 2
    table = w.load_throughput()
    k = constants(table, a.carbon, a.pue)
    fp = predict(model, w.predict(model, throughput=table), table, k)
    if fp is None:
        print("Not predicted: a simulation has no timing data for this solver and device.")
        return 1
    if a.json:
        print(json.dumps({"kwh": fp.kwh, "co2_g": fp.co2_g, "basis": fp.basis, "partial": fp.partial}))
    else:
        print(fp.line())
        print(f"Not counted: {NOT_COUNTED}.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
