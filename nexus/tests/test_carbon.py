"""carbon.py: energy and CO2 of a run, predicted and from run_stats records."""

import json

import pytest

from prestus_nexus import carbon as c
from prestus_nexus import workload as w
from prestus_nexus.model import ConfigModel

TABLE = w.load_throughput()
K = c.constants(TABLE)


def test_constants_from_table_and_overrides():
    e = TABLE["energy"]
    assert (K.carbon_g_per_kwh, K.pue, K.core_w, K.mem_w_per_gb) == (
        e["carbon_g_per_kwh"], e["pue"], e["core_w"], e["mem_w_per_gb"])
    assert set(e["sources"]) >= {"carbon_g_per_kwh", "pue", "core_w", "mem_w_per_gb"}
    k = c.constants(TABLE, carbon=100, pue=1.1)
    assert (k.carbon_g_per_kwh, k.pue) == (100, 1.1)
    assert c.constants({}).carbon_g_per_kwh == c.DEFAULTS["carbon_g_per_kwh"]


def test_every_gpu_in_the_bandwidth_table_has_rated_power():
    for e in TABLE["bandwidth"]:
        assert w._num(e.get("watts")) and 50 <= e["watts"] <= 1000, e["name"]


@pytest.mark.parametrize("hint, watts", [
    ("NVIDIA A100-PCIE-40GB", 250),                    # gpuDevice name
    ("gpu:nvidia_a100_80gb_pcie_3g.39gb:1", 129),      # SLURM gres of a MIG slice beats the full card
    ("NVIDIA A100 80GB PCIe", 300),
    ("Tesla P100-PCIE-16GB", 250),
    ("NVIDIA H100 80GB HBM3", 700),
])
def test_gpu_watts_by_name(hint, watts):
    assert c.gpu_watts(hint, TABLE, K)[0] == watts


def test_gpu_watts_unknown_falls_back():
    for hint in ("", "gpu40g", "some-new-card"):
        w_, label = c.gpu_watts(hint, TABLE, K)
        assert w_ == K.gpu_w_unknown and "assumed" in label


REC = {"code_type": "cpp_gpu", "gpu_model": "NVIDIA A100-PCIE-40GB", "n_cpu": 1, "acoustic_s": 155.0,
       "thermal_s": 1089.0, "stage_freefield_baseline_s": 33.0, "total_s": 1605.0, "peak_ram_gb": 16.4,
       "medium": "layered", "resolution_mm": 0.75}


def test_record_by_hand():
    k = c.Constants(250.0, 1.5, 10.0, 0.5, 300.0)
    r = c.record(REC, TABLE, k)
    host = 1 * 10 + 16.4 * 0.5
    kwh = 1.5 * 1605 * (250 + host) / 3.6e6          # GPU over the whole job, as hpc_job_report
    assert r["kwh"] == pytest.approx(kwh, abs=1e-4)
    assert r["co2_g"] == pytest.approx(kwh * 250, abs=0.01)
    assert r["gpu_w"] == 250 and r["sim_s"] == 1277.0


def test_record_cpu_run_has_no_gpu_power():
    k = c.Constants(250.0, 1.0, 10.0, 0.0, 300.0)
    r = c.record({**REC, "code_type": "cpp_cpu", "n_cpu": 8}, TABLE, k)
    assert r["gpu_w"] == 0 and r["gpu"] == ""
    assert r["kwh"] == pytest.approx(1605 * 80 / 3.6e6, abs=1e-4)


def test_record_without_total_is_skipped():
    assert c.record({k: v for k, v in REC.items() if k != "total_s"}, TABLE, K) is None


def _pred(rate_ns=1.0):
    rate = w.Rate(rate_ns, rate_ns * 0.5, rate_ns * 2, "test GPU")
    p = w.Prediction(grid=w.Grid((100, 100, 100), "test"))
    p.parts = [w.Part("Acoustic sim", 1, 1e8, 1000, rate), w.Part("Thermal sim", 1, 1e7, 1000, rate)]
    p.stages = [w.Fixed("Preprocessing", 100.0, 80.0, 150.0, "test")]
    return p


def _gpu_model(schema, gpu="a100-pcie-40gb", code="cpp_gpu"):
    m = ConfigModel(schema)
    m.set("simulation.code_type", code)
    m.set("platform", "slurm")
    m.set("hpc.gpu", gpu)
    m.set("hpc.cores", 2)
    m.set("hpc.memorylimit", 20)
    return m


def test_predict_by_hand(schema):
    k = c.Constants(200.0, 1.5, 10.0, 0.5, 300.0)
    pred = _pred()
    fp = c.predict(_gpu_model(schema), pred, TABLE, k)
    job_s = [pred.parts[0].seconds()[i] + pred.parts[1].seconds()[i] + pred.stages[0].seconds()[i] for i in range(3)]
    want = [1.5 * s * (250 + 2 * 10 + 20 * 0.5) / 3.6e6 for s in job_s]
    assert fp.kwh == pytest.approx(tuple(want))
    assert fp.co2_g == pytest.approx(tuple(x * 200 for x in want))
    assert fp.kwh[1] < fp.kwh[0] < fp.kwh[2]
    assert any("250 W" in b for b in fp.basis) and not fp.partial


def test_predict_cpu_code_type_counts_host_only(schema):
    k = c.Constants(200.0, 1.0, 10.0, 0.0, 300.0)
    pred = _pred()
    fp = c.predict(_gpu_model(schema, code="cpp_cpu"), pred, TABLE, k)
    host_s = sum(p.seconds()[0] for p in pred.parts) + pred.stages[0].s
    assert fp.kwh[0] == pytest.approx(host_s * 20 / 3.6e6)


def test_predict_untimed_simulation_gives_none(schema):
    pred = _pred()
    pred.parts[1].rate = None                     # negative control: a simulation without timing
    assert c.predict(_gpu_model(schema), pred, TABLE, K) is None


def test_predict_untimed_stage_marks_lower_bound(schema):
    pred = _pred()
    pred.untimed = ["segmentation (SimNIBS charm)"]
    fp = c.predict(_gpu_model(schema), pred, TABLE, K)
    assert fp.partial and "plus untimed stages" in fp.line()


def test_workload_prediction_carries_footprint(schema, tmp_path):
    from test_workload import _model
    m = _model(schema, tmp_path)
    m.set("grid.axisymmetric", 0)
    m.set("grid.default_dims", [140, 140, 240])
    m.set("hpc.gpu", "a100-pcie-40gb")
    m.set("platform", "slurm")
    pred = w.predict(m, records=[])
    assert pred.total() is not None
    assert pred.footprint is not None and pred.footprint.kwh[0] > 0
    assert "CO2e" in pred.summary()
    assert any(s.startswith("Energy:") and "250 W" in s for s in pred.lines())
    m.set("grid.axisymmetric", 1)                 # negative control: no timing for this solver
    m.set("grid.default_dims", [140, 240])
    assert w.predict(m, records=[]).footprint is None


def test_constants_match_the_post_job_report(prestus_root):
    """One model across PRESTUS: the Nexus defaults equal hpc_job_report.m's constants."""
    import re
    src = (prestus_root / "functions" / "hpc" / "hpc_job_report.m").read_text(encoding="utf-8")
    got = {m.group(1): float(m.group(2)) for m in re.finditer(r"^cp\.(\w+)\s*=\s*([\d.]+);", src, re.M)}
    assert got["pue"] == K.pue and got["carbon_intensity"] == K.carbon_g_per_kwh
    assert got["tdp_per_core_w"] == K.core_w and got["mem_power_w_per_gb"] == K.mem_w_per_gb
    assert got["tdp_per_gpu_w"] == K.gpu_w_unknown


def test_refit_keeps_energy_and_watts():
    merged = w.merge(TABLE, {"acoustic": [], "thermal": [], "stages": [], "factors": {}})
    assert merged["energy"] == TABLE["energy"]
    assert all("watts" in e for e in merged["bandwidth"])


def test_records_cli_writes_csv(tmp_path, capsys):
    study = tmp_path / "study_a"
    study.mkdir()
    (study / "run_stats.jsonl").write_text(json.dumps(REC) + "\n" + json.dumps({"code_type": "cpp_gpu"}) + "\n")
    out = tmp_path / "co2.csv"
    assert c.main(["records", str(study / "run_stats.jsonl"), "--csv", str(out), "--carbon", "100"]) == 0
    rows = out.read_text().splitlines()
    assert rows[0].startswith("study,") and len(rows) == 2 and rows[1].startswith("study_a,")
    assert "1 runs" in capsys.readouterr().out
