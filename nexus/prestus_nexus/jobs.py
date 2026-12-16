"""HPC jobs submitted through PRESTUS: find their IDs, query and cancel them, read their logs.

The Nexus does not write job scripts. "Submit to cluster" runs the study's
launcher with the configured platform, so PRESTUS submits as usual
(prestus_pipeline_start -> hpc_submit_job), and every submission prints
    Job "<name>" (ID: <id>) submitted successfully
which parse_submissions reads from the log. Chained pipelines (async,
multi-ISPPA, uncertainty) submit several jobs; each prints that line.

With a remote host (remote.RemoteHost), the scheduler commands run over SSH.

SLURM jobs also report their timing (elapsed, limit, time left), where they
run (node, or why they are pending), peak memory (sstat while running, sacct
after) and exit code. Their logs are in the job's working directory, PRESTUS'
<output>/log_hpc: <subj>_slurm_output_<id>.log, <subj>_slurm_error_<id>.log and,
once the report job has run, <subj>_job<id>_report.txt (hpc_job_report).
"""

from __future__ import annotations

import os
import re
import time
import shlex
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

from . import progress as prog
from .ui.errors import log_current

SUBMITTED = re.compile(r'Job "([^"]*)" \(ID: ([^)\s]+)\) submitted successfully')

# Scheduler states after which a job no longer changes
TERMINAL = {"COMPLETED", "FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL",
            "PREEMPTED", "BOOT_FAIL", "DEADLINE", "DONE", "FINISHED"}

# Job log files in the job's working directory (see hpc_submit_job, hpc_job_report)
LOG_PATTERNS = {"output": "*_slurm_output_{id}.log",
                "error": "*_slurm_error_{id}.log",
                "report": "*_job{id}_report.txt"}
TAIL_BYTES = 200_000
PROGRESS_TAIL_BYTES = 2_000_000   # local reads: the filter keeps a few kB of it


@dataclass
class Job:
    job_id: str
    name: str = ""
    state: str = "SUBMITTED"
    elapsed: str = ""          # [D-]HH:MM:SS as SLURM prints it
    time_limit: str = ""
    time_left: str = ""
    partition: str = ""
    where: str = ""            # node list while running, (Reason) while pending
    max_rss: str = ""          # peak memory, e.g. '12.3 GB'
    exit_code: str = ""
    work_dir: str = ""         # on the scheduler's side (remote path for SSH submissions)
    progress_log: str = ""     # the output log's progress lines (progress.RELEVANT), read_progress
    submitted: float = 0.0     # epoch [s] the Nexus learnt of the job
    parent: str = ""           # id of the job that submitted it (pipelines that submit from a job)
    expected: dict = field(default_factory=dict)   # predicted seconds per stage (whole-run progress)

    @property
    def finished(self) -> bool:
        return self.state.split()[0].rstrip("+") in TERMINAL

    @property
    def running(self) -> bool:
        return self.state.startswith("RUNNING")

    def time_warning(self) -> bool:
        """Running with little time left: under 10 % of the limit, but at least 15 min
        and at most 1 h (so a 24 h job warns at 1 h, a 1 h job at 15 min)."""
        left, limit = slurm_seconds(self.time_left), slurm_seconds(self.time_limit)
        if not self.running or left is None:
            return False
        return left < min(max(15 * 60, 0.1 * (limit or 0)), 3600)


def scheduler() -> str | None:
    """'slurm' or 'qsub' when its submit command is on PATH, else None."""
    if shutil.which("sbatch"):
        return "slurm"
    if shutil.which("qsub"):
        return "qsub"
    return None


JOB_ENV = ("SLURM_JOB_ID", "PBS_JOBID", "JOB_ID")   # set inside a SLURM, PBS/Torque or SGE job


def on_login_node(environ: dict | None = None) -> bool:
    """True on a computer that submits to a scheduler but is not inside a job: a cluster
    login node, where simulations must not run. Inside an interactive job (srun, salloc,
    qsub -I) the job variables are set and local runs are allowed."""
    env = os.environ if environ is None else environ
    return scheduler() is not None and not any(env.get(k) for k in JOB_ENV)


def parse_submissions(text: str) -> list[Job]:
    """Jobs announced in a PRESTUS log, in order, without duplicates."""
    jobs: list[Job] = []
    seen: set[str] = set()
    for name, job_id in SUBMITTED.findall(text):
        if job_id not in seen:
            seen.add(job_id)
            jobs.append(Job(job_id=job_id, name=name))
    return jobs


def _run(argv: list[str], timeout: float = 15) -> str:
    """stdout of argv; '' when it cannot run, times out or fails in any other way (callers
    treat '' as "no news" and keep the jobs' last known state)."""
    kwargs = {}
    if os.name == "nt":                  # no console window flashing up on every poll
        kwargs["creationflags"] = getattr(subprocess, "CREATE_NO_WINDOW", 0)
    try:
        out = subprocess.run(argv, capture_output=True, text=True, encoding="utf-8",
                             errors="replace", timeout=timeout, check=False, **kwargs)
    except (OSError, subprocess.SubprocessError, ValueError):  # TimeoutExpired is a SubprocessError
        return ""
    return out.stdout or ""


def _on(argv: list[str], remote=None) -> str:
    """Run argv here, or on the remote host over SSH (slower, so a longer timeout)."""
    if remote is None:
        return _run(argv)
    return _run(remote.wrap(argv), timeout=45)


# ── SLURM output ────────────────────────────────────────────────────────

def slurm_seconds(text: str) -> int | None:
    """[D-]HH:MM:SS, MM:SS or MM -> seconds; None for UNLIMITED, INVALID, empty."""
    m = re.fullmatch(r"(?:(\d+)-)?(\d+)(?::(\d+))?(?::(\d+))?", (text or "").strip())
    if not m:
        return None
    days = int(m.group(1) or 0)
    parts = [int(p) for p in m.group(2, 3, 4) if p is not None]
    if len(parts) == 3:
        h, mi, s = parts
    elif len(parts) == 2:
        h, mi, s = (0, *parts) if not m.group(1) else (parts[0], parts[1], 0)
    else:
        h, mi, s = (parts[0], 0, 0) if m.group(1) else (0, parts[0], 0)
    return ((days * 24 + h) * 60 + mi) * 60 + s


def format_rss(text: str) -> str:
    """SLURM memory ('2048K', '1.5G'; a bare number is KiB) -> '2.0 MB' style; '' if empty."""
    value = _rss_bytes(text or "")
    if value is None:
        return ""
    for unit in ("B", "KB", "MB", "GB"):
        if value < 1024:
            return f"{value:.0f} B" if unit == "B" else f"{value:.1f} {unit}"
        value /= 1024
    return f"{value:.1f} TB"


SQUEUE_FORMAT = "%i|%T|%M|%l|%L|%P|%R|%Z"


def parse_squeue(text: str) -> dict[str, dict]:
    """squeue -h -o SQUEUE_FORMAT lines -> {id: fields}."""
    out: dict[str, dict] = {}
    for line in text.splitlines():
        parts = line.strip().split("|")
        if len(parts) >= 2 and parts[0]:
            parts += [""] * (8 - len(parts))
            out[parts[0]] = {"state": parts[1], "elapsed": parts[2], "time_limit": parts[3],
                             "time_left": parts[4], "partition": parts[5], "where": parts[6],
                             "work_dir": parts[7]}
    return out


SACCT_FIELDS = "JobID,State,Elapsed,Timelimit,ExitCode,MaxRSS,NodeList,Partition,WorkDir"


def parse_sacct(text: str) -> dict[str, dict]:
    """sacct -n -P -o SACCT_FIELDS lines (job and step rows) -> {id: fields}.

    The job row gives state and timing; peak memory is the largest MaxRSS of its steps.
    """
    out: dict[str, dict] = {}
    rss: dict[str, float] = {}
    for line in text.splitlines():
        parts = line.strip().split("|")
        if len(parts) < 2 or not parts[0]:
            continue
        parts += [""] * (9 - len(parts))
        job, _, step = parts[0].partition(".")
        if not step:
            out[job] = {"state": parts[1].split()[0], "elapsed": parts[2], "time_limit": parts[3],
                        "exit_code": parts[4], "where": parts[6], "partition": parts[7],
                        "work_dir": parts[8]}
        if parts[5]:
            b = _rss_bytes(parts[5])
            if b is not None and b >= rss.get(job, -1):
                rss[job] = b
                out.setdefault(job, {})["max_rss_raw"] = parts[5]
    for job, fields in out.items():
        if "max_rss_raw" in fields:
            fields["max_rss"] = format_rss(fields.pop("max_rss_raw"))
    return out


def parse_sstat(text: str) -> dict[str, str]:
    """sstat -n -P -o JobID,MaxRSS lines -> {job id: peak memory so far}."""
    best: dict[str, tuple[float, str]] = {}
    for line in text.splitlines():
        parts = line.strip().split("|")
        if len(parts) >= 2 and parts[0] and parts[1]:
            job = parts[0].split(".")[0]
            b = _rss_bytes(parts[1])
            if b is not None and b >= best.get(job, (-1, ""))[0]:
                best[job] = (b, parts[1])
    return {job: format_rss(raw) for job, (_, raw) in best.items()}


def _rss_bytes(text: str) -> float | None:
    m = re.fullmatch(r"([\d.]+)([KMGTP]?)", text.strip())
    if not m:
        return None
    return float(m.group(1)) * 1024 ** ("KMGTP".find(m.group(2) or "K") + 1)


def parse_qstat(text: str) -> dict[str, str]:
    """qstat table rows -> {id: state}; state letters as qstat prints them (Q, R, C, ...)."""
    out: dict[str, str] = {}
    for line in text.splitlines():
        parts = line.split()
        if len(parts) >= 5 and re.match(r"^\d+", parts[0]):
            letter = parts[-2] if len(parts) >= 6 else parts[4]
            out[parts[0]] = {"Q": "PENDING", "R": "RUNNING", "C": "COMPLETED", "E": "RUNNING",
                             "H": "HELD", "F": "FINISHED"}.get(letter, letter)
    return out


def _apply(job: Job, fields: dict) -> None:
    for key, value in fields.items():
        if value or key == "where":
            setattr(job, key, value)


def query(jobs: list[Job], kind: str | None = None, remote=None) -> list[Job]:
    """Update the jobs from the scheduler (jobs it no longer lists keep their last values).

    SLURM: squeue for queued/running jobs (plus sstat for their peak memory so far),
    sacct for jobs squeue no longer lists.
    """
    kind = kind or (None if remote else scheduler())
    open_jobs = [j for j in jobs if not j.finished]
    if not open_jobs or kind is None:
        return jobs
    ids = [j.job_id for j in open_jobs]
    by_id = {j.job_id: j for j in open_jobs}
    if kind == "slurm":
        queued = parse_squeue(_on(["squeue", "-h", "-j", ",".join(ids), "-o", SQUEUE_FORMAT], remote))
        for job_id, fields in queued.items():
            if job_id in by_id:
                _apply(by_id[job_id], fields)
        running = [i for i, f in queued.items() if f["state"] == "RUNNING"]
        if running and (remote is not None or shutil.which("sstat")):
            peaks = parse_sstat(_on(["sstat", "-n", "-P", "-a", "-j", ",".join(running),
                                     "-o", "JobID,MaxRSS"], remote))
            for job_id, peak in peaks.items():
                if job_id in by_id and peak:
                    by_id[job_id].max_rss = peak
        missing = [i for i in ids if i not in queued]
        if missing and (remote is not None or shutil.which("sacct")):
            done = parse_sacct(_on(["sacct", "-n", "-P", "-j", ",".join(missing),
                                    "-o", SACCT_FIELDS], remote))
            for job_id, fields in done.items():
                if job_id in by_id:
                    _apply(by_id[job_id], fields)
                    by_id[job_id].time_left = ""
    else:
        states = parse_qstat(_on(["qstat"] + ids, remote))
        for job in open_jobs:
            if job.job_id in states:
                job.state = states[job.job_id]
    return jobs


def cancel_command(job_ids: list[str], kind: str | None = None) -> list[str]:
    kind = kind or scheduler()
    return (["scancel"] if kind == "slurm" else ["qdel"]) + list(job_ids)


def cancel(job_ids: list[str], kind: str | None = None, remote=None) -> str:
    """Cancel jobs; returns the scheduler's output."""
    if not job_ids:
        return ""
    return _on(cancel_command(job_ids, kind), remote)


# ── job logs ────────────────────────────────────────────────────────────

def _tail_file(path: Path, nbytes: int = TAIL_BYTES) -> str:
    with open(path, "rb") as f:
        f.seek(0, 2)
        size = f.tell()
        f.seek(max(0, size - nbytes))
        data = f.read()
    text = data.decode(errors="replace")
    return text if size <= nbytes else "…\n" + text.split("\n", 1)[-1]


def read_log(job: Job, which: str, remote=None) -> tuple[str, str]:
    """(path, last TAIL_BYTES of the text) of one of the job's logs (LOG_PATTERNS key).

    Read from the file system when the job's folder is visible here (on the cluster,
    or the project drive mounted locally via the SSH folder mapping), else over SSH.
    ('', '') when the folder is unknown or the file does not exist (yet).
    """
    if not job.work_dir:
        return "", ""
    pattern = LOG_PATTERNS[which].format(id=job.job_id)
    local_dir = job.work_dir if remote is None else remote.to_local_or_none(job.work_dir)
    if local_dir and Path(local_dir).is_dir():
        hits = sorted(Path(local_dir).glob(pattern))
        if not hits:
            return "", ""
        try:
            return str(hits[-1]), _tail_file(hits[-1])
        except OSError:
            return str(hits[-1]), ""
    if remote is None:
        return "", ""
    script = (f"cd {shlex.quote(job.work_dir)} && f=$(ls -1 {pattern} 2>/dev/null | tail -n 1) "
              f"&& [ -n \"$f\" ] && echo \"$PWD/$f\" && tail -c {TAIL_BYTES} \"$f\"")
    out = _run(remote.ssh(script), timeout=45)
    path, _, text = out.partition("\n")
    return path.strip(), text


# ── progress (progress.py) ──────────────────────────────────────────────

def read_progress(jobs: list[Job], remote=None) -> list[Job]:
    """Set progress_log of the running jobs (and of jobs that ended since the last read)
    to the progress lines of their output log.

    Local folders (or folders mapped from the cluster) are read from the file system, the
    last PROGRESS_TAIL_BYTES of each log; the others in one SSH call that greps all logs.
    Jobs whose log cannot be read keep their last progress_log.
    """
    wanted = [j for j in jobs if j.work_dir and (j.running or (j.finished
                                                                and not j.progress_log.endswith("\n#end")))]
    over_ssh: list[Job] = []
    for job in wanted:
        pattern = LOG_PATTERNS["output"].format(id=job.job_id)
        local_dir = job.work_dir if remote is None else remote.to_local_or_none(job.work_dir)
        if local_dir and Path(local_dir).is_dir():
            hits = sorted(Path(local_dir).glob(pattern))
            if hits:
                try:
                    _set_progress(job, prog.relevant_lines(_tail_file(hits[-1], PROGRESS_TAIL_BYTES)))
                except OSError:  # best-effort: progress is optional; the next poll reads the log again
                    pass
        elif remote is not None:
            over_ssh.append(job)
    if over_ssh:
        out = _run(remote.ssh(progress_script(over_ssh)), timeout=45)
        for job_id, text in parse_progress_output(out).items():
            for job in over_ssh:
                if job.job_id == job_id:
                    _set_progress(job, text)
    return jobs


def _set_progress(job: Job, text: str) -> None:
    # '#end' marks the read after the job ended: it is not read again
    job.progress_log = text + ("\n#end" if job.finished else "")


PROGRESS_MARK = "@@prestus-job "


def progress_script(jobs: list[Job]) -> str:
    """Shell script printing, per job, a marker line and the progress lines of its output log."""
    parts = []
    for job in jobs:
        pattern = LOG_PATTERNS["output"].format(id=job.job_id)
        parts.append(f"echo {shlex.quote(PROGRESS_MARK + job.job_id)}; "
                     f"f=$(ls -1 {shlex.quote(job.work_dir)}/{pattern} 2>/dev/null | tail -n 1); "
                     f"[ -n \"$f\" ] && grep -a -E {shlex.quote(prog.RELEVANT_ERE)} \"$f\" | tail -n 2000")
    return "; ".join(parts) + "; true"


def parse_progress_output(text: str) -> dict[str, str]:
    """progress_script output -> {job id: progress lines}."""
    out: dict[str, list[str]] = {}
    current = None
    for line in text.splitlines():
        if line.startswith(PROGRESS_MARK):
            current = line[len(PROGRESS_MARK):].strip()
            out[current] = []
        elif current is not None:
            out[current].append(line)
    return {k: "\n".join(v) for k, v in out.items()}


def poll(jobs: list[Job], kind: str | None = None, remote=None) -> list[Job]:
    """query, then read_progress for the SLURM jobs (their logs are where PRESTUS writes them)."""
    jobs = query(jobs, kind, remote)
    if (kind or (None if remote else scheduler())) == "slurm":
        try:
            read_progress(jobs, remote)
        except Exception:  # best-effort: progress must never stop the job polling
            log_current("jobs: cannot read the progress logs")
    return jobs


def job_progress(job: Job) -> "prog.RunProgress | None":
    """The job's parsed progress; None before anything was read."""
    if not job.progress_log:
        return None
    p = prog.RunProgress.from_text(job.progress_log.removesuffix("\n#end"))
    if job.finished and not (p.finished or p.failed):
        if job.state.startswith("COMPLETED"):
            p.finished, p.open_stages = True, []
        else:
            p.failed = True
    return p


# ── time limit, child jobs, keeping the list ────────────────────────────

def timeout_risk(job: Job, eta_s: float | None) -> bool:
    """A running job whose time left (eta_s, from its progress) exceeds the time it has left
    before the scheduler's limit: it will probably end in TIMEOUT."""
    left = slurm_seconds(job.time_left)
    return job.running and eta_s is not None and left is not None and eta_s > left


def child_jobs(jobs: list[Job], now: float | None = None) -> list[Job]:
    """Jobs that the listed jobs submitted themselves (their logs print PRESTUS' 'submitted
    successfully' line: e.g. the k-Wave drive check, uncertainty and multi-ISPPA stages), not
    yet in the list."""
    known = {j.job_id for j in jobs}
    new: list[Job] = []
    for job in jobs:
        p = job_progress(job)
        for name, job_id in (p.children if p is not None else []):
            if job_id not in known:
                known.add(job_id)
                new.append(Job(job_id=job_id, name=name, submitted=now or time.time(), parent=job.job_id))
    return new


STORE_KEY = "cluster_jobs"
STORE_MAX = 50


def to_store(jobs: list[Job], kind: str | None, remote: bool) -> dict:
    """The job list for the session (newest STORE_MAX, without their logs)."""
    keep = sorted(jobs, key=lambda j: j.submitted)[-STORE_MAX:]
    rows = []
    for j in keep:
        d = dict(j.__dict__)
        d.pop("progress_log", None)
        rows.append(d)
    return {"kind": kind, "remote": bool(remote), "jobs": rows}


def from_store(data) -> tuple[list[Job], str | None, bool]:
    """(jobs, scheduler kind, submitted over SSH) from to_store's dict; empty when unreadable."""
    if not isinstance(data, dict):
        return [], None, False
    fields = set(Job.__dataclass_fields__) - {"progress_log"}
    out = []
    for row in data.get("jobs") or []:
        if isinstance(row, dict) and row.get("job_id"):
            out.append(Job(**{k: v for k, v in row.items() if k in fields}))
    return out, data.get("kind"), bool(data.get("remote"))
