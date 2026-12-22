"""Submit to a cluster over SSH, from a computer without sbatch/qsub.

The study folder must be visible on both sides, e.g. the project drive
mounted on a laptop (/Volumes/3000000.01) and the same drive on the cluster
(/project/3000000.01). Paths are translated by folder mappings (path_map, the
longest matching folder wins): the study folder, PRESTUS, and every config value
under a mapped folder (classify_paths; passed to load_parameters as overrides, so
the config file stays as it is). A config path on this computer outside every
mapping stops the submit, and one ssh call checks the inputs on the host first
(host_check_command).
The Nexus then runs, on the login node,

    ssh <host> bash -lc '<setup> && cd <study dir> && matlab -batch "..."'

so PRESTUS submits exactly as it would on the cluster (prestus_pipeline_start
-> hpc_submit_job), and follows the jobs with squeue/sacct/qstat over SSH.

Commands run with BatchMode=yes, so ssh never prompts. They log in with a key, or
through a shared connection: *Connect* (connect_command) logs in once, asking for the
password in a Nexus dialog (SSH_ASKPASS, see askpass.py), and keeps an OpenSSH master
connection open for CONTROL_PERSIST; every later command reuses it (ControlPath).
"""

from __future__ import annotations

import os
import re
import shlex
import stat
import sys
from dataclasses import dataclass, field
from pathlib import Path, PurePosixPath, PureWindowsPath

from . import launcher


CONTROL_PERSIST = "8h"        # how long the shared connection stays open once idle


def control_path() -> str:
    """Socket of the shared connection, one per user@host:port (%C is their hash)."""
    return str(Path.home() / ".ssh" / "prestus-nexus-%C")


def sharing_supported() -> bool:
    """OpenSSH on Windows has no connection sharing."""
    return os.name != "nt"


_WINDOWS_PATH = re.compile(r"^(?:[A-Za-z]:(?:[\\/]|$)|\\\\|//[^/])")


def _windows_style(text: str) -> bool:
    """A drive-letter (Z:\\, z:/) or UNC (\\\\server\\share, //server/share) path."""
    return bool(_WINDOWS_PATH.match(text))


def _under(path: str, prefix: str, fold: bool) -> bool:
    """path is prefix or lies below it (forward slashes); fold: ignore case (Windows)."""
    head = path[:len(prefix)]
    if fold:
        head, prefix = head.lower(), prefix.lower()
    return head == prefix and (len(path) == len(prefix) or path[len(prefix)] == "/")


def _local_prefixes(local: str) -> set[str]:
    """A mapped local folder as written and resolved, with forward slashes."""
    if _windows_style(local):
        out = {PureWindowsPath(local).as_posix().rstrip("/")}
        if os.name == "nt":              # a mapped drive may resolve to its UNC path
            out.add(Path(local).expanduser().resolve().as_posix().rstrip("/"))
        return out
    return {Path(local).expanduser().as_posix().rstrip("/"),
            Path(local).expanduser().resolve().as_posix().rstrip("/")}


class PathMapError(ValueError):
    """A local path is not under any mapped prefix."""


@dataclass
class RemoteHost:
    host: str                                   # user@login-node, or a ~/.ssh/config alias
    path_map: list[tuple[str, str]] = field(default_factory=list)   # (local prefix, remote prefix)
    setup: str = ""                             # shell commands run first, e.g. 'module load slurm matlab/R2023b'
    matlab: str = "matlab"                      # MATLAB command on the remote side
    prestus_root: str = ""                      # remote PRESTUS checkout; '' = mapped local root

    # ── paths ───────────────────────────────────────────────────────────
    def to_remote(self, path: str | Path) -> str:
        """Local path -> remote path through the longest matching prefix."""
        local = Path(path).resolve().as_posix()
        best: tuple[str, str] | None = None
        for lp, rp in self.path_map:
            lp_n = Path(lp).expanduser().resolve().as_posix().rstrip("/")
            if _under(local, lp_n, _windows_style(local) or _windows_style(lp_n)) and \
                    (best is None or len(lp_n) > len(best[0])):
                best = (lp_n, rp.rstrip("/"))
        if best is None:
            raise PathMapError(f"{local} is not under a mapped local folder "
                               f"({', '.join(lp for lp, _ in self.path_map) or 'none set'})")
        return best[1] + local[len(best[0]):]

    def map_value(self, text: str) -> str | None:
        """A config string under a mapped local folder, on the host; None if it is not.

        Prefix match on the text as written (it may be a pattern such as sub-%03d, so
        it is not resolved), also against the resolved local folder (/tmp vs /private/tmp).
        Windows paths (Z:\\data, \\\\server\\share) are compared with forward slashes and,
        as Windows does, without regard to case.
        """
        win = _windows_style(text)
        if win:
            text = PureWindowsPath(text).as_posix()
        best: tuple[str, str] | None = None
        for lp, rp in self.path_map:
            for prefix in _local_prefixes(lp):
                if prefix and _under(text, prefix, win or _windows_style(prefix)) and \
                        (best is None or len(prefix) > len(best[0])):
                    best = (prefix, rp.rstrip("/"))
        return None if best is None else best[1] + text[len(best[0]):]

    def to_local_or_none(self, remote_path: str) -> str | None:
        """Remote path -> local path through the longest matching remote prefix, or None."""
        best: tuple[str, str] | None = None
        for lp, rp in self.path_map:
            rp_n = rp.rstrip("/")
            if rp_n and (remote_path == rp_n or remote_path.startswith(rp_n + "/")) and \
                    (best is None or len(rp_n) > len(best[0])):
                best = (rp_n, Path(lp).expanduser().as_posix().rstrip("/"))
        return None if best is None else best[1] + remote_path[len(best[0]):]

    def remote_root(self, local_root: Path) -> str:
        return self.prestus_root.rstrip("/") or self.to_remote(local_root)

    # ── commands ────────────────────────────────────────────────────────
    def ssh(self, script: str) -> list[str]:
        """argv running script in a login shell on the host (so 'module' works)."""
        if self.setup.strip():
            script = f"{self.setup.strip()} && {script}"
        return ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15", *self._shared(),
                self.host, "bash -lc " + shlex.quote(script)]

    def _shared(self) -> list[str]:
        """Reuse the connection opened by connect_command, if there is one."""
        return ["-o", f"ControlPath={control_path()}"] if sharing_supported() else []

    def wrap(self, argv: list[str]) -> list[str]:
        """A local argv (squeue, scancel, ...) run on the host instead."""
        return self.ssh(" ".join(shlex.quote(a) for a in argv))


def connect_command(remote: RemoteHost) -> list[str]:
    """ssh argv that logs in once (prompts through SSH_ASKPASS) and leaves a shared
    connection running in the background for CONTROL_PERSIST."""
    return ["ssh", "-o", "ControlMaster=yes", "-o", f"ControlPath={control_path()}",
            "-o", f"ControlPersist={CONTROL_PERSIST}", "-o", "ConnectTimeout=30",
            "-o", "ServerAliveInterval=60", remote.host, "true"]


def check_command(remote: RemoteHost) -> list[str]:
    """ssh argv that exits 0 when the shared connection is open."""
    return ["ssh", "-o", f"ControlPath={control_path()}", "-O", "check", remote.host]


def disconnect_command(remote: RemoteHost) -> list[str]:
    return ["ssh", "-o", f"ControlPath={control_path()}", "-O", "exit", remote.host]


def askpass_env(folder: Path | None = None) -> dict[str, str]:
    """Environment that makes ssh ask through the Nexus dialog (askpass.py).

    SSH_ASKPASS must be a single program, so a small wrapper script is written that
    starts this Python (or the frozen app) with --askpass. Needs OpenSSH >= 8.4 for
    SSH_ASKPASS_REQUIRE.
    """
    folder = folder or Path(os.environ.get("XDG_CONFIG_HOME") or Path.home() / ".config") / "prestus_nexus"
    folder.mkdir(parents=True, exist_ok=True)
    (Path.home() / ".ssh").mkdir(mode=0o700, exist_ok=True)
    if getattr(sys, "frozen", False):
        call = f'exec {shlex.quote(sys.executable)} --askpass "$@"'
    else:
        nexus_dir = Path(__file__).resolve().parents[1]
        call = (f'PYTHONPATH={shlex.quote(str(nexus_dir))}${{PYTHONPATH:+:$PYTHONPATH}} '
                f'exec {shlex.quote(sys.executable)} -m prestus_nexus --askpass "$@"')
    script = folder / "askpass.sh"
    script.write_text("#!/bin/sh\n" + call + "\n", encoding="utf-8")
    script.chmod(script.stat().st_mode | stat.S_IXUSR)
    return {"SSH_ASKPASS": str(script), "SSH_ASKPASS_REQUIRE": "force"}


def host_of(argv: list[str]) -> str:
    """The host in an ssh argv (the first word that is not an option or its value)."""
    i = 1
    while i < len(argv):
        if argv[i] in ("-o", "-O", "-p", "-i", "-l"):
            i += 2
        elif argv[i].startswith("-"):
            i += 1
        else:
            return argv[i]
    return ""


# Roots that exist only on this kind of computer, never on a Linux cluster
LOCAL_ONLY = ("/Volumes/", "/Users/", "/private/", "/Applications/", "/Library/", "/System/",
              "/opt/homebrew/")


@dataclass
class BlockedPath:
    """A config value that is a path on this computer and has no cluster form."""
    key: str
    value: str
    fix: str


@dataclass
class PathPlan:
    """Every path in a config, sorted for a run on the host (classify_paths)."""
    mapped: list[tuple[str, object]] = field(default_factory=list)   # overrides for load_parameters
    kept: list[tuple[str, str]] = field(default_factory=list)        # already host paths
    blocked: list[BlockedPath] = field(default_factory=list)
    checks: list[tuple[str, str, str]] = field(default_factory=list)  # (key, host path, need)


def _is_absolute(text: str) -> bool:
    return text.startswith(("/", "~")) or _windows_style(text)


def _config_leaves(model) -> list[tuple[str, object]]:
    """(dotted key, value) of every leaf of the merged config; transducers keyed
    'transducer.x' (one) or 'transducer(i).x' (several), as apply_config_overrides expects."""
    from .model import iter_leaves
    eff = model.effective()
    txs = eff.get("transducer")
    leaves = list(iter_leaves({k: v for k, v in eff.items() if k != "transducer"}))
    if isinstance(txs, list):
        for i, tx in enumerate(txs, 1):
            leaves += [(f"transducer({i}).{k}", v) for k, v in iter_leaves(tx)]
    elif isinstance(txs, dict):
        leaves += list(iter_leaves(txs, "transducer"))
    return leaves


def _fix_for(key: str) -> str:
    base = _base_key(key)
    if base.startswith("startup.simnibs_bin_path"):
        return "choose the cluster's SimNIBS (Medium › Segmentation › Scan cluster)"
    if base.startswith("startup."):
        return "set the program's folder on the cluster, or add a folder mapping"
    return "add a folder mapping, or set the path as the cluster sees it"


def classify_value(remote: RemoteHost, key: str, value: str) -> tuple[str, str | None]:
    """('mapped', host path) | ('kept', value) | ('blocked', None) | ('skip', None) for one
    string. Relative values and templates without a folder (t1_pattern) are skipped;
    a path under a folder mapping is translated; a path that is already the host's
    (under a mapped cluster folder, or absent here: /project/..., /home/...) is kept;
    a path that exists only here (Windows, /Volumes, /Users, or present on this computer)
    blocks the submit."""
    if not value or not _is_absolute(value):
        return "skip", None
    new = remote.map_value(value)
    if new is not None:
        return "mapped", new
    if _windows_style(value):
        return "blocked", None
    if any(r and _under(value, r.rstrip("/"), False) for _, r in remote.path_map):
        return "kept", value
    if value.startswith(LOCAL_ONLY) or value.rstrip("/") in {p.rstrip("/") for p in LOCAL_ONLY}:
        return "blocked", None
    if value.startswith("~"):
        return "kept", value                      # the cluster account's home
    probe = value.split("%", 1)[0].split("*", 1)[0]
    if probe not in ("", "/") and Path(probe).exists():
        return "blocked", None                    # exists here: a path on this computer
    return "kept", value


# What the host check tests per key: inputs a run reads must exist ('dir', 'file', 'exists',
# 'charm' = SimNIBS bin folder with charm); folders a run makes need their parent ('parent').
# A key of a placement mode is tested only when that mode is chosen; other paths are not
# tested (a feature that is off may name a path that is not there).
_CHECKS = {"path.anat": "dir", "path.seg": "parent", "path.sim": "parent",
           "startup.simnibs_bin_path": "charm", "path.acoustic_input": "file",
           "path.transducer_library": "exists", "transducer.library_path": "exists",
           "path.pct": "exists"}
_MODE_CHECKS = {"localite": {"path.localite_raw": "dir", "path.localite": "dir",
                             "path.localite_t1": "dir", "placement.localite.file": "file"},
                "plantus": {"placement.plantus.script_path": "dir", "placement.plantus.env_path": "dir"},
                "tus_entry": {"placement.tus_entry.script_path": "file",
                              "placement.tus_entry.env_path": "dir",
                              "placement.tus_entry.scalp_mask": "file",
                              "placement.tus_entry.target_mask": "file"}}


def _base_key(key: str) -> str:
    """'transducer(2).library_path' -> 'transducer.library_path'."""
    return "transducer." + key.split(").", 1)[1] if key.startswith("transducer(") else key


def _need(model, key: str) -> str | None:
    base = _base_key(key)
    if base in _CHECKS:
        return _CHECKS[base]
    return _MODE_CHECKS.get(str(model.get("placement.mode") or ""), {}).get(base)


def _t1_file(model, anat_host: str) -> str | None:
    """The host path of the subject's T1 (path.anat + path.t1_pattern % subject_id);
    None when the pattern cannot be filled in here."""
    pattern, sid = model.get("path.t1_pattern"), model.get("subject_id")
    if not isinstance(pattern, str) or not pattern or _is_absolute(pattern):
        return None
    try:
        name = pattern % int(sid) if "%" in pattern else pattern
    except (TypeError, ValueError):
        return None
    return anat_host.rstrip("/") + "/" + name


def classify_paths(model, remote: RemoteHost) -> PathPlan:
    """Sort every path value of the config (lists element by element) for a run on the host:
    overrides that translate the mapped ones, the ones kept as they are, the ones that block
    the submit (no cluster form), and the host-side existence checks (host_check_command)."""
    plan = PathPlan()
    for key, value in _config_leaves(model):
        if isinstance(value, str):
            kind, new = classify_value(remote, key, value)
            if kind == "mapped":
                plan.mapped.append((key, new))
            elif kind == "kept":
                plan.kept.append((key, value))
            elif kind == "blocked":
                plan.blocked.append(BlockedPath(key, value, _fix_for(key)))
            need = _need(model, key) if kind in ("mapped", "kept") else None
            if need:
                host = new if kind == "mapped" else value
                plan.checks.append((key, host, need))
                t1 = _t1_file(model, host) if key == "path.anat" else None
                if t1:
                    plan.checks.append(("path.t1_pattern", t1, "file"))
        elif isinstance(value, list) and value and all(isinstance(v, str) for v in value):
            out, changed = [], False
            for i, v in enumerate(value):
                kind, new = classify_value(remote, f"{key}[{i + 1}]", v)
                if kind == "blocked":
                    plan.blocked.append(BlockedPath(f"{key}[{i + 1}]", v, _fix_for(key)))
                out.append(new if kind == "mapped" else v)
                changed |= kind == "mapped"
            if changed:
                plan.mapped.append((key, out))
    return plan


def path_overrides(model, remote: RemoteHost) -> tuple[list[tuple[str, object]], list[str]]:
    """(overrides that translate the mapped paths, keys of paths that block the submit);
    see classify_paths."""
    plan = classify_paths(model, remote)
    return plan.mapped, [b.key for b in plan.blocked]


_MISSING = "PRESTUS_MISSING"
_DONE = "PRESTUS_CHECK_DONE"


def host_check_command(remote: RemoteHost, checks: list[tuple[str, str, str]]) -> list[str] | None:
    """One ssh call that tests the host paths of a run: inputs exist (a folder, a file, charm
    in the SimNIBS folder); a folder the run makes ('parent') exists or has a writable folder
    above it. Prints one PRESTUS_MISSING line per failure, then PRESTUS_CHECK_DONE; None
    when there is nothing to test.
    Paths with templates (%, *) are tested up to the folder before the template."""
    lines = []
    for key, path, need in checks:
        path = path.rstrip("/") or "/"
        if any(c in path for c in "%*?"):
            cut = min(i for i in (path.find(c) for c in "%*?") if i >= 0)
            path, need = path[:cut].rsplit("/", 1)[0] or "/", "dir"
        q, k = shlex.quote(path), shlex.quote(key)
        if need == "charm":
            test = f"test -e {q}/charm"
            what = "no charm in this folder"
        elif need == "dir":
            test, what = f"test -d {q}", "folder not found"
        elif need == "file":
            test, what = f"test -f {q}", "file not found"
        elif need == "exists":
            test, what = f"test -e {q}", "not found"
        else:   # made by the run (mkdir makes missing parents): the nearest existing folder must be writable
            test = (f"{{ d={q}; test -d \"$d\" || {{ while [ ! -e \"$d\" ]; do d=$(dirname \"$d\"); done; "
                    f"test -d \"$d\" -a -w \"$d\"; }}; }}")
            what = "cannot be made here (no writable folder above it)"
        lines.append(f"{test} || printf '%s\\t%s\\t%s\\t%s\\n' {_MISSING} {k} {q} {shlex.quote(what)}")
    if not lines:
        return None
    return remote.ssh("; ".join(lines + [f"echo {_DONE}"]))


def parse_host_check(text: str) -> tuple[bool, list[tuple[str, str, str]]]:
    """(the check ran to its end, [(key, host path, what) not found])."""
    missing = []
    for line in text.splitlines():
        parts = line.split("\t")
        if len(parts) == 4 and parts[0] == _MISSING:
            missing.append((parts[1], parts[2], parts[3]))
    return _DONE in text, missing


def run_host_check(remote: RemoteHost, checks: list[tuple[str, str, str]], runner=None,
                   timeout: float = 45) -> tuple[bool, list[tuple[str, str, str]], str]:
    """Run host_check_command: (completed, missing, error text). runner(argv) -> (code, out)."""
    argv = host_check_command(remote, checks)
    if argv is None:
        return True, [], ""
    if runner is None:
        import subprocess

        def runner(a):
            try:
                r = subprocess.run(a, capture_output=True, text=True, timeout=timeout)
            except (OSError, subprocess.TimeoutExpired) as e:
                return 255, str(e)
            return r.returncode, (r.stdout or "") + (r.stderr or "")
    code, out = runner(argv)
    done, missing = parse_host_check(out)
    if not done:
        return False, missing, (out.strip().splitlines() or [f"ssh exit {code}"])[-1]
    return True, missing, ""


# ── folder mappings (session) ───────────────────────────────────────────
MAP_KEY = "remote_path_map"            # [[local, remote], ...]


def session_path_map(session) -> list[tuple[str, str]]:
    """The folder mappings saved in the session; before the list existed, the one mapping
    of remote_local_prefix / remote_remote_prefix."""
    rows = session.get(MAP_KEY, None)
    if rows is None:
        local, rem = session.get("remote_local_prefix", ""), session.get("remote_remote_prefix", "")
        return [(str(local), str(rem))] if local and rem else []
    out = []
    for row in rows or []:
        if isinstance(row, (list, tuple)) and len(row) == 2 and str(row[0]).strip() and str(row[1]).strip():
            out.append((str(row[0]).strip(), str(row[1]).strip()))
    return out


def set_session_path_map(session, rows: list[tuple[str, str]]) -> None:
    session.set(MAP_KEY, [[a, b] for a, b in rows if a and b])


def suggested_mappings(local_os: str | None = None) -> list[tuple[str, str]]:
    """Donders cluster: every mounted project share is /project/<share> there."""
    local_os = local_os or ("windows" if os.name == "nt" else sys.platform)
    if local_os == "windows":
        return [("\\\\fileserver.dccn.nl\\project", "/project")]
    if local_os == "darwin":
        return [("/Volumes", "/project")]
    return []


# ── shares of the Donders file server mounted on this computer ─────────────
DCCN_FILESERVER = "fileserver.dccn.nl"
CLUSTER_SHARES = ("project", "home")   # the server's share path is the cluster path: /project/..., /home/...
HOME_SUBFOLDER = "PRESTUS"             # studies saved to the cluster home go to <home>/PRESTUS/<study folder>

_MOUNT_MAC = re.compile(r"^//(?:[^@/\s]+@)?(?P<server>[^/\s]+)(?P<path>/\S*) on (?P<local>.+?) \((?:smbfs|cifs)\b")
_MOUNT_LINUX = re.compile(r"^//(?P<server>[^/\s]+)(?P<path>/\S*) (?P<local>\S+) (?:cifs|smb3) ")
_mount_cache: tuple[float, list[tuple[str, str]]] | None = None


def parse_mounts(text: str) -> list[tuple[str, str]]:
    """(folder here, folder on the cluster) for each project or home share of the Donders
    file server in a mount table: `mount` on macOS, /proc/mounts on Linux. The server's
    share path is the cluster path, whatever the local mount is called, so
    //me@fileserver.dccn.nl/project/3000000.01 on /Volumes/3000000.01-1 (a second mount)
    gives (/Volumes/3000000.01-1, /project/3000000.01), and
    //me@fileserver.dccn.nl/home/group/me on /Volumes/me gives (/Volumes/me, /home/group/me)."""
    from urllib.parse import unquote
    out = []
    for line in text.splitlines():
        m = _MOUNT_MAC.match(line) or _MOUNT_LINUX.match(line)
        if not m or m["server"].lower() != DCCN_FILESERVER:
            continue
        parts = unquote(m["path"].replace("\\040", " ")).strip("/").split("/")
        if not parts[0] or parts[0].lower() not in CLUSTER_SHARES:
            continue
        local = m["local"].replace("\\040", " ").rstrip("/")
        out.append((local, "/" + "/".join([parts[0].lower()] + parts[1:])))
    return out


def mounted_shares(max_age: float = 10.0) -> list[tuple[str, str]]:
    """parse_mounts of this computer's mount table (macOS, Linux; [] on Windows, where
    \\\\fileserver.dccn.nl paths need no mount, or if the table cannot be read). Read at
    most every `max_age` seconds."""
    global _mount_cache
    import subprocess
    import time
    now = time.monotonic()
    if _mount_cache is not None and now - _mount_cache[0] < max_age:
        return list(_mount_cache[1])
    try:
        if sys.platform == "darwin":
            text = subprocess.run(["/sbin/mount"], capture_output=True, text=True, timeout=10).stdout
        elif sys.platform.startswith("linux"):
            text = Path("/proc/mounts").read_text(encoding="utf-8", errors="replace")
        else:
            text = ""
    except (OSError, subprocess.SubprocessError):
        text = ""
    shares = parse_mounts(text)
    _mount_cache = (now, shares)
    return list(shares)


def home_share(shares: list[tuple[str, str]], user: str = "") -> tuple[str, str] | None:
    """The mounted cluster home among `shares`: a share of /home/<group>/<user> (the one of
    `user` when given). A mount of all of /home does not count: it does not say which
    folder is the user's."""
    homes = [(lp, rp) for lp, rp in shares
             if len(PurePosixPath(rp).parts) == 4 and PurePosixPath(rp).parts[1] == "home"]
    if user:
        homes = [h for h in homes if PurePosixPath(h[1]).name == user]
    return homes[0] if homes else None


def host_user(host: str) -> str:
    """The user name in 'user@host' ('' for a bare host or an ssh-config alias)."""
    return host.split("@", 1)[0] if "@" in host else ""


def home_command(remote: RemoteHost) -> list[str]:
    """argv printing the cluster account's home folder."""
    return remote.ssh('printf "PRESTUS_HOME=%s\\n" "$HOME"')


def parse_home(text: str) -> str | None:
    m = re.search(r"^PRESTUS_HOME=(/\S.*)$", text, re.M)
    return m.group(1).strip() if m else None


def cluster_home(remote: RemoteHost, runner=None, timeout: float = 30) -> tuple[str | None, str]:
    """(the account's home folder on the host, or None; the error text). One ssh call;
    runner(argv) -> (code, output) as for run_host_check."""
    if runner is None:
        import subprocess

        def runner(a):
            try:
                r = subprocess.run(a, capture_output=True, text=True, timeout=timeout)
            except (OSError, subprocess.TimeoutExpired) as e:
                return 255, str(e)
            return r.returncode, (r.stdout or "") + (r.stderr or "")
    code, out = runner(home_command(remote))
    home = parse_home(out)
    return home, "" if home else (out.strip().splitlines() or [f"ssh exit {code}"])[-1]


def home_share_url(host: str, home: str) -> str:
    """smb:// address of a cluster home on the Donders file server (Finder: Connect to Server)."""
    from urllib.parse import quote
    user = host_user(host)
    return f"smb://{user + '@' if user else ''}{DCCN_FILESERVER}{quote(home)}"


def _override_value(v) -> str:
    """A MATLAB literal; a list of strings becomes a cell (as load_parameters reads YAML)."""
    if isinstance(v, (list, tuple)) and any(isinstance(x, str) for x in v):
        return "{" + ", ".join(launcher.matlab_value(x) for x in v) + "}"
    return launcher.matlab_value(v)


def _overrides_cell(overrides: list[tuple[str, object]]) -> str:
    return "{" + "; ".join(f"{launcher._q(k)}, {_override_value(v)}" for k, v in overrides) + "}"


def submit_command(remote: RemoteHost, study: Path, prestus_root: Path,
                   overrides: list[tuple[str, object]] | None = None, extra: str = "",
                   options=None, sequential_overrides: dict | None = None) -> list[str]:
    """ssh argv that loads the study config on the host and submits it with PRESTUS.

    Keeps the config's platform and hpc.* settings ('auto' detects the host's scheduler);
    overrides (from path_overrides) replace config values after merging, before
    load_parameters checks the paths. extra: MATLAB statements run on ``parameters``
    before submitting (e.g. launcher.PLACEMENT_ONLY). options (launcher.PipelineOptions)
    are passed to prestus_pipeline_start; each sequential config is loaded from its folder on
    the host with its own path overrides (sequential_overrides: resolved path -> overrides).
    """
    study = Path(study).resolve()
    rdir = PurePosixPath(remote.to_remote(study.parent))
    rroot = remote.remote_root(prestus_root)
    cell = f", {_overrides_cell(overrides)}" if overrides else ""
    seq_over = sequential_overrides or {}

    def load_remote(p: Path) -> str:
        ov = seq_over.get(str(p))
        c = f", {_overrides_cell(ov)}" if ov else ""
        return (f"load_parameters({launcher._q(p.name)}, "
                f"{launcher._q(str(PurePosixPath(remote.to_remote(p.parent))))}{c})")

    opts = launcher.options_lines(options, local=False, load_expr=load_remote)
    start = "prestus_pipeline_start(parameters, options)" if opts else "prestus_pipeline_start(parameters)"
    body = (f"addpath(genpath(fullfile({launcher._q(rroot)}, 'functions'))); "
            f"parameters = load_parameters({launcher._q(study.name)}, {launcher._q(str(rdir))}{cell}); "
            f"{extra + ' ' if extra else ''}{' '.join(opts) + ' ' if opts else ''}{start}")
    # the script goes into the study folder, which the host sees as rdir (path_map)
    name = launcher.batch_script(body, study.parent)
    return remote.ssh(f"cd {shlex.quote(str(rdir))} && {remote.matlab} -sd {shlex.quote(str(rdir))} -batch {name}")


def probe_command(remote: RemoteHost, prestus_root: Path) -> list[str]:
    """ssh argv that reports the scheduler, MATLAB and PRESTUS root on the host."""
    rroot = remote.remote_root(prestus_root)
    script = ("echo host: $(hostname); "
              "echo sbatch: $(command -v sbatch || echo -); "
              "echo qsub: $(command -v qsub || echo -); "
              f"echo matlab: $(command -v {shlex.quote(remote.matlab)} || echo -); "
              f"test -d {shlex.quote(rroot + '/functions')} "
              f"&& echo prestus: {shlex.quote(rroot)} || echo prestus: - {shlex.quote(rroot)}")
    return remote.ssh(script)


# Lists the SimNIBS installs on the host, as simnibs.find_installs does locally: charm on
# PATH, conda environments, ~/SimNIBS*, /opt/simnibs*, and the bin folders of the
# 'simnibs' environment modules (module show). Per install one 'simnibs' line
# (bin, version, package, pydeface 0/1, module, python, library folder) and its charm.ini as 'ini' lines,
# normalised like simnibs.normalised_settings. Runs nothing from SimNIBS.
SIMNIBS_SCAN = r'''
cands=""; mods=""
add() { cands="$cands
$1"; }
c=$(command -v charm 2>/dev/null) && add "$(dirname "$c")"
for d in "$HOME"/.conda/envs/*/bin "$HOME"/miniconda3/envs/*/bin "$HOME"/anaconda3/envs/*/bin \
         "$HOME"/miniforge3/envs/*/bin "$HOME"/mambaforge/envs/*/bin "$HOME"/SimNIBS*/bin \
         /opt/SimNIBS*/bin /opt/simnibs*/bin /opt/simnibs/*/bin /opt/simnibs/*/*/bin /usr/local/SimNIBS*/bin; do
  add "$d"
done
if [ -f "$HOME/.conda/environments.txt" ]; then
  while IFS= read -r e; do [ -n "$e" ] && add "$e/bin"; done < "$HOME/.conda/environments.txt"
fi
if type module >/dev/null 2>&1; then
  for m in $(module -t avail simnibs 2>&1 | grep -i '^simnibs' | sed 's/(default)//'); do
    for p in $(module show "$m" 2>&1 | grep -E '(^|[^A-Z_])PATH([^A-Z_]|$)' | grep -oE '/[^ "),:;]+'); do
      add "$p"; mods="$mods
$p	$m"
    done
  done
fi
seen="|"
echo "$cands" | while IFS= read -r b; do
  [ -n "$b" ] && [ -f "$b/charm" ] || continue
  r=$(cd "$b" 2>/dev/null && pwd -P) || continue
  case "$seen" in *"|$r|"*) continue;; esac
  seen="$seen$r|"
  pkg=$(grep -o "[^\"' ]*site-packages/simnibs/cli/charm.py" "$b/charm" 2>/dev/null | head -n 1)
  pkg=${pkg%/cli/charm.py}
  if [ -z "$pkg" ] || [ ! -d "$pkg" ]; then
    pkg=""
    for p in "$b"/../lib/python3*/site-packages/simnibs "$b"/../simnibs_env/lib/python3*/site-packages/simnibs \
             "$r"/../lib/python3*/site-packages/simnibs; do
      if [ -d "$p" ]; then pkg=$(cd "$p" && pwd -P); break; fi
    done
  fi
  ver=""
  if [ -n "$pkg" ]; then
    di=$(ls -d "$pkg"/../simnibs-*.dist-info 2>/dev/null | head -n 1)
    [ -n "$di" ] && ver=$(basename "$di" | sed -e 's/^simnibs-//' -e 's/\.dist-info$//')
    if [ -z "$ver" ] && [ -f "$pkg/_version.py" ]; then
      ver=$(sed -n "s/^__version__ *= *['\"]\([^'\"]*\)['\"].*/\1/p" "$pkg/_version.py" | head -n 1)
    fi
  fi
  pyd=0; [ -f "$b/pydeface" ] && pyd=1
  mod=$(echo "$mods" | awk -F'\t' -v p="$b" '$1==p {print $2; exit}')
  py=""; l1=$(head -n 1 "$b/charm" 2>/dev/null)
  case "$l1" in *'/env '*) ;; '#!'*python*) py=${l1#??}; py=${py# }; py=${py%% *};; esac
  [ -n "$py" ] && [ ! -f "$py" ] && py=""
  if [ -z "$py" ]; then
    py=$(grep -o '"[^"]*python[^"]*" -E' "$b/charm" 2>/dev/null | head -n 1 | sed -e 's/^"//' -e 's/" -E$//')
    [ -n "$py" ] && [ ! -f "$py" ] && py=""
  fi
  [ -z "$py" ] && [ -f "$b/python" ] && py="$b/python"
  ld=""; [ -n "$pkg" ] && [ -d "$pkg/external/lib/linux" ] && ld="$pkg/external/lib/linux"
  printf 'simnibs\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$b" "$ver" "$pkg" "$pyd" "$mod" "$py" "$ld"
  if [ -n "$pkg" ] && [ -f "$pkg/charm.ini" ]; then
    sed 's/#.*//' "$pkg/charm.ini" | tr -s ' \t' '  ' | sed -e 's/^ //' -e 's/ $//' -e 's/ *= */=/g' \
      | grep -v '^$' | while IFS= read -r l; do printf 'ini\t%s\t%s\n' "$b" "$l"; done
  fi
done
echo simnibs-scan-done
'''


def simnibs_scan_command(remote: RemoteHost) -> list[str]:
    """ssh argv that lists the SimNIBS installs on the host (parse_simnibs_scan)."""
    return remote.ssh(SIMNIBS_SCAN)


def parse_simnibs_scan(text: str, host: str):
    """Output of simnibs_scan_command -> [simnibs.Install] on host, or None when the scan
    did not finish (no connection, failed setup commands)."""
    from pathlib import PurePosixPath
    from .simnibs import Install
    if "simnibs-scan-done" not in text:
        return None
    rows: dict[str, dict] = {}
    ini: dict[str, list[str]] = {}
    for line in text.splitlines():
        parts = line.split("\t")
        if parts[0] == "simnibs" and len(parts) >= 5:
            rows[parts[1]] = {"version": parts[2] or None, "package": parts[3],
                              "pydeface": parts[4] == "1", "module": parts[5] if len(parts) > 5 else "",
                              "python": parts[6] if len(parts) > 6 else "",
                              "ld": parts[7] if len(parts) > 7 else ""}
        elif parts[0] == "ini" and len(parts) >= 3:
            ini.setdefault(parts[1], []).append("\t".join(parts[2:]))
    return [Install(PurePosixPath(b), r["version"], PurePosixPath(r["package"]) if r["package"] else None,
                    host=host, module=r["module"], pydeface=r["pydeface"],
                    settings_lines=tuple(ini[b]) if b in ini else None,
                    python=r["python"], ld_library_path=r["ld"])
            for b, r in rows.items()]


def cat_command(remote: RemoteHost, path: str) -> list[str]:
    """ssh argv that prints a file on the host (e.g. a cluster install's charm.ini)."""
    return remote.ssh(f"cat {shlex.quote(path)}")


def host_from_session(session) -> RemoteHost | None:
    """The SSH host runs are submitted to (Run tab, saved in the session), or None."""
    if not session.get("remote_enabled", False) or not str(session.get("remote_host", "") or "").strip():
        return None
    return RemoteHost(host=str(session.get("remote_host")).strip(),
                      path_map=session_path_map(session),
                      setup=str(session.get("remote_setup", "") or ""),
                      matlab=str(session.get("remote_matlab", "") or "matlab"),
                      prestus_root=str(session.get("remote_prestus_root", "") or ""))


def parse_probe(text: str) -> dict[str, str]:
    """'key: value' lines from probe_command -> {key: value}; '-' means not found."""
    out: dict[str, str] = {}
    for line in text.splitlines():
        key, sep, value = line.partition(":")
        if sep and key.strip() in {"host", "sbatch", "qsub", "matlab", "prestus"}:
            out[key.strip()] = value.strip()
    return out


def scheduler_from_log(text: str) -> str | None:
    """'slurm'/'qsub' as prestus_pipeline_start reported it ('➤ auto-detected: SLURM')."""
    for line in text.splitlines():
        if "auto-detected:" in line or "deploying:" in line:
            word = line.rsplit(":", 1)[-1].strip().lower()
            if word in ("slurm", "qsub"):
                return word
    return None

