"""Checking for a new PRESTUS release and moving the checkout to it.

PRESTUS is installed as a git clone, so a release is a tag (``v0.7.0``) and updating means
moving the clone to that tag. The update never discards work:

* changed tracked files stop it (nothing is stashed or overwritten);
* on a branch it only fast-forwards (the release must contain every local commit);
* a clone that sits on a tag (detached HEAD) is switched to the new tag.

Two channels (``channel``):

* ``release`` (default): release tags ``vX.Y.Z``; with ``prereleases`` also release
  candidates ``vX.Y.Z-rcN``, which sort below their release (version_key). A clone on a
  branch that the release does not fast-forward (a development version) moves to the
  release only when asked (``switch``): HEAD is detached at the tag and the branch stays as
  it was, so nothing is lost and choosing the development channel returns to it.
* ``development``: the remote's ``development`` branch (DEV_BRANCH), followed on a local
  branch of the same name: fast-forwarded when HEAD is on it; otherwise HEAD moves to it
  (created at the remote's commit if missing). Local commits on that branch that the
  remote lacks stop the update; the branch or tag HEAD left keeps its commits.

No Qt and no other module of this package: only the standard library. It therefore runs

* from the Nexus (*Help ▸ Check for updates…*, ``ui/update_dialog.py``),
* headless as ``prestus-nexus --update [--check] [--to v0.7.1]``, and
* as a plain script, ``python3 nexus/prestus_nexus/update.py --check``, where no Nexus
  environment exists (e.g. on a compute cluster).

Nothing contacts the network unless one of these is asked for.
"""

from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

REPO_URL = "https://github.com/Donders-Institute/PRESTUS.git"
_RELEASE = re.compile(r"^v(\d+)\.(\d+)\.(\d+)$")
_VERSION = re.compile(r"^v(\d+)\.(\d+)\.(\d+)(?:-rc(\d+))?$")    # a release or a release candidate
DEV_BRANCH = "development"
CHANNELS = ("release", "development")
DEV_WARNING = ("Development versions are the newest state of PRESTUS. They are not tested "
               "like releases and can change or break from one update to the next.")
# the files that define the Nexus environment: a change means the installer must run again
ENV_FILES = ("nexus/environment.yml", "nexus/pyproject.toml")
# exit codes of the command line
EXIT_OK, EXIT_FAILED, EXIT_AVAILABLE = 0, 1, 10

RUNNING_JOBS_NOTE = ("Simulations that are still running or waiting in a queue would switch "
                     "to the new version part-way through. Wait until they have finished.")
DOC_HINT = "See 'Updating PRESTUS' in the Nexus documentation (doc/doc_nexus.md)."


def _names(files: list[str], limit: int = 5) -> str:
    return ", ".join(files[:limit]) + (f", and {len(files) - limit} more" if len(files) > limit else "")


def edited_files_text(files: list[str]) -> str:
    """Why edited PRESTUS files stop an update, and what to do, without git terms."""
    n = len(files)
    return (f"{n} PRESTUS file{' was' if n == 1 else 's were'} edited in this folder "
            f"({_names(files)}). An update would overwrite {'it' if n == 1 else 'them'}, so "
            "PRESTUS is not updated while the edits are there. Copy your edits somewhere else "
            "if you need them, then restore the original files and check again.")


def release_key(tag: str) -> tuple[int, int, int] | None:
    """(major, minor, patch) of a release tag ``vX.Y.Z``; None for anything else."""
    m = _RELEASE.match(tag.strip())
    return tuple(int(x) for x in m.groups()) if m else None


def version_key(tag: str) -> tuple[int, int, int, int, int] | None:
    """Sort key of a release or release-candidate tag: v0.7.0-rc1 < v0.7.0-rc2 < v0.7.0 <
    v0.7.1-rc1; None for anything else."""
    m = _VERSION.match(tag.strip())
    if not m:
        return None
    major, minor, patch, rc = m.groups()
    return int(major), int(minor), int(patch), 0 if rc else 1, int(rc or 0)


def is_prerelease(tag: str) -> bool:
    return version_key(tag) is not None and release_key(tag) is None


def run_git(root: Path | None, *args: str, timeout: float = 600) -> tuple[int, str]:
    """Run git (in `root`); returns (exit code, output). 127: git is not installed.
    git never asks for a password here (it fails instead), so a headless call cannot hang."""
    cmd = ["git"] + (["-C", str(root)] if root is not None else []) + list(args)
    env = dict(os.environ, GIT_TERMINAL_PROMPT="0", LC_ALL="C")
    kwargs = {"creationflags": getattr(subprocess, "CREATE_NO_WINDOW", 0)} if os.name == "nt" else {}
    try:
        out = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                             encoding="utf-8", errors="replace", timeout=timeout, env=env,
                             stdin=subprocess.DEVNULL, check=False, **kwargs)
    except FileNotFoundError:
        return 127, "git was not found"
    except subprocess.TimeoutExpired:
        return 124, f"git {args[0]} did not finish within {timeout:.0f} s"
    return out.returncode, out.stdout.strip()


def is_clone(root: Path) -> bool:
    """True when `root` is the top folder of a git clone (not a downloaded archive, and not
    a folder that merely sits inside some other repository)."""
    rc, top = run_git(root, "rev-parse", "--show-toplevel")
    if rc != 0 or not top:
        return False
    try:
        return os.path.samefile(top, root)
    except OSError:
        return False


def _remote_error(rc: int, remote: str, out: str, what: str) -> RuntimeError:
    if rc == 127:
        return RuntimeError("The program git was not found on this computer. PRESTUS "
                            "updates need it: install git (https://git-scm.com), then "
                            "check again.")
    return RuntimeError(f"The list of {what} could not be read. Check the internet "
                        f"connection and try again.\nTechnical details: {remote}: {out}")


def remote_releases(remote: str = REPO_URL, root: Path | None = None,
                    prereleases: bool = False) -> dict[str, str]:
    """{release tag: commit hash} of `remote` (with `prereleases`, also the release
    candidates vX.Y.Z-rcN). Raises RuntimeError when it cannot be read."""
    rc, out = run_git(root, "ls-remote", "--tags", remote, "v*", timeout=120)
    if rc != 0:
        raise _remote_error(rc, remote, out, "releases")
    tags: dict[str, str] = {}
    for line in out.splitlines():
        sha, _, ref = line.partition("\t")
        name = ref.removeprefix("refs/tags/")
        peeled = name.endswith("^{}")          # an annotated tag: this line names its commit
        name = name.removesuffix("^{}")
        wanted = release_key(name) or (prereleases and version_key(name))
        if wanted and (peeled or name not in tags):
            tags[name] = sha.strip()
    return tags


def remote_development(remote: str = REPO_URL, root: Path | None = None) -> str:
    """The commit at the tip of the remote's development branch. Raises RuntimeError when
    it cannot be read or does not exist."""
    rc, out = run_git(root, "ls-remote", "--heads", remote, DEV_BRANCH, timeout=120)
    if rc != 0:
        raise _remote_error(rc, remote, out, "development versions")
    for line in out.splitlines():
        sha, _, ref = line.partition("\t")
        if ref.strip() == f"refs/heads/{DEV_BRANCH}":
            return sha.strip()
    raise RuntimeError(f"No development version was found at {remote}.")


def latest_release(tags: dict[str, str]) -> str | None:
    return max(tags, key=version_key) if tags else None


@dataclass
class Status:
    """Where the checkout stands relative to the channel's newest version."""
    root: Path
    clone: bool = False
    version: str = ""               # the VERSION file
    head: str = ""                  # short commit hash
    branch: str | None = None       # None: detached HEAD (e.g. on a release tag)
    changed: list[str] = field(default_factory=list)   # changed tracked files
    latest: str | None = None       # release channel: the latest release tag of the remote
    relation: str = "unknown"       # current | behind | ahead | diverged | unknown
    error: str = ""
    channel: str = "release"        # release | development
    prereleases: bool = False       # release channel: release candidates count
    target_commit: str = ""         # the commit the channel points at

    @property
    def development(self) -> bool:
        return self.channel == "development"

    @property
    def target_name(self) -> str:
        """What an update moves to, in words."""
        if self.development:
            return "the latest development version"
        if self.latest and is_prerelease(self.latest):
            return f"{self.latest} (release candidate)"
        return self.latest or "the new release"

    @property
    def update_available(self) -> bool:
        return self.relation == "behind"

    @property
    def can_update(self) -> bool:
        """A newer version exists and nothing stands in the way of installing it."""
        return self.update_available and not self.changed

    @property
    def can_switch(self) -> bool:
        """Release channel on a development version (a branch the release does not simply
        extend): moving to the release is possible, when asked (apply(switch=True))."""
        return (not self.development and self.branch is not None and self.latest is not None
                and self.relation in ("ahead", "diverged") and not self.changed and not self.error)

    def headline(self) -> str:
        """The outcome in one short sentence."""
        if self.error:
            return "The check could not be completed"
        if self.development:
            if self.update_available and self.changed:
                return "A newer development version is available, but edited files block the update"
            return {"behind": "A newer development version is available",
                    "current": "You have the latest development version",
                    "ahead": "You have changes newer than the latest development version",
                    "diverged": "This PRESTUS folder cannot be updated automatically",
                    }.get(self.relation, "The check could not be completed")
        if self.update_available and self.changed:
            return f"{self.target_name} is available, but edited files block the update"
        return {"behind": f"{self.target_name} is available",
                "current": "You have the latest release",
                "ahead": "You have a development version, newer than the latest release",
                "diverged": "This PRESTUS folder cannot be updated automatically",
                }.get(self.relation, "The check could not be completed")

    def lines(self) -> list[str]:
        """What was found and what to do, in plain sentences (command line and dialog)."""
        out = [f"PRESTUS folder: {self.root}",
               f"Installed version: {self.version or 'unknown'}"]
        if self.development and self.target_commit:
            out.append(f"Latest development version: {self.target_commit[:8]}")
        elif self.latest:
            out.append(f"Latest release: {self.target_name}")
        if self.error:
            return out + [self.error]
        if self.development:
            out.append({
                "current": "Nothing to update.",
                "ahead": "This folder holds changes of its own on top of the latest development "
                         "version. Nothing to update.",
                "behind": ("A newer development version than the installed one exists. "
                           if self.branch == DEV_BRANCH else
                           "This folder holds a release. Updating moves it to the latest "
                           "development version. ") + DEV_WARNING,
                "diverged": "This folder holds changes of its own that are not part of the latest "
                            "development version. Updating could lose them, so nothing is "
                            "changed. Ask whoever maintains this PRESTUS folder. " + DOC_HINT,
            }.get(self.relation, "The installed version could not be compared with the "
                                 "development version."))
        else:
            out.append({
                "current": "Nothing to update.",
                "ahead": f"This folder holds a development version that already includes "
                         f"{self.latest}. Nothing to update.",
                "behind": "A newer release than the installed version exists.",
                "diverged": f"This folder holds a version with changes of its own that are not "
                            f"part of {self.latest} (a development version, or changes someone "
                            "saved here). Updating could lose them, so nothing is changed "
                            "unless you switch. Ask whoever maintains this PRESTUS folder. " + DOC_HINT,
            }.get(self.relation, "The installed version could not be compared with the release."))
            if self.can_switch:
                out.append(f"To use {self.target_name} instead, switch to it. The version in "
                           "this folder is kept"
                           + (": choose Development versions to return to it." if self.branch == DEV_BRANCH
                              else ", and whoever maintains this folder can return to it."))
        if self.changed and self.relation in ("behind", "diverged", "ahead"):
            out.append(edited_files_text(self.changed))
        return out

    def technical(self) -> str:
        """The git state, for whoever maintains the folder ('' for a folder without git)."""
        if not self.head:
            return ""
        where = f"branch {self.branch}" if self.branch else "detached HEAD"
        return (f"git: commit {self.head}, {where}"
                + (f", {len(self.changed)} tracked file(s) modified" if self.changed else ""))


def read_version(root: Path) -> str:
    v = Path(root) / "VERSION"
    try:
        return v.read_text(encoding="utf-8").strip()
    except OSError:
        return ""


def changed_files(root: Path) -> list[str]:
    """Tracked files with uncommitted changes (untracked files and submodule states do not
    count: git itself refuses when an update would overwrite one)."""
    rc, out = run_git(root, "status", "--porcelain", "--untracked-files=no",
                      "--ignore-submodules=all")
    # 'XY path' per line; run_git strips the output, so the first line may have lost a
    # leading blank of its two status letters: split instead of cutting at a fixed column
    return [line.split(None, 1)[1] for line in out.splitlines()
            if len(line.split(None, 1)) == 2] if rc == 0 else []


def _is_ancestor(root: Path, a: str, b: str) -> bool:
    return run_git(root, "merge-base", "--is-ancestor", a, b)[0] == 0


def _relation(root: Path, commit: str, start: str = "HEAD") -> str:
    """How `start` relates to `commit`. A commit this clone does not have yet is ahead of
    it for all we know: 'behind' (the update fetches it and then checks again)."""
    if run_git(root, "cat-file", "-e", f"{commit}^{{commit}}")[0] != 0:
        return "behind"
    rc, head = run_git(root, "rev-parse", start)
    if rc != 0:
        return "unknown"
    if head == commit:
        return "current"
    if _is_ancestor(root, commit, start):
        return "ahead"
    if _is_ancestor(root, start, commit):
        return "behind"
    return "diverged"


def _local_dev(root: Path) -> str | None:
    rc, sha = run_git(root, "rev-parse", "--verify", "--quiet", f"refs/heads/{DEV_BRANCH}")
    return sha if rc == 0 and sha else None


def _dev_relation(root: Path, branch: str | None, commit: str) -> str:
    """Development channel: on the development branch, as _relation; elsewhere (a release,
    another branch) moving there is an update unless the local development branch holds
    commits the remote lacks ('diverged')."""
    if branch == DEV_BRANCH:
        return _relation(root, commit)
    if run_git(root, "rev-parse", "HEAD")[1] == commit:
        return "current"
    local = _local_dev(root)
    if local is None:
        return "behind"
    rel = _relation(root, commit, local)
    return "behind" if rel in ("behind", "current") else "diverged"


def check(root: Path, remote: str = REPO_URL, channel: str = "release",
          prereleases: bool = False) -> Status:
    """Compare the checkout with the channel's newest version of `remote` (reads the
    remote's list; changes nothing)."""
    root = Path(root)
    st = Status(root=root, version=read_version(root), channel=channel, prereleases=prereleases)
    st.clone = is_clone(root)
    if st.clone:
        st.head = run_git(root, "rev-parse", "--short", "HEAD")[1]
        rc, branch = run_git(root, "symbolic-ref", "--quiet", "--short", "HEAD")
        st.branch = branch if rc == 0 and branch else None
        st.changed = changed_files(root)
    if st.development:
        try:
            st.target_commit = remote_development(remote, root if st.clone else None)
        except RuntimeError as err:
            st.error = str(err)
            return st
        if not st.clone:
            st.error = not_installed_with_git(remote, "the development version")
        else:
            st.relation = _dev_relation(root, st.branch, st.target_commit)
        return st
    try:
        tags = remote_releases(remote, root if st.clone else None, prereleases)
    except RuntimeError as err:
        st.error = str(err)
        return st
    st.latest = latest_release(tags)
    if st.latest is None:
        st.error = f"No release was found at {remote}."
    elif not st.clone:
        st.error = not_installed_with_git(remote, st.latest)
    else:
        st.target_commit = tags[st.latest]
        st.relation = _relation(root, tags[st.latest])
    return st


def current_branch(root: Path) -> str | None:
    """The checked-out branch (None: detached HEAD, or not a git clone)."""
    rc, branch = run_git(root, "symbolic-ref", "--quiet", "--short", "HEAD", timeout=30)
    return branch if rc == 0 and branch else None


def default_channel(root: Path) -> str:
    """'development' for a folder that follows the development branch, else 'release'."""
    return "development" if current_branch(root) == DEV_BRANCH else "release"


def not_installed_with_git(remote: str, latest: str | None = None) -> str:
    return ("This PRESTUS folder was downloaded as an archive (not installed with git), so "
            f"it cannot be updated in place. Download {latest or 'the new release'} from "
            f"{remote.removesuffix('.git')}/releases and use that folder instead. " + DOC_HINT)


@dataclass
class Result:
    ok: bool
    changed: bool = False           # the checkout moved
    target: str = ""
    old: str = ""                   # commit before (short)
    new: str = ""                   # commit after (short)
    env_changed: bool = False       # the Nexus environment files differ: run the installer
    messages: list[str] = field(default_factory=list)


def _installed_submodules(root: Path) -> list[str]:
    """Paths of the submodules that are checked out (those not installed stay that way;
    prestus_setup fetches missing required ones)."""
    rc, out = run_git(root, "submodule", "status")
    paths = []
    for line in out.splitlines() if rc == 0 else []:
        m = re.match(r"^\s*([+U-]?)[0-9a-f]+\s+(\S+)", line)   # '-': not checked out
        if m and m.group(1) != "-":
            paths.append(m.group(2))
    return paths


def _finish(root: Path, res: Result, old: str, new: str, now_on: str, log,
            notes: list[str] = ()) -> Result:
    """After the checkout moved: installed submodules follow, the environment check, and
    what to do now."""
    res.changed = True
    subs = _installed_submodules(root)
    if subs:
        log("Updating the bundled toolboxes: " + ", ".join(Path(p).name for p in subs))
        rc, out = run_git(root, "submodule", "update", "--init", "--", *subs)
        if rc != 0:
            res.messages.append("PRESTUS was updated, but its bundled toolboxes (such as "
                                "k-Wave) were not. Run prestus_setup in MATLAB to finish.\n"
                                f"Technical details: {out}")
    res.env_changed = run_git(root, "diff", "--quiet", old, new, "--", *ENV_FILES)[0] == 1
    res.ok = True
    res.messages[0:0] = [now_on, *notes]
    steps = ["Close the Nexus and MATLAB and start them again, so they use the new version."]
    if res.env_changed:
        steps.append("Before starting the Nexus, run its installer once more: nexus/install.sh "
                     "(Windows: nexus\\install.bat). The new version needs other packages.")
    steps.append("Studies with their own copy of config_default.yaml keep their old default "
                 "settings. To move one to the new defaults, open it and choose "
                 "Tools ▸ Update project defaults…")
    res.messages.append("What to do now:")
    res.messages += [f"  {i}. {step}" for i, step in enumerate(steps, 1)]
    res.messages.append(f"Technical details: commit {res.new}, before {res.old}.")
    for msg in res.messages:
        log(msg)
    return res


def apply(root: Path, target: str | None = None, remote: str = REPO_URL,
          log: Callable[[str], None] = lambda _msg: None, channel: str = "release",
          prereleases: bool = False, switch: bool = False) -> Result:
    """Move the checkout to release `target` (default: the latest; with `prereleases`,
    release candidates count), or with channel 'development' to the remote's development
    branch. `switch`: a development version moves to the release too (the module text).
    `log` receives one line per step."""
    root = Path(root)
    res = Result(ok=False, target=target or "")

    def stop(msg: str) -> Result:
        res.messages.append(msg)
        log(msg)
        return res

    if not is_clone(root):
        return stop(not_installed_with_git(remote))
    changed = changed_files(root)
    if changed:
        return stop(edited_files_text(changed) + " Nothing was changed.")
    if channel == "development":
        return _apply_development(root, remote, res, stop, log)
    try:
        tags = remote_releases(remote, root, prereleases)
    except RuntimeError as err:
        return stop(str(err))
    target = target or latest_release(tags) or ""
    res.target = target
    if target not in tags:
        known = ", ".join(sorted(tags, key=version_key)[-5:]) or "none"
        return stop(f"'{target}' is not a PRESTUS release. The latest releases are: {known}.")

    log(f"Downloading {target}")
    rc, out = run_git(root, "fetch", "--no-tags", remote, f"refs/tags/{target}:refs/tags/{target}")
    if rc != 0:
        return stop(f"{target} could not be downloaded. Check the internet connection and "
                    f"try again; nothing was changed.\nTechnical details: {out}")
    old = run_git(root, "rev-parse", "HEAD")[1]
    new = run_git(root, "rev-parse", f"refs/tags/{target}^{{commit}}")[1]
    res.old, res.new = old[:8], new[:8]
    branch = current_branch(root)

    if old == new and branch is None:
        res.ok = True
        return stop(f"PRESTUS is already {target}. Nothing to do.")
    notes: list[str] = []
    if branch and (switch and (old == new or not _is_ancestor(root, old, new))):
        log(f"Switching to {target}")
        rc, out = run_git(root, "-c", "advice.detachedHead=false", "checkout", "--detach",
                          f"refs/tags/{target}")
        notes.append("The version that was in this folder is kept"
                     + (": choose Development versions to return to it." if branch == DEV_BRANCH
                        else ", and whoever maintains this folder can return to it.")
                     + f"\nTechnical details: branch {branch} is unchanged.")
    elif branch:
        if old == new:
            res.ok = True
            return stop(f"PRESTUS is already {target}. Nothing to do.")
        if _is_ancestor(root, new, old):
            res.ok = True
            return stop(f"This folder holds a development version that already includes "
                        f"{target}. Nothing to do.")
        if not _is_ancestor(root, old, new):
            return stop(f"This folder holds a version with changes of its own that are not "
                        f"part of {target}. Updating could lose them, so nothing was changed. "
                        "Ask whoever maintains this PRESTUS folder. " + DOC_HINT + "\n"
                        f"Technical details: branch {branch} cannot be fast-forwarded; to use "
                        f"the release as it is: git -C \"{root}\" checkout {target}")
        log(f"Installing {target}")
        rc, out = run_git(root, "merge", "--ff-only", f"refs/tags/{target}")
    else:
        log(f"Installing {target}")
        rc, out = run_git(root, "-c", "advice.detachedHead=false", "checkout", "--detach",
                          f"refs/tags/{target}")
    if rc != 0:
        return stop(f"{target} could not be installed; nothing was changed.\n"
                    f"Technical details: {out}")
    return _finish(root, res, old, new, f"PRESTUS is now on {target}.", log, notes)


def _apply_development(root: Path, remote: str, res: Result, stop, log) -> Result:
    """The development channel of apply()."""
    res.target = DEV_BRANCH
    log("Downloading the latest development version")
    rc, out = run_git(root, "fetch", "--no-tags", remote, f"refs/heads/{DEV_BRANCH}")
    if rc != 0:
        return stop("The latest development version could not be downloaded. Check the "
                    f"internet connection and try again; nothing was changed.\nTechnical details: {out}")
    old = run_git(root, "rev-parse", "HEAD")[1]
    new = run_git(root, "rev-parse", "FETCH_HEAD^{commit}")[1]
    res.old, res.new = old[:8], new[:8]
    branch = current_branch(root)
    own_changes = ("This folder holds changes of its own that are not part of the latest "
                   "development version. Updating could lose them, so nothing was changed. "
                   "Ask whoever maintains this PRESTUS folder. " + DOC_HINT)
    if branch == DEV_BRANCH:
        if old == new:
            res.ok = True
            return stop("PRESTUS already has the latest development version. Nothing to do.")
        if _is_ancestor(root, new, old):
            res.ok = True
            return stop("This folder already includes the latest development version, with "
                        "changes of its own on top. Nothing to do.")
        if not _is_ancestor(root, old, new):
            return stop(own_changes + f"\nTechnical details: branch {DEV_BRANCH} cannot be "
                        f"fast-forwarded to {new[:8]}.")
        log("Installing the latest development version")
        rc, out = run_git(root, "merge", "--ff-only", new)
        notes: list[str] = []
    else:
        local = _local_dev(root)
        if local is not None and not _is_ancestor(root, local, new):
            return stop(own_changes + f"\nTechnical details: the local branch {DEV_BRANCH} has "
                        f"commits that {new[:8]} lacks.")
        log("Installing the latest development version")
        # the local branch is missing or an ancestor of `new`: moving it there loses nothing
        rc, out = run_git(root, "checkout", "-B", DEV_BRANCH, new)
        notes = [f"Technical details: now on branch {DEV_BRANCH}; "
                 + (f"branch {branch} is unchanged." if branch else f"before: {old[:8]}.")]
    if rc != 0:
        return stop("The latest development version could not be installed; nothing was "
                    f"changed.\nTechnical details: {out}")
    if old == new:        # same code, now followed on the development branch
        res.ok = res.changed = True
        res.messages = ["PRESTUS now follows the development versions; the code is unchanged.", *notes]
        for msg in res.messages:
            log(msg)
        return res
    return _finish(root, res, old, new, "PRESTUS now has the latest development version.", log,
                   [DEV_WARNING, *notes])


def default_root() -> Path:
    """The PRESTUS folder this file belongs to (also when the Nexus runs from its local copy)."""
    source = os.environ.get("PRESTUS_NEXUS_SOURCE")
    here = Path(source) if source else Path(__file__).resolve().parent
    return Path(os.environ.get("PRESTUS_ROOT") or here.parents[1])


def main(argv: list[str] | None = None) -> int:
    """``prestus-nexus --update``: exit 0 = done or nothing to do, 1 = failed or refused;
    with --check, 10 = a newer release exists."""
    parser = argparse.ArgumentParser(
        prog="prestus-nexus --update",
        description="Update this PRESTUS folder to the latest release. Nothing is changed "
                    "when PRESTUS files were edited in the folder, or when it holds a version "
                    "with changes of its own. " + RUNNING_JOBS_NOTE)
    parser.add_argument("--check", action="store_true",
                        help="only report the installed and the latest release (exit 10 when "
                             "a newer one exists)")
    parser.add_argument("--to", metavar="TAG", help="release to move to (default: the latest)")
    parser.add_argument("--channel", choices=CHANNELS, default=None,
                        help="'release' (default; 'development' for a folder that already "
                             "follows the development versions) or 'development': the newest, "
                             "untested state of PRESTUS")
    parser.add_argument("--prereleases", action="store_true",
                        help="release channel: count release candidates (vX.Y.Z-rcN) too")
    parser.add_argument("--switch", action="store_true",
                        help="release channel: move a development version to the release too "
                             "(the development version is kept)")
    parser.add_argument("--prestus-root", help="PRESTUS checkout (default: the one this file is in)")
    parser.add_argument("--remote", default=REPO_URL, help=f"repository to read (default: {REPO_URL})")
    args = parser.parse_args(sys.argv[1:] if argv is None else argv)
    # a Windows console with a legacy code page (cp1252) cannot print "▸" or "…"; without
    # this, the report after a finished update raised UnicodeEncodeError and exit 1
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(errors="replace")
        except (AttributeError, ValueError):  # best-effort: a stream without reconfigure (redirected or replaced) keeps its encoding
            pass
    root = Path(args.prestus_root).expanduser() if args.prestus_root else default_root()
    if not (root / "config" / "config_default.yaml").is_file():
        print(f"{root} is not a PRESTUS folder (no config/config_default.yaml).", file=sys.stderr)
        return EXIT_FAILED
    channel = args.channel or default_channel(root)
    flags = (f" --channel {channel}" if channel != "release" else "") + \
            (" --prereleases" if args.prereleases else "")
    if args.check:
        st = check(root, args.remote, channel, args.prereleases)
        print("\n".join([st.headline() + "."] + st.lines() + [t for t in [st.technical()] if t]))
        if st.update_available:
            if st.can_update:
                print(f"To update: prestus-nexus --update{flags}\n" + RUNNING_JOBS_NOTE)
            return EXIT_AVAILABLE
        if st.can_switch:
            print(f"To switch: prestus-nexus --update{flags} --switch\n" + RUNNING_JOBS_NOTE)
        return EXIT_FAILED if st.error else EXIT_OK
    res = apply(root, args.to, args.remote, log=print, channel=channel,
                prereleases=args.prereleases, switch=args.switch)
    return EXIT_OK if res.ok else EXIT_FAILED


if __name__ == "__main__":
    sys.exit(main())
