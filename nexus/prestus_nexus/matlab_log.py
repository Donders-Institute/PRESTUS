"""Collapse MATLAB's start-up path warnings in the Run tab's log.

MATLAB warns once per folder of the saved path (pathdef.m) that does not exist, before any
code of ours runs, so the warning cannot be switched off from the launcher. A stale path can
print hundreds of them. The log shows one line in their place; `hidden` keeps the lines for
Save log. MATLAB prints them in two forms (-batch output):

    [Warning: Name is nonexistent or not a directory: /some/folder]
    [Warning: Name is nonexistent or not a directory:
    /some/folder]

(with a backspace after '[' and after ']', which the matching ignores),

each sometimes followed by a stack line ``[> In path (line 109)]``.
"""

from __future__ import annotations

import ntpath
import posixpath
import re

HEAD = "Name is nonexistent or not a directory:"


def _warning_start(line: str) -> str | None:
    """The text after HEAD when `line` opens a path warning, else None."""
    s = line.strip()
    for prefix in ("[Warning: ", "Warning: "):
        if s.startswith(prefix + HEAD):
            return s[len(prefix) + len(HEAD):].strip()
    return None


def _folder(text: str) -> str:
    return text.strip().rstrip("]").strip()


class PathWarningFilter:
    """Feed output chunks in order; get the text to show. Call flush() at the end."""

    def __init__(self) -> None:
        self.folders: list[str] = []      # folders of the current run of warnings
        self.total = 0                    # warnings hidden over the whole output
        self.hidden: list[str] = []       # their lines as printed
        self._tail = ""                   # incomplete last line (shown once complete)
        self._open = False                # a two-line warning waits for its folder line

    def feed(self, text: str) -> str:
        text = self._tail + text
        self._tail = ""
        lines = text.split("\n")
        self._tail = lines.pop()          # an incomplete last line waits for its newline
        out: list[str] = []
        for line in lines:
            out.extend(self._line(line))
        return "\n".join(out)

    def _line(self, line: str) -> list[str]:
        bare = line.replace("\b", "").rstrip("\r")   # MATLAB wraps warnings in backspaces: [\bWarning: …]\b
        if self._open:                    # the folder line of a two-line warning
            self._open = False
            self.folders.append(_folder(bare))
            self.hidden.append(bare)
            return []
        rest = _warning_start(bare)
        if rest is not None:
            self.hidden.append(bare)
            if rest:
                self.folders.append(_folder(rest))
            else:
                self._open = True
            self.total += 1
            return []
        if self.folders and bare.strip().startswith(("[> In ", "> In ")):
            self.hidden.append(bare)
            return []                     # its stack line
        if self.folders and not bare.strip():
            return []                     # blank lines inside the run
        return self._summary() + [line]

    def _summary(self) -> list[str]:
        if not self.folders:
            return []
        n, folders = len(self.folders), self.folders
        self.folders = []
        # the folders are MATLAB's, so take their path style, not this computer's
        windows = any("\\" in f or re.match(r"[A-Za-z]:", f) for f in folders)
        path = ntpath if windows else posixpath
        try:
            common = path.commonpath(folders)
        except ValueError:                # different drives, or relative and absolute mixed
            common = ""
        at_root = common == path.dirname(common)
        where = f"under {common}" if common and not at_root and n > 1 else f"e.g. {folders[0]}"
        return [f"MATLAB's saved path lists {n} folder{'s' if n != 1 else ''} that do not exist ({where}). "
                f"Harmless; hidden here, kept by Save log. To remove them, see Troubleshooting "
                f"(MATLAB path warnings)."]

    def flush(self) -> str:
        tail, self._tail = self._tail, ""
        out: list[str] = []
        if tail:
            out.extend(self._line(tail))
        if self._open:                    # a warning cut off before its folder
            self._open = False
            self.folders.append("?")
        out.extend(self._summary())
        return "\n".join(out)
