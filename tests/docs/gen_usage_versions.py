#!/usr/bin/env python3
"""Generate doc/javascripts/usage_versions.js: the build category and code month of every PRESTUS version
string in the usage statistics, for the Usage Statistics page (usage_statistics.js).

    python3 tests/docs/gen_usage_versions.py [--repo PATH ...] [--project PATH:SUBPATH ...] [--from-json FILE ...]

Build categories (semantic-versioning practice: a build between releases is a pre-release of the version
it leads to, not the previous release):
    vX.Y.Z                    the commit of a release tag
    vX.Y.Z + fixes            on main after release vX.Y.Z (patch builds, not yet tagged)
    vX.Y.Z pre-release        before release vX.Y.Z, contained in it (e.g. development builds since tagged)
    vN.N.N development        after the newest release on development (or a branch or fork of it);
                              vN.N.N is the version the development VERSION file names (v0.7.0-dev -> v0.7.0)
    vX.Y.Z + unreleased branch  after an older release, in no release and not on main
    vX.Y.Z, unverified (no git) a plain tag from the VERSION file: release and development builds both
                              sent this, so the commit is unknown
The code month is the commit's committer date (none for unverified strings).

The version string alone can mislead: `git describe` names the newest tag the client's clone knows (a clone
without newer tags reports v0.4.0-761-g... for code after v0.6.1), older clients sent bare hashes (some after
shell error lines: the last line is kept; some the calling project's HEAD instead of PRESTUS's), and the
VERSION file read v0.6.1 on development until 23 Nov 2026. Each string is therefore resolved to a commit:
in this repository, then in each --repo clone, then as a commit of each --project repository whose PRESTUS
submodule pointer (SUBPATH) gives the PRESTUS commit. Strings that do not resolve are left out; the page
then categorises them from the string (usage_statistics.js, releaseOf).

Version strings come from the public usage views (publishable key, as the page) or from backup files
(--from-json, usage_summary/usage_weekly JSON, gzipped or not). Standard library and git only.
Rerun before a docs build when new versions appear; the output is committed. Telemetry analyses can
import categorise() from here, so that they use the same rule as the page.
"""
import argparse
import gzip
import json
import re
import subprocess
import sys
import urllib.request
from datetime import date
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
OUT = REPO / 'doc' / 'javascripts' / 'usage_versions.js'
URL = 'https://lruelxwhkjibezkgipme.supabase.co'
KEY = 'sb_publishable_p18tafIOjIJuGwXb4szLSg_84vF3FL2'          # as in usage_statistics.js
TAG = re.compile(r'v\d+\.\d+\.\d+')
RANK = {'pre-release': 0, 'development': 0.5, '': 1, 'unverified (no git)': 1.5, '+ fixes': 2,
        '+ unreleased branch': 3}


def semver(t):
    return [int(x) for x in t[1:].split('.')]


def category_key(cat):
    """Sort key: by version, then pre-release < development < release < unverified < fixes < branch."""
    m = TAG.match(cat)
    if not m:
        return ([999], 9)
    rest = cat[m.end():].strip(' ,')
    return (semver(m.group(0)), RANK.get(rest, 5))


def clean(v):
    lines = [s.strip() for s in (v or '').splitlines() if s.strip()]
    return lines[-1] if lines else ''


def rev_of(v):
    """(revision, kind) of a version string: commit for 'vX.Y.Z-N-g<hash>' or a bare hash, tag for 'vX.Y.Z'."""
    m = re.search(r'-g([0-9a-f]{7,40})$', v)
    if m:
        return m.group(1), 'commit'
    if re.fullmatch(r'[0-9a-f]{7,40}', v):
        return v, 'commit'
    if TAG.fullmatch(v):
        return v, 'tag'
    return None, None


def category_from_string(v):
    """Category of a string that names no commit: 'vX.Y.Z-dev', a release candidate 'vX.Y.Z-rcN', or a
    plain tag; else None."""
    m = re.fullmatch(r'(v\d+\.\d+\.\d+)-dev', v)
    if m:
        return m.group(1) + ' development'
    m = re.fullmatch(r'(v\d+\.\d+\.\d+)-rc\d+', v)
    if m:
        return m.group(1) + ' pre-release'
    if TAG.fullmatch(v):
        return v + ', unverified (no git)'
    return None


def git(repo, args, inp=None):
    r = subprocess.run(['git', '-C', str(repo)] + args, input=inp, capture_output=True, text=True, timeout=600)
    return r.returncode, r.stdout


def full_commits(repo, revs):
    """{rev: full sha or None} in one git call."""
    revs = list(revs)
    _, out = git(repo, ['cat-file', '--batch-check=%(objectname) %(objecttype)'],
                 inp=''.join(f'{x}^{{commit}}\n' for x in revs))
    full = {}
    for x, line in zip(revs, out.splitlines()):
        parts = line.split()
        full[x] = parts[0] if len(parts) == 2 and parts[1] == 'commit' else None
    return full


def next_version(repo=REPO):
    """The version development works towards: its VERSION file (v0.7.0-dev -> v0.7.0)."""
    for ref in ('origin/development', 'development'):
        rc, out = git(repo, ['show', f'{ref}:VERSION'])
        m = TAG.match(out.strip()) if rc == 0 else None
        if m:
            return m.group(0)
    return None


def ancestors(parents, start):
    """start and every commit it descends from, in the commit graph parents ({sha: [parent shas]})."""
    seen, stack = set(), [start]
    while stack:
        c = stack.pop()
        if c not in seen:
            seen.add(c)
            stack.extend(parents.get(c, ()))
    return seen


def categorise(repo, commits, next_ver):
    """{full sha: (category, code month YYYY-MM)} for full commit shas present in repo.

    The commit graph is read once (rev-list --all --parents) and walked in Python; commits off every branch
    fall back to git merge-base."""
    commits = sorted(set(commits))
    if not commits:
        return {}
    tags = sorted((t for t in git(repo, ['tag', '-l', 'v*'])[1].split() if TAG.fullmatch(t)), key=semver)
    tf = {t: f for t, f in full_commits(repo, tags).items() if f}
    tags = [t for t in tags if t in tf]
    parents = {}
    for line in git(repo, ['rev-list', '--all', '--parents'])[1].splitlines():
        shas = line.split()
        parents[shas[0]] = shas[1:]
    anc = {t: ancestors(parents, tf[t]) for t in tags}            # commits in each release
    main_ref = next((ref for ref in ('origin/main', 'main') if git(repo, ['rev-parse', '--verify', '--quiet',
                                                                          ref])[0] == 0), None)
    main = ancestors(parents, full_commits(repo, [main_ref])[main_ref]) if main_ref else set()
    _, out = git(repo, ['log', '--no-walk', '--format=%H %cs'] + commits)
    cdate = dict(line.split() for line in out.splitlines() if len(line.split()) == 2)

    def is_anc(a, b):                         # a is an ancestor of b (or equal)
        return git(repo, ['merge-base', '--is-ancestor', a, b])[0] == 0

    res = {}
    for fc in commits:
        on = fc in parents
        mine = ancestors(parents, fc) if on else None
        at = [t for t in tags if tf[t] == fc]
        later = [t for t in tags if (fc in anc[t] if on else is_anc(fc, tf[t]))]
        prev = [t for t in tags if (tf[t] in mine if on else is_anc(tf[t], fc))]
        if at:
            cat = at[-1]
        elif later:
            cat = later[0] + ' pre-release'
        elif prev and (fc in main if on else (main_ref is not None and is_anc(fc, main_ref))):
            cat = prev[-1] + ' + fixes'
        elif prev and prev[-1] == tags[-1] and next_ver:
            cat = next_ver + ' development'
        elif prev:
            cat = prev[-1] + ' + unreleased branch'
        else:
            cat = 'untagged branch'
        res[fc] = (cat, cdate.get(fc, '')[:7])
    return res


def fetch_versions():
    out = set()
    for view in ('usage_summary', 'usage_weekly'):
        off = 0
        while True:
            req = urllib.request.Request(f'{URL}/rest/v1/{view}?select=prestus_ver&order=row_id&offset={off}&limit=1000',
                                         headers={'apikey': KEY, 'Authorization': 'Bearer ' + KEY})
            with urllib.request.urlopen(req, timeout=60) as r:
                page = json.loads(r.read().decode('utf-8'))
            out |= {clean(r.get('prestus_ver')) for r in page}
            off += len(page)
            if len(page) < 1000:
                break
    return out


def versions_from_json(paths):
    out = set()
    for p in paths:
        opener = gzip.open if str(p).endswith('.gz') else open
        with opener(p, 'rt', encoding='utf-8') as f:
            out |= {clean(r.get('prestus_ver')) for r in json.load(f)}
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--repo', action='append', default=[], type=Path, help='another PRESTUS clone to search')
    ap.add_argument('--project', action='append', default=[],
                    help='PATH:SUBPATH, a project repository with PRESTUS as a submodule at SUBPATH')
    ap.add_argument('--from-json', action='append', default=[], type=Path,
                    help='usage_summary/usage_weekly backup instead of the live views')
    args = ap.parse_args()

    nxt = next_version()
    versions = versions_from_json(args.from_json) if args.from_json else fetch_versions()
    vmap = {v: (category_from_string(v), '') for v in versions if category_from_string(v) and rev_of(v)[1] != 'tag'}
    vmap.update({v: (category_from_string(v), '') for v in versions if rev_of(v)[1] == 'tag'})
    todo = {v: rev_of(v)[0] for v in versions if rev_of(v)[1] == 'commit'}

    def resolve(repo, pending):          # {version: rev} -> {version: (category, month)}
        full = full_commits(repo, set(pending.values()))
        cats = categorise(repo, [f for f in full.values() if f], nxt)
        return {v: cats[full[r]] for v, r in pending.items() if full.get(r)}

    for repo in [REPO] + args.repo:
        if todo:
            got = resolve(repo, todo)
            vmap.update(got)
            todo = {v: r for v, r in todo.items() if v not in got}
    for spec in args.project:
        path, sub = spec.rsplit(':', 1)
        for v, r in list(todo.items()):
            rc, out = git(Path(path), ['ls-tree', r, sub])
            parts = out.split()
            if rc or len(parts) < 3 or parts[1] != 'commit':
                continue
            for repo in [REPO] + args.repo:
                got = resolve(repo, {v: parts[2]})
                if got:
                    vmap.update(got)
                    del todo[v]
                    break

    tags = sorted((t for t in git(REPO, ['tag', '-l', 'v*'])[1].split() if TAG.fullmatch(t)), key=semver)
    latest = tags[-1] if tags else ''
    main_n = None                                      # commits on main after the latest release
    for ref in ('origin/main', 'main'):
        rc, out = git(REPO, ['rev-list', '--count', f'{latest}..{ref}'])
        if rc == 0:
            main_n = int(out.strip())
            break
    entries = ',\n'.join(f'  {json.dumps(v)}: {json.dumps(c + "|" + m)}' for v, (c, m) in sorted(vmap.items()))
    meta = json.dumps({'next': nxt, 'latest': latest, 'main_after_latest': main_n})
    OUT.write_text(
        '// Generated by tests/docs/gen_usage_versions.py on ' + date.today().isoformat() + ': do not edit.\n'
        '// PRESTUS version string (last line) -> "build category|code month (YYYY-MM)", resolved with git;\n'
        '// read by usage_statistics.js. Strings missing here are categorised from the string itself.\n'
        'window.PRESTUS_USAGE_VERSIONS = {\n' + entries + '\n};\n'
        'window.PRESTUS_USAGE_VERSIONS_META = ' + meta + ';\n', encoding='utf-8')
    print(f'{len(vmap)} of {len(versions)} version strings categorised; {len(todo)} not found '
          f'({", ".join(sorted(todo)[:8])}{" ..." if len(todo) > 8 else ""}); next {nxt}, latest {latest}, '
          f'{main_n} commits on main after it; wrote {OUT}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
