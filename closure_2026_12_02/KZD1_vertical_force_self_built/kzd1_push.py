#!/usr/bin/env python3
"""Replay this lane's local commits onto origin/main (no checkout, no ref moved until the push) and push.
Usage: python3 kzd1_push.py <commit> [<commit> ...]   (local ids, oldest first). Refuses on any conflict or foreign path."""
import os, subprocess, sys

LANE = "closure_2026_12_02/KZD1_vertical_force_self_built/"


def g(*a, env=None, inp=None):
    r = subprocess.run(["git", *a], capture_output=True, text=True, env=env, input=inp)
    if r.returncode:
        raise SystemExit(f"git {' '.join(a)} failed: {r.stderr.strip()}")
    return r.stdout.strip()


g("fetch", "-q", "origin")
base = g("rev-parse", "origin/main")
start = base
for c in sys.argv[1:]:
    paths = g("diff-tree", "--no-commit-id", "--name-only", "-r", c).splitlines()
    bad = [p for p in paths if not p.startswith(LANE)]
    if bad:
        raise SystemExit(f"REFUSED: {c} touches {bad}")
    tree = g("merge-tree", "--write-tree", f"--merge-base={c}^", base, c).splitlines()[0]
    f = g("show", "-s", "--format=%an%n%ae%n%aI%n%cn%n%ce%n%cI", c).splitlines()
    env = dict(os.environ, GIT_AUTHOR_NAME=f[0], GIT_AUTHOR_EMAIL=f[1], GIT_AUTHOR_DATE=f[2],
               GIT_COMMITTER_NAME=f[3], GIT_COMMITTER_EMAIL=f[4], GIT_COMMITTER_DATE=f[5])
    msg = g("show", "-s", "--format=%B", c)
    base = g("commit-tree", tree, "-p", base, env=env, inp=msg + "\n")
    print(c, "->", base)
changed = g("diff", "--name-only", start, base).splitlines()
assert all(p.startswith(LANE) for p in changed), changed
for p in changed:
    if g("rev-parse", f"{base}:{p}") != g("rev-parse", f"HEAD:{p}"):
        raise SystemExit(f"REFUSED: {p} differs from local HEAD")
print(g("push", "origin", f"{base}:refs/heads/main") or "pushed", base)
