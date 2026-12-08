#!/usr/bin/env python3
"""FRZ1: (1) fill FREEZE.md's lane section from frz1_inventory.tsv (only if the marker line is still there);
(2) write FREEZE_HASHES.txt: the sha256 at the pin of every repository path cited in backticks in FREEZE.md, of
every RESULT file in the inventory, and (as working-tree files) of FRZ1's own files.

Usage: python3 frz1_hashes.py <pin-commit> [<post-pin commit for section D>]   (run from the lane folder)
"""
import hashlib
import os
import re
import subprocess
import sys

GIT = "/opt/homebrew/bin/git"
LANE = "closure_2026_12_08/FRZ1_record_freeze"
MARK = "LANE_TABLES_BELOW"


def git(*args):
    return subprocess.run([GIT, *args], capture_output=True, check=True, cwd=ROOT).stdout


ROOT = subprocess.run([GIT, "rev-parse", "--show-toplevel"], capture_output=True, check=True).stdout.decode().strip()


def lane_id(path):
    folder = path.split("/")[1]
    return folder.split("_")[0]


def tables(rows):
    out = []
    for section, title in (("MAIN", "### 9a. Main record (closure_2026_12_02 to closure_2026_12_08)"),
                           ("PATH_A", "### 9b. Path A (quarantined; `particle_path_a/`, decision 2026-11-30; not the framework's theory)")):
        out.append(title)
        out.append("")
        out.append("Word / headline = the file's first heading line, verbatim and truncated (FRZ1 assigns no word). "
                   "Origin = the commit that first added the file on origin/main.")
        out.append("")
        out.append("| lane | RESULT file | origin | sha256 (first 16) | word / headline (verbatim, truncated) |")
        out.append("|---|---|---|---|---|")
        for r in rows:
            if r[0] != section:
                continue
            head = r[5].lstrip("# ").replace("|", "\\|")
            if len(head) > 150:
                head = head[:147] + "..."
            out.append(f"| {lane_id(r[1])} | `{r[1]}` | {r[2]} | {r[4][:16]} | {head} |")
        out.append("")
    return "\n".join(out)


def main():
    pin = sys.argv[1]
    rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(ROOT, LANE, "frz1_inventory.tsv"))]
    fpath = os.path.join(ROOT, LANE, "FREEZE.md")
    text = open(fpath).read()
    if MARK in text:
        text = text.replace(MARK, tables(rows) + f"\nCounts: {sum(r[0] == 'MAIN' for r in rows)} main-record RESULT "
                            f"files, {sum(r[0] == 'PATH_A' for r in rows)} Path A RESULT files, at pin {pin}.\n")
        open(fpath, "w").write(text)
    cited = sorted(set(re.findall(r"`([A-Za-z0-9_./-]+\.(?:md|out|txt|json|py|lean))`", text)))
    tree = set(git("ls-tree", "-r", "--name-only", pin).decode().splitlines())
    lines = [f"# FRZ1 FREEZE_HASHES.txt: sha256 at pin {pin} (origin/main); format: sha256  path  [origin-of-file]",
             "# Section A: every repository path cited in FREEZE.md. Section B: every RESULT file of the inventory.",
             "# Section C: FRZ1's own files (working tree at commit time).", "", "## A"]
    missing = []
    for c in cited:
        p = c if c in tree else None
        if p is None:
            cand = [t for t in tree if t.endswith("/" + c) and "RTG10" in t] if c.startswith("rtg10") else []
            cand = cand or [t for t in tree if t.endswith("/" + c) and t.startswith("closure_2026_12_03/FBR1")]
            p = cand[0] if len(cand) == 1 else None
        if p is None:
            missing.append(c)
            continue
        blob = git("show", f"{pin}:{p}")
        o = git("log", "--diff-filter=A", "--format=%h", pin, "--", p).decode().split()
        lines.append(f"{hashlib.sha256(blob).hexdigest()}  {p}  [{o[-1] if o else '?'}]")
    lines += ["", "## B"]
    for r in rows:
        lines.append(f"{r[4]}  {r[1]}  [{r[2]}]")
    lines += ["", "## C"]
    for f in sorted(os.listdir(os.path.join(ROOT, LANE))):
        if f in ("FREEZE_HASHES.txt",) or f.startswith("."):
            continue
        b = open(os.path.join(ROOT, LANE, f), "rb").read()
        lines.append(f"{hashlib.sha256(b).hexdigest()}  {LANE}/{f}")
    post = sys.argv[2] if len(sys.argv) > 2 else None
    if post:
        lines += ["", f"## D: cited files added after the pin, read at origin/main {post} (dated addendum, section 8b)"]
        tree2 = set(git("ls-tree", "-r", "--name-only", post).decode().splitlines())
        for c in list(missing):
            if c in tree2:
                blob = git("show", f"{post}:{c}")
                o = git("log", "--diff-filter=A", "--format=%h", post, "--", c).decode().split()
                lines.append(f"{hashlib.sha256(blob).hexdigest()}  {c}  [{o[-1] if o else '?'}]")
                missing.remove(c)
    if missing:
        lines += ["", "## cited by bare file name or not in the pin (FRZ1's own files are in C; REVIEW.md and m1_RESULT.md are named in FREEZE.md section 5 by lane, not hashed)"] + missing
    open(os.path.join(ROOT, LANE, "FREEZE_HASHES.txt"), "w").write("\n".join(lines) + "\n")
    print(f"cited {len(cited)}, hashed A {len(cited) - len(missing)}, B {len(rows)}, missing {missing}")


if __name__ == "__main__":
    main()
