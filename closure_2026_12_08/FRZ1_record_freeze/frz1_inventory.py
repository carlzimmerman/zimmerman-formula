#!/usr/bin/env python3
"""FRZ1 inventory: every committed RESULT*.md of the lanes dated 2026-12-02 to 2026-12-08, plus Path A's
PA*/RESULT.md, read at one pinned commit. Read only: it writes only to stdout.

For each file: lane folder, RESULT origin commit (the commit that first added the file), last commit that touched it
at the pin, sha256 of the file's bytes at the pin, and the file's first heading line and first line carrying the
word "WORD" (verbatim, truncated to 160 characters). The headline is the lane's own text; FRZ1 assigns no word.

Usage: python3 frz1_inventory.py <pin-commit>
"""
import hashlib
import re
import subprocess
import sys

GIT = "/opt/homebrew/bin/git"


def git(*args):
    return subprocess.run([GIT, *args], capture_output=True, check=True).stdout


def main():
    pin = sys.argv[1]
    names = git("ls-tree", "-r", "--name-only", pin).decode().splitlines()
    pat_main = re.compile(r"^closure_2026_12_0[2-8]/[^/]+/RESULT[^/]*\.md$")
    pat_pa = re.compile(r"^particle_path_a/PA[0-9]+[^/]*/RESULT\.md$")
    rows = [("MAIN", n) for n in names if pat_main.match(n)] + [("PATH_A", n) for n in names if pat_pa.match(n)]
    for section, path in rows:
        blob = git("show", f"{pin}:{path}")
        sha = hashlib.sha256(blob).hexdigest()
        adds = git("log", "--diff-filter=A", "--format=%h", pin, "--", path).decode().split()
        origin = adds[-1] if adds else "?"
        last = git("log", "-1", "--format=%h", pin, "--", path).decode().strip()
        text = blob.decode("utf-8", "replace").splitlines()
        head = next((l for l in text if l.startswith("#")), "")
        word = next((l for l in text if "WORD" in l), "")
        clean = lambda s: s.replace("\t", " ").strip()[:160]
        print("\t".join([section, path, origin, last, sha, clean(head), clean(word)]))


if __name__ == "__main__":
    main()
