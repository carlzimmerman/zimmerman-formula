#!/usr/bin/env python3
"""framework_rng_census.py: census of literal RNG seeds across the record's Python scripts
(framework side). Excludes .git, vendored site-packages, CASA, node_modules. Read-only.
Information only."""
import collections, os, re, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
PAT = re.compile(r"default_rng\(\s*([0-9]+)\s*\)|np\.random\.seed\(\s*([0-9]+)\s*\)")


def main():
    cnt = collections.Counter(); files = collections.defaultdict(set)
    nfiles = calls = multi = 0; dup = []
    for dp, dn, fn in os.walk(ROOT):
        if any(x in dp for x in (".git", "site-packages", "/casa", "/RAW_CUBE", "node_modules")):
            continue
        for f in fn:
            if not f.endswith(".py"):
                continue
            p = os.path.join(dp, f)
            try:
                s = open(p, errors="ignore").read()
            except Exception:
                continue
            ms = [m.group(1) or m.group(2) for m in PAT.finditer(s)]
            if not ms:
                continue
            nfiles += 1; calls += len(ms)
            if len(ms) > 1: multi += 1
            c = collections.Counter(ms)
            d = [k for k, v in c.items() if v > 1]
            if d: dup.append((os.path.relpath(p, ROOT), len(ms), d[:4]))
            for v in ms:
                cnt[v] += 1; files[v].add(p)
    print(f"files with literal seeds: {nfiles}; literal-seed calls: {calls}; distinct seeds: {len(cnt)}")
    print(f"files with >1 seeded call: {multi}; files calling the same literal seed >1 time: {len(dup)}")
    print("top seeds:")
    for v, c in cnt.most_common(15):
        print(f"  seed {v}: {c} calls, {len(files[v])} files")
    print("examples of same-seed-twice files:")
    for x in dup[:15]:
        print("  ", x)


if __name__ == "__main__":
    main()
