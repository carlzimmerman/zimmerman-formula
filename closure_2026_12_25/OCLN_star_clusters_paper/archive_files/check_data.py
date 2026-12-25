#!/usr/bin/env python3
"""Compares downloaded data with the files these results were made from. python3 -I check_data.py            -> how many are there and the same
Run from the top of the unpacked archive. Text tables are compared without their '#' lines (they hold the day of the download) and without regard to the order of their lines. Large files take a few seconds.
python3 -I check_data.py --write FILE   makes the list anew from the data on this disk."""
import glob, hashlib, os, sys
TOP = os.path.dirname(os.path.abspath(__file__)) if not os.path.basename(os.path.dirname(os.path.abspath(__file__))) == "archive_files" else os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
WHERE = ("real_research/data/oc_hunt2024_clusters.tsv", "real_research/data/opencluster_hr24/members/*.tsv", "_external_data/ocl2/raw/*.csv", "_external_data/ocl3/clusters.parquet", "_external_data/ocl3/members.parquet", "_external_data/ocl3/missing/*.csv", "_external_data/ocl3/control/*.csv")
def digest(p):
    b = open(p, "rb").read()
    if p.endswith((".tsv", ".csv")): b = b"\n".join(sorted(l.rstrip(b"\r") for l in b.split(b"\n") if l.strip() and not l.startswith(b"#")))
    return hashlib.sha256(b).hexdigest()
if __name__ == "__main__":
    if "--write" in sys.argv:
        f = sorted(os.path.relpath(p, TOP) for w in WHERE for p in glob.glob(os.path.join(TOP, w))); open(sys.argv[-1], "w").write("".join(f"{digest(os.path.join(TOP, p))}  {p}\n" for p in f)); print(len(f), "files listed"); sys.exit()
    want = [l.split("  ", 1) for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data_sums.txt")).read().splitlines()]; k = {}
    for h, p in want:
        q = os.path.join(TOP, p); s = "missing" if not os.path.exists(q) else "same" if digest(q) == h else "DIFFERENT"; g = os.path.dirname(p); k.setdefault(g, {}).setdefault(s, []).append(p)
    for g, c in k.items(): print(g + ": " + ", ".join(f"{len(v)} {s}" for s, v in c.items()) + ("   e.g. " + c["DIFFERENT"][0] if "DIFFERENT" in c else ""))
    sys.exit(0 if all(set(c) == {"same"} for c in k.values()) else 1)
