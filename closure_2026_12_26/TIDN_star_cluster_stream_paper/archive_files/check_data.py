#!/usr/bin/env python3
"""Compares the star lists you fetched, and the numbers of TIDN_asked_2026.zip, with the files these results were made from. python3 -I check_data.py            -> how many are there and the same
Run from the top of the unpacked archive. Text tables are compared without their '#' lines (they hold the day of the download) and without regard to the order of their lines. Takes a few seconds.
python3 -I check_data.py --write FILE   makes the list of star lists anew from the data on this disk."""
import glob, hashlib, os, sys
H = os.path.dirname(os.path.abspath(__file__)); TOP = H if os.path.basename(H) != "archive_files" else os.path.abspath(os.path.join(H, "..", "..", ".."))
WHERE = ("real_research/data/oc_hunt2024_clusters.tsv", "real_research/data/opencluster_hr24/members/*.tsv", "_external_data/ocl3/clusters.parquet", "_external_data/ocl3/members.parquet")
def digest(p):
    b = open(p, "rb").read()
    if p.endswith(".tsv"): b = b"\n".join(sorted(l.rstrip(b"\r") for l in b.split(b"\n") if l.strip() and not l.startswith(b"#")))
    return hashlib.sha256(b).hexdigest()
if __name__ == "__main__":
    if "--write" in sys.argv:
        f = sorted(os.path.relpath(p, TOP) for w in WHERE for p in glob.glob(os.path.join(TOP, w))); open(sys.argv[-1], "w").write("".join(f"{digest(os.path.join(TOP, p))}  {p}\n" for p in f)); print(len(f), "files listed"); sys.exit()
    ok = True
    for title, name in (("star lists", "data_sums.txt"), ("asked numbers", "asked_sums.txt")):
        k = {}
        for h, p in (l.split("  ", 1) for l in open(os.path.join(H, name)).read().splitlines()): q = os.path.join(TOP, p); k.setdefault(os.path.dirname(p), {}).setdefault("missing" if not os.path.exists(q) else "same" if digest(q) == h else "DIFFERENT", []).append(p)
        print(title); ok &= all(set(c) == {"same"} for c in k.values()); [print("   " + g + ": " + ", ".join(f"{len(v)} {s}" for s, v in c.items()) + ("   e.g. " + c["DIFFERENT"][0] if "DIFFERENT" in c else "")) for g, c in k.items()]
    sys.exit(0 if ok else 1)
