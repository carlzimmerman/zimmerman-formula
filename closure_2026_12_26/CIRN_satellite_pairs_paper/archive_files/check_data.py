#!/usr/bin/env python3
"""Compares data on your disk with the files these results were made from. python3 -I check_data.py            -> how many are there and the same
Run from the top of the unpacked archive. Three groups: plain downloads; files that earlier programs of the project make, for which you need its public repository; lists that the programs in here make. Only the plain downloads decide the last line and the exit code.
Text tables are compared without their '#' lines and without regard to the order of their lines. The largest file has 1.8 GB and takes a few seconds.
python3 -I check_data.py --write FILE   makes the list anew from the data on this disk."""
import glob, hashlib, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.abspath(os.path.join(HERE, "..", "..", "..")) if os.path.basename(HERE) == "archive_files" else HERE; E = "_external_data/"
GROUPS = (("plain downloads", (E + "desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits", E + "universemachine_dr1_bolshoip/sfr_catalog_0.842842.bin", E + "tng1/TNG300-1_*.npy", E + "tng1/TNG100-1_99.npy", E + "lam1_sdss_specobj_2026_11_03/dyn_ra*.csv")),
          ("from earlier programs of the project (they need its public repository; missing if you work from this archive alone)", (E + "dtf1_desi_tf/sga.csv", E + "sup2/sdss.npz", E + "cgs1/near.npz")),
          ("made by the programs in here (missing until you run them)", (E + "cir1/list.npz", E + "cir1/bgs.npz")))
def digest(p):
    if p.endswith(".csv"): return hashlib.sha256(b"\n".join(sorted(l.rstrip(b"\r") for l in open(p, "rb").read().split(b"\n") if l.strip() and not l.startswith(b"#")))).hexdigest()
    h = hashlib.sha256()
    with open(p, "rb") as f:
        while b := f.read(1 << 24): h.update(b)
    return h.hexdigest()
if __name__ == "__main__":
    if "--write" in sys.argv:
        f = sorted(os.path.relpath(p, TOP) for _, g in GROUPS for w in g for p in glob.glob(os.path.join(TOP, w))); open(sys.argv[-1], "w").write("".join(f"{digest(os.path.join(TOP, p))}  {p}\n" for p in f)); print(len(f), "files listed"); sys.exit()
    want = [l.split("  ", 1) for l in open(os.path.join(HERE, "data_sums.txt")).read().splitlines()]; ok = True
    for i, (title, g) in enumerate(GROUPS):
        k = {}; print(title)
        for h, p in want:
            if p in g or (i == 0 and not any(p in x for _, x in GROUPS[1:])): q = os.path.join(TOP, p); s = "missing" if not os.path.exists(q) else "same" if digest(q) == h else "DIFFERENT"; k.setdefault(os.path.dirname(p), {}).setdefault(s, []).append(os.path.basename(p)); ok &= i > 0 or s == "same"
        for d, c in k.items(): print("  " + d + ": " + ", ".join(f"{len(v)} {s}" for s, v in c.items()) + ("   e.g. " + c["DIFFERENT"][0] if "DIFFERENT" in c else ""))
    print("ALL PLAIN DOWNLOADS AS OURS" if ok else "not all plain downloads are there and the same"); sys.exit(0 if ok else 1)
