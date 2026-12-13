#!/usr/bin/env python3
"""QW6_DR4_COMPANION: build the tier/screen subsets of the stored registered DR4 catalogue.

Read-only on every record file. Writes only into this lane's _scratch/ (untracked).
The RUWE join is the record's own: source_id -> ruwe from stage_A_nss0.npz (the same join
dp3_sigma_sys.py --stage-a and TWV1 use).

Run:  python3 -B qwen_4_push/AGENTS_2026_12_12/QW6_DR4_COMPANION/scripts/qw6_subsets.py
Out:  _scratch/subsets/*.csv  + a counts block on stdout

kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
sys.dont_write_bytecode = True
import csv, hashlib, json, os

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
REL = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"
CAT = os.path.join(REPO, REL, "wide_binaries_dr4.csv")
CAT_SHA = "43badf73ec687097dc86704e1d50af59937986f01d47ffe19eec28b4a04727b3"
STAGE_A = os.path.join(REPO, REL, "stage_A_nss0.npz")
NSS = os.path.join(REPO, REL, "nss_off_rung_dr4.csv")
OUT = os.path.join(LANE, "_scratch", "subsets")


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def main():
    os.makedirs(OUT, exist_ok=True)
    got = sha(CAT)
    if got != CAT_SHA:
        raise SystemExit(f"FATAL: catalogue sha256 {got} != frozen {CAT_SHA}")
    import numpy as np
    z = np.load(STAGE_A)
    sid, ru = z["source_id"], z["ruwe"].astype("float64")
    o = np.argsort(sid)
    sid, ru = sid[o], ru[o]

    def ruwe(x):
        x = int(x)
        i = min(int(np.searchsorted(sid, x)), len(sid) - 1)
        return ru[i] if sid[i] == x else float("nan")

    hdr = None
    rows = []
    with open(CAT, newline="") as f:
        r = csv.reader(f)
        hdr = next(r)
        rows = [x for x in r if x]
    ix = {c: i for i, c in enumerate(hdr)}
    for c in ("sep_kAU", "source_id1", "source_id2", "R_chance"):
        assert c in ix, c
    pairs = []
    for x in rows:
        pairs.append((x, float(x[ix["sep_kAU"]]), float(x[ix["R_chance"]]),
                      ruwe(x[ix["source_id1"]]), ruwe(x[ix["source_id2"]])))
    nss_rows = []
    with open(NSS, newline="") as f:
        r = csv.reader(f)
        nh = next(r)
        j = {c: i for i, c in enumerate(nh)}
        nss_rows = [x for x in r if x and float(x[j["sep_kAU"]]) < 30.0]

    def ruwe_ok(p):
        return (p["r1"] < 1.15) and (p["r2"] < 1.15)

    sel = {
        "base": lambda p: True,
        "ruwe115": lambda p: p[3] < 1.15 and p[4] < 1.15,
        "rchance001": lambda p: p[2] < 0.001,
        "sep3_20": lambda p: 3.0 <= p[1] < 20.0,
        "ruwe115_rchance001": lambda p: p[3] < 1.15 and p[4] < 1.15 and p[2] < 0.001,
        "ruwe115_sep3_20": lambda p: p[3] < 1.15 and p[4] < 1.15 and 3.0 <= p[1] < 20.0,
    }
    counts, shas = {}, {}
    for name, f in sel.items():
        keep = [p[0] for p in pairs if f(p)]
        path = os.path.join(OUT, f"{name}.csv")
        with open(path, "w", newline="") as g:
            w = csv.writer(g)
            w.writerow(hdr)
            w.writerows(keep)
        counts[name] = len(keep)
        shas[name] = sha(path)[:16]
    # NSS-off probe (already s < 30); RUWE intersection built from its own columns
    counts["nss_off"] = len(nss_rows)
    shas["nss_off"] = sha(NSS)[:16]
    jn = {c: i for i, c in enumerate(nh)}
    if "source_id1" in jn and "source_id2" in jn:
        keep = [x for x in nss_rows if ruwe(x[jn["source_id1"]]) < 1.15 and ruwe(x[jn["source_id2"]]) < 1.15]
        path = os.path.join(OUT, "nss_off_ruwe115.csv")
        with open(path, "w", newline="") as g:
            w = csv.writer(g)
            w.writerow(nh)
            w.writerows(keep)
        counts["nss_off_ruwe115"] = len(keep)
        shas["nss_off_ruwe115"] = sha(path)[:16]
    print(json.dumps(dict(catalogue=os.path.basename(CAT), catalogue_sha256=got,
                          counts=counts, subset_sha16=shas), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
