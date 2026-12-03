#!/usr/bin/env python3
"""TWV1 Amendment A2 (AMENDMENT_A2.md, commit origin 62d51d61f0): the public analysis's IPD cut in both readings, as
labelled VARIANTS on the registered DR4 catalogue. Information only; the registered result is unchanged; no verdict.

  checks:  python3 -B twv1_a2.py --checks --work DIR   (C5, C6, T4; TWV1_MUTATE=3 makes T4 FAIL; no count, no fit)
  fits:    python3 -B twv1_a2.py --fits --work DIR     (I1 count; I2-I6 via VET1's child-fit path, heavy-job gated)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, glob, importlib.util, json, os
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
def _imp(name, f):
    sp = importlib.util.spec_from_file_location(name, str(HERE / f)); m = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(m); return m
B = _imp("twv1_base", "twv1.py")
A1 = _imp("twv1_a1_mod", "twv1_a1.py")
GOF = HERE / "data" / "twv1_ipd_gof.fits"
BULK = B.REPO / "real_research" / "data" / "widebinaries" / "dr4_extract_bulk"
CUT_B, CUT_A, REG_A = 0.15, 15, 2
MUTATE = int(os.environ.get("TWV1_MUTATE", "0") or 0)


def gof_map(stars):
    from astropy.table import Table
    want = (HERE / "data" / "twv1_ipd_gof.fits.sha256").read_text().split()[0]
    if B.sha(GOF) != want: raise SystemExit("fetched file sha256 differs from its recorded hash")
    t = Table.read(str(GOF))
    m = {}
    for s, a in zip(t["source_id"], t["ipd_gof_harmonic_amplitude"]):
        m[int(s)] = float(a) if not np.ma.is_masked(a) else float("nan")
    bad = [s for s in stars if s not in m or not np.isfinite(m[s])]
    if bad:
        raise SystemExit(f"C5 FAIL: {len(bad)} of {len(stars)} components without a finite amplitude")
    return m


def multipeak_map(stars):
    from astropy.table import Table
    m = {}
    for f in sorted(glob.glob(str(BULK / "chunk_*.fits"))):
        from astropy.io import fits
        with fits.open(f, memmap=True) as h:
            sid = np.asarray(h[1].data["source_id"]); col = np.asarray(h[1].data["ipd_frac_multi_peak"])
        hit = np.isin(sid, np.fromiter(stars, dtype=np.int64))
        for s, v in zip(sid[hit], col[hit]): m[int(s)] = int(v)
    miss = [s for s in stars if s not in m]
    if miss: raise SystemExit(f"C6 FAIL: {len(miss)} components not in the bulk extract")
    over = [s for s in stars if m[s] > REG_A]
    if over: raise SystemExit(f"C6 FAIL: {len(over)} components with ipd_frac_multi_peak > {REG_A}")
    return m


def fail_b(pairs, m):
    if MUTATE == 3: return [m[a] >= CUT_B and m[b] >= CUT_B for a, b in pairs]
    return [m[a] >= CUT_B or m[b] >= CUT_B for a, b in pairs]


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--checks", action="store_true"); g.add_argument("--fits", action="store_true")
    ap.add_argument("--work", required=True)
    a = ap.parse_args()
    work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    L = []
    def log(s=""): print(s, flush=True); L.append(str(s))
    V = B.vet1()
    hdr, rows, pairs, tab = B.load(V)
    stars = {s for p in pairs for s in p}
    log("C1 PASS")
    gm = gof_map(stars); log("C5 PASS")
    mp = multipeak_map(stars); log("C6 PASS")
    rmb = fail_b(pairs, gm); n, nb = len(pairs), int(sum(rmb))
    res = {"mutate": MUTATE, "n_pairs": n}
    if a.checks:
        rng = np.random.default_rng(B.SEED)
        kept = [i for i, r in enumerate(rmb) if not r]
        pick = rng.choice(kept, 100, replace=False)
        m2 = dict(gm)
        for i in pick: m2[pairs[i][int(rng.integers(0, 2))]] = 0.20
        t4 = int(sum(fail_b(pairs, m2))) - nb == 100
        res["T4"] = bool(t4); log(f"T4 {'PASS' if t4 else 'FAIL'}")
        out = work / ("a2_checks_mutant.json" if MUTATE else "a2_checks.json")
    else:
        rma = [mp[x] >= CUT_A or mp[y] >= CUT_A for x, y in pairs]
        res["I1"] = {"removed": int(sum(rma)),
                     "word": "already stricter in the registered catalogue" if not any(rma) else "C6 inconsistent"}
        log(f"  I1 (ipd_frac_multi_peak >= 15): {res['I1']}")
        rmr = A1.r1_removed(pairs, A1.ruwe_map(pairs))
        _, _, rmv = B.counts(pairs, tab)
        eol = V.line_end(str(B.CAT)); ref = B.ref_lines(); res["ref"] = ref
        def row(name, removed, need_n=True):
            keep = [not r for r in removed]; nk = int(sum(keep)); r = {"n_kept": nk, "n_removed": n - nk}
            if name == "I5":
                keep = list(removed); nk = int(sum(keep)); r = {"n": nk}
                if nk < V.NMIN:
                    r["word"] = f"NOT EVALUABLE (N = {nk} < {V.NMIN})"; log(f"  {name}: {r}"); return r
            V.write_subset(hdr, rows, keep, work / f"a2_{name}.csv", eol)
            f1 = B.fit(V, work / f"a2_{name}.csv", log); r["fit"] = f1
            if "error" not in f1 and name != "I5":
                for f, _ in B.FOOT:
                    sh = (f1[f][0] - ref[f][0]) / ref[f][1]
                    r[f"{f}_shift"] = sh
                    r[f"{f}_word"] = V.shift_word(sh) if nk >= V.NMIN else f"NOT EVALUABLE (N = {nk})"
            log(f"  {name}: {json.dumps(r, default=float)}"); return r
        i3 = [x or y for x, y in zip(rmb, rmr)]
        i4 = [x or y for x, y in zip(i3, rmv)]
        res["I2"] = row("I2", rmb)
        res["I3"] = row("I3", i3)
        res["I4"] = row("I4", i4)
        res["I5"] = row("I5", rmb)
        kn = n - int(sum(i4)); v6 = []
        for k in range(5):
            g_ = np.random.default_rng(B.SEED + 200 + k)
            keep = np.zeros(n, bool); keep[g_.choice(n, kn, replace=False)] = True
            V.write_subset(hdr, rows, list(keep), work / f"a2_I6_{k}.csv", eol)
            v6.append(B.fit(V, work / f"a2_I6_{k}.csv", log)); log(f"  I6 draw {k}: {v6[-1]}")
        res["I6"] = {"keep_n": kn, "draws": v6}
        out = work / "a2_fits.json"
    json.dump(res, open(out, "w"), indent=1, default=float)
    out.with_suffix(".log").write_text("\n".join(L) + "\n")
    return 0 if res.get("T4", True) else 1


if __name__ == "__main__":
    sys.exit(main())
