#!/usr/bin/env python3
"""TWV1 Amendment A1 (AMENDMENT_A1.md, commit 90617dc54d / origin 8124e7f349): RUWE < 1.15 on both stars as a labelled
VARIANT on the registered DR4 catalogue. Information only; the registered result is unchanged; no theory verdict.

  checks:  python3 -B twv1_a1.py --checks --work DIR   (C3, C4, T3; TWV1_MUTATE=2 makes T3 FAIL; no fit, no RUWE printed)
  fits:    python3 -B twv1_a1.py --fits --work DIR     (R1-R4 via VET1's child-fit path, heavy-job gated)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, importlib.util, json, os
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("twv1_base", str(HERE / "twv1.py"))
B = importlib.util.module_from_spec(sp); sp.loader.exec_module(B)
RUWE = B.REPO / B.REL / "VRUWE_ruwe_join.npz"
RUWE_SHA = "18b1809d9874f960aae50bbaaab368441bbd9f87fe1aa7c66a6a359b02000e3d"
CUT, REG = 1.15, 1.4
MUTATE = int(os.environ.get("TWV1_MUTATE", "0") or 0)


def ruwe_map(pairs):
    if B.sha(RUWE) != RUWE_SHA: raise SystemExit("RUWE join sha256 differs from the frozen one")
    d = np.load(RUWE); m = dict(zip(d["source_id"].tolist(), d["ruwe"].tolist()))
    stars = {s for p in pairs for s in p}
    bad = [s for s in stars if s not in m or not np.isfinite(m[s])]
    if bad: raise SystemExit(f"C3 FAIL: {len(bad)} components without finite RUWE")
    over = [s for s in stars if m[s] >= REG]
    if over: raise SystemExit(f"C4 FAIL: {len(over)} components with RUWE >= {REG}")
    return m


def r1_removed(pairs, m):
    if MUTATE == 2: return [m[a] >= CUT and m[b] >= CUT for a, b in pairs]
    return [m[a] >= CUT or m[b] >= CUT for a, b in pairs]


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
    log("C1 PASS: base catalogue sha256 as frozen")
    m = ruwe_map(pairs); log("C3 PASS; C4 PASS")
    rm = r1_removed(pairs, m); n, nrem = len(pairs), int(sum(rm))
    res = {"mutate": MUTATE, "n_pairs": n}
    if a.checks:
        rng = np.random.default_rng(B.SEED)
        kept = [i for i, r in enumerate(rm) if not r]
        pick = rng.choice(kept, 100, replace=False)
        m2 = dict(m)
        for i in pick: m2[pairs[i][int(rng.integers(0, 2))]] = 1.20
        t3 = int(sum(r1_removed(pairs, m2))) - nrem == 100
        res["T3"] = bool(t3)
        log(f"T3 {'PASS' if t3 else 'FAIL'}")
        out = work / ("a1_checks_mutant.json" if MUTATE else "a1_checks.json")
    else:
        _, union, rmv = B.counts(pairs, tab)
        rm2 = [x or y for x, y in zip(rm, rmv)]
        eol = V.line_end(str(B.CAT)); ref = B.ref_lines(); res["ref"] = ref
        def row(name, mask_keep):
            nk = int(sum(mask_keep)); r = {"n_kept": nk, "n_removed": n - nk}
            if nk < V.NMIN and name != "R3":
                r["word"] = f"NOT EVALUABLE (N = {nk})"
            if nk >= V.NMIN or name != "R3":
                V.write_subset(hdr, rows, mask_keep, work / f"a1_{name}.csv", eol)
                f1 = B.fit(V, work / f"a1_{name}.csv", log); r["fit"] = f1
                if "error" not in f1 and nk >= V.NMIN:
                    for f, _ in B.FOOT:
                        sh = (f1[f][0] - ref[f][0]) / ref[f][1]
                        r[f"{f}_shift"] = sh; r[f"{f}_word"] = V.shift_word(sh)
            else:
                r["word"] = f"NOT EVALUABLE (N = {nk} < {V.NMIN})"
            log(f"  {name}: {json.dumps(r, default=float)}"); return r
        res["R1"] = row("R1", [not r for r in rm])
        res["R2"] = row("R2", [not r for r in rm2])
        res["R3"] = row("R3", list(rm))
        kn = n - nrem; v4 = []
        for k in range(5):
            g_ = np.random.default_rng(B.SEED + 100 + k)
            keep = np.zeros(n, bool); keep[g_.choice(n, kn, replace=False)] = True
            V.write_subset(hdr, rows, list(keep), work / f"a1_R4_{k}.csv", eol)
            v4.append(B.fit(V, work / f"a1_R4_{k}.csv", log)); log(f"  R4 draw {k}: {v4[-1]}")
        res["R4"] = {"keep_n": kn, "draws": v4}
        out = work / "a1_fits.json"
    json.dump(res, open(out, "w"), indent=1, default=float)
    out.with_suffix(".log").write_text("\n".join(L) + "\n")
    return 0 if res.get("T3", True) else 1


if __name__ == "__main__":
    sys.exit(main())
