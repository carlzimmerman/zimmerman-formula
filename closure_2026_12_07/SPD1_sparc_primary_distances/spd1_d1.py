#!/usr/bin/env python3
"""SPD1 D1 (post result): H2 with all 97 rescaled galaxies on the 240x72 ladder grid. Departure:
SPD1_DEPARTURE_D1_POST_RESULT.md. Run: spd1_d1.py solve --workers 4 ; spd1_d1.py grade [--mutate]."""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import spd1 as S
Q8 = S.Q8


def solve_one(task):
    foot, gi = task
    out = os.path.join(S.PARTS, f"h2L_{foot}", f"{gi:03d}.npz")
    if os.path.exists(out):
        return out
    q = S.rescale(Q8.load_sparc()[gi], S.F_HF); a0 = S.A.a0_kpc(S.FOOT[foot])
    g = Q8.grid_for(q, Q8.LADDER); comp = Q8.components(q, g, Q8.Dep(g))
    T, res, _, nneg = Q8.exact_T(q, g, comp, a0, S.NODES)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    np.savez(out + ".tmp.npz", T=T, res=np.array(res), nneg=nneg); os.replace(out + ".tmp.npz", out)
    return out


def main():
    if sys.argv[1] == "solve":
        from multiprocessing import Pool
        G = Q8.load_sparc(); hf = [i for i in range(len(G)) if int(G[i]["meta"]["fD"]) == 1]
        T = [(f, i) for f in S.FOOT for i in hf]; T.sort(key=lambda t: -len(G[t[1]]["R"]))
        w = int(sys.argv[sys.argv.index("--workers") + 1])
        with Pool(w) as p:
            for k, _ in enumerate(p.imap_unordered(solve_one, T), 1):
                if k % 20 == 0 or k == len(T):
                    print(f"{k}/{len(T)}", flush=True)
        return
    mut = "--mutate" in sys.argv; tag = "_MUTATE" if mut else ""
    OUT = []; P = lambda s="": (print(s, flush=True), OUT.append(str(s)))
    P(f"SPD1 D1 (post result): H2 on the 240x72 ladder for the 97 rescaled galaxies{' -- MUTATE' if mut else ''}.")
    G2 = S.galaxies(True); n = len(G2); fD = [int(q["meta"]["fD"]) for q in G2]
    base = json.load(open(os.path.join(S.HERE, "spd1.json")))
    RES = {}; ok = True
    for foot, a0 in S.FOOT.items():
        T0 = [S.load_T(foot, i, False) for i in range(n)]
        TL = [S.load_T(f"h2L_{foot}", i, True) if fD[i] == 1 else T0[i] for i in range(n)]
        T1 = [S.load_T(f"h2_{foot}", i, True) if fD[i] == 1 else T0[i] for i in range(n)]
        dmax = max(float(np.max(np.abs(TL[i] - T1[i]))) for i in range(n) if fD[i] == 1)
        dmed = float(np.median([np.max(np.abs(TL[i] - T1[i])) for i in range(n) if fD[i] == 1]))
        r = S.grade_set(G2, TL, a0, range(n), mut, np.random.default_rng(S.SEED))
        w = "PASSES" if abs(r["t_ex"]) <= S.LINE_T else "FAILS"
        P(f"\n[{foot}] per-galaxy max |dT| ladder vs 160x48 over 97: max {dmax:.4f}, median {dmed:.4f} dex")
        P(S.fmt("all 175, ladder for rescaled", r))
        if not mut:
            t160 = base["footings"][foot]["H2"]["t_ex"]; w160 = base["footings"][foot]["H2"]["G10b"]
            stab = "GRID-STABLE" if (w == w160 and abs(r["t_ex"] - t160) <= 0.02) else "GRID-UNSTABLE"
            P(f"  H2-LADDER G10b {w}; 160x48 {w160} at {t160:+.3f}; |dt| {abs(r['t_ex'] - t160):.3f} -> {stab}. Frozen H2 word: GRADER FAILED (K4).")
            r.update(word=w, stability=stab, t160=t160)
        else:
            ok &= w == "FAILS"; P(f"  MUTATE {'BITES' if w == 'FAILS' else 'DOES NOT BITE'}")
        r.update(dT_max=dmax, dT_median=dmed); RES[foot] = r
    if mut:
        RES["mutate_bites"] = ok
    json.dump(RES, open(os.path.join(S.HERE, f"spd1_d1{tag}.json"), "w"), indent=1, default=float)
    open(os.path.join(S.HERE, f"spd1_d1{tag}.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
