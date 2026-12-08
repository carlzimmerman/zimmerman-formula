#!/usr/bin/env python3
"""MAS3 D1 (POST RESULT; MAS3_D1.md committed alone first, 4e639e4df1): the frozen MAS3 search with a validity guard.
A motif is admitted only if, in its depth-1 and depth-2 configurations at lambda 0.1, every member's nearest neighbour
is >= k eps away; bracket k = 5 and k = 3, separate searches (one generator per k), never pooled. Graded as frozen
(MAS2 D3 peak search, K2 / Q4 / Q7); depth 3 at lambda 0.1 only if the depth-1 to 2 step >= 0.64. K3: the frozen N 8
best must be rejected at both k (else exit 1). Checkpointed after every (k, N) stage in mas3_d1.json; a rerun resumes.
env MAS2_NPROC workers. kappa = 1/2 FITTED. Adopts nothing."""
import os, sys, json, time
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mas3 as M
d1 = M.d1

_K = os.environ.get("MAS3_D1_K")        # process split (02:0x UTC 12-08): one k per process, one json per k
KS = tuple(int(x) for x in _K.split(",")) if _K else (5, 3); NS = (3, 4, 6, 8); SEED = 20261209; LINE = 0.64
TAG = "mas3_d1" + (f"_k{'_'.join(map(str, KS))}" if _K else "")
FJ = os.path.join(HERE, f"{TAG}.json")
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
def dump(J):
    json.dump(J, open(FJ, "w"), indent=1, default=float)
    open(os.path.join(HERE, f"{TAG}.out"), "a").write("\n".join(out) + "\n"); out.clear()

def min_sep(mp, mm):
    """smallest nearest-neighbour distance in units of eps, over the depth-1 and depth-2 configurations (lambda 0.1)."""
    best = np.inf
    for D in (1, 2):
        pos, m, eps, size = d1.hierarchy_d1(mp, mm, 0.1, D, M.S)
        d = np.linalg.norm(pos[:, None, :] - pos[None, :, :], axis=2); np.fill_diagonal(d, np.inf)
        best = min(best, float(np.min(d.min(1) / eps)))
    return best

def search(pool, k, N, rng, extras):
    t0 = time.time(); starts = []; drawn = 0
    while len(starts) < 24:
        mp, mm = M.rand_motif(rng, N); drawn += 1
        if min_sep(mp, mm) >= k:
            g = M.gain(pool, mp, mm); starts.append((g[0], mp, mm, g[1], g[2]))
    for name, mp, mm in extras:
        s = min_sep(mp, mm); ok = s >= k
        P(f"    extra start {name}: min separation {s:.2f} eps -> {'admitted' if ok else 'rejected'}")
        if ok:
            g = M.gain(pool, mp, mm); starts.append((g[0], mp, mm, g[1], g[2]))
    starts.sort(key=lambda t: -t[0]); best = None; rejected = 0
    for st0 in starts[:3]:
        cur = st0
        for _ in range(30):
            p2 = cur[1] + rng.normal(0, 0.1, cur[1].shape); nr = np.linalg.norm(p2, axis=1); p2[nr > 1] /= nr[nr > 1][:, None]
            m2 = cur[2] * 10 ** rng.normal(0, 0.15, cur[2].shape)
            if min_sep(p2, m2) < k:
                rejected += 1; continue
            g2 = M.gain(pool, p2, m2)
            if g2[0] > cur[0]: cur = (g2[0], p2, m2, g2[1], g2[2])
        if best is None or cur[0] > best[0]: best = cur
    r = {"g": best[0], "P1": best[3], "P2": best[4], "pos": best[1].tolist(), "m": best[2].tolist(),
         "top_random": starts[0][0], "min_sep": min_sep(best[1], best[2]), "draws": drawn, "climb_rejected": rejected}
    P(f"  k {k} N {N}: best start g {starts[0][0]:+.4f}; after climbing {best[0]:+.4f} (P1 {best[3]:.4f}, P2 {best[4]:.4f}); "
      f"min sep {r['min_sep']:.2f} eps; draws {drawn} for 24; climb steps rejected by the guard {rejected}  [{time.time() - t0:.0f} s]")
    return r

def main():
    J = json.load(open(FJ)) if os.path.exists(FJ) else {}
    F = json.load(open(os.path.join(HERE, "mas3.json")))
    D1J = json.load(open(os.path.join(HERE, "..", "MAS1_mass_arrangement_search", "mas1_d1.json")))
    c = D1J["E0"]["cfg"]; m1p, m1m = np.array(c["pos"]), np.array(c["m"])
    P(f"MAS3 D1 run; {M.NPROC} workers; guard k = {KS}")
    # K3
    f8 = F["search"]["8"]; s8 = min_sep(np.array(f8["pos"]), np.array(f8["m"]))
    J["K3"] = {"frozen_N8_min_sep": s8, "pass": all(s8 < k for k in KS)}
    P(f"K3: frozen N 8 best min separation {s8:.2f} eps -> {'rejected at both k: PASS' if J['K3']['pass'] else 'ADMITTED: FAIL'}")
    if not J["K3"]["pass"]:
        dump(J); sys.exit(1)
    J.setdefault("search", {}); J.setdefault("graded", {}); J.setdefault("best", {})
    for k in KS:
        rng = np.random.default_rng([SEED, k])
        P(f"\n== k = {k}: search (proxy g = P(2) - P(1), lambda 0.1) ==")
        pool = None
        for N in NS:
            key = f"{k}|{N}"
            extras = [(f"frozen N {N} best", np.array(F["search"][str(N)]["pos"]), np.array(F["search"][str(N)]["m"]))]
            if N == 6: extras.append(("MAS1 motif", m1p, m1m))
            if key in J["search"]:
                # resume: replay this stage's draws so the generator stays where the full run would have it
                P(f"  k {k} N {N}: resumed (g {J['search'][key]['g']:+.4f}); its rng draws are not replayed: later stages of this k use a fresh stream"); continue
            if pool is None:
                pool = Pool(M.NPROC, initializer=d1._init, initargs=(np.zeros((1, 3)), np.ones(1), np.ones(1), 1.0, 1.0))
            J["search"][key] = search(pool, k, N, rng, extras); dump(J)
        if pool is not None:
            pool.close(); pool.join()
        P(f"\n== k = {k}: graded (MAS2 D3 peak search, lambda 0.1) ==")
        for N in NS:
            key = f"{k}|{N}"
            if key in J["graded"]:
                g = J["graded"][key]; P(f"  k {k} N {N}: resumed, step {g['step']:+.4f}, K2 {g['K2']:.4f}"); continue
            b = J["search"][key]; mp, mm = np.array(b["pos"]), np.array(b["m"])
            r1 = M.graded(f"k {k} N {N} lambda 0.1 D 1", mp, mm, 0.1, 1); r2 = M.graded(f"k {k} N {N} lambda 0.1 D 2", mp, mm, 0.1, 2)
            k2 = abs(r2["A"] - b["P2"]); ok = r1["Q4_pass"] and r1["Q7_pass"] and r2["Q4_pass"] and r2["Q7_pass"] and k2 <= 0.02
            J["graded"][key] = {"A1": r1["A"], "A2": r2["A"], "step": r2["A"] - r1["A"], "K2": k2, "evaluable": ok, "rows": [r1, r2]}
            P(f"  k {k} N {N}: graded step {r2['A'] - r1['A']:+.4f}; K2 |A - P| {k2:.4f} {'PASS' if k2 <= 0.02 else 'FAIL'}; "
              f"row {'EVALUABLE' if ok else 'NOT EVALUABLE'}"); dump(J)
        Nb = max(NS, key=lambda n: J["search"][f"{k}|{n}"]["g"]); gb = J["graded"][f"{k}|{Nb}"]
        bk = J["best"].get(str(k), {"N": Nb})
        s1 = gb["step"]
        if not gb["evaluable"]:
            word = "NOT EVALUABLE"
        elif s1 < LINE:
            word = "NO FASTER MOTIF FOUND"
        else:
            if "A3" not in bk:
                b = J["search"][f"{k}|{Nb}"]
                r3 = M.graded(f"k {k} best N {Nb} lambda 0.1 D 3", np.array(b["pos"]), np.array(b["m"]), 0.1, 3)
                bk.update(A3=r3["A"], row3=r3); J["best"][str(k)] = bk; dump(J)
            r3 = bk["row3"]; s2 = r3["A"] - gb["A2"]; bk["step2"] = s2
            word = ("NOT EVALUABLE" if not (r3["Q4_pass"] and r3["Q7_pass"]) else
                    ("FASTER MOTIF FOUND" if s2 >= LINE else "NO FASTER MOTIF FOUND"))
        bk.update(N=Nb, step1=s1, word=word); J["best"][str(k)] = bk
        P(f"\n  k {k}: overall best N {Nb} (proxy g {J['search'][f'{k}|{Nb}']['g']:+.4f}); graded step 1->2 {s1:+.4f}"
          + (f", 2->3 {bk['step2']:+.4f} (A3 {bk['A3']:.4f})" if "step2" in bk else " (depth 3 not run: step < 0.64)")
          + f" -> {word}"); dump(J)
    w = [J["best"][str(k)]["word"] for k in KS]
    if len(KS) == 2:
        J["word"] = w[0] if w[0] == w[1] else "DEPENDS ON THE GUARD"
        P(f"\nD1 WORD: {J['word']}  (k 5: {w[0]}; k 3: {w[1]}; line {LINE} both steps)")
    else:
        P(f"\nk {KS[0]} word: {w[0]} (the D1 word combines both k: mas3_d1_word.py)")
    P("Per-N graded steps: " + "; ".join(f"k {k}: " + ", ".join(f"N {N} {J['graded'][f'{k}|{N}']['step']:+.4f}"
                                                                   + ("" if J['graded'][f'{k}|{N}']['evaluable'] else " (NE)") for N in NS) for k in KS))
    dump(J)

if __name__ == "__main__":
    main()
