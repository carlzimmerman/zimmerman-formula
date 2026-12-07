# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA12 departure D1 (POST RESULT, DEPARTURE_D1_T6_POINTWISE.md): T6 replaced by a pointwise curve-response check, then the
Monte Carlo for T2-passing rows if every check passes.  Reuses pa12.py (stages CONTROLS / TRUST / Z read from cache/).
    python3 -I -B pa12_d1.py      -> cache/D1_T6.json, cache/MC.json, pa12_d1_A.out / pa12_d1_A.json
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import os, sys, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.argv = [sys.argv[0], "NONE"]
import numpy as np
from multiprocessing import Pool
import pa12 as Q
NM, GAL, I50, LINE, ROWS = Q.NM, Q.GAL, Q.I50, Q.LINE, Q.ROWS

def S_point(ra, rb):
    """RMS over all half-A points (OK at Upsilon 0.5) of |log10 g_pred(a) - log10 g_pred(b)|, g_pred = g_baryon + g_halo."""
    d = []
    for nm, a, b in zip(NM, ra, rb):
        q = GAL[nm]; ok = q["OK"][:, I50]; gb = q["GB"][:, I50]
        d.append((np.log10(gb + a["g"][0][:, 0]) - np.log10(gb + b["g"][0][:, 0]))[ok])
    d = np.concatenate(d); return float(math.sqrt(np.mean(d ** 2))), int(d.size)

OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))

if __name__ == "__main__":
    POOL = Pool(8)
    def run(args): return POOL.map(Q.Jw, args, chunksize=1)
    def rowargs(s0w, dls, Ul=None):
        return [(nm, s0w, sh, cw, resp, dls[i] if isinstance(dls, dict) else dls, Ul, None, 1.0, 0.0, 0.0) for i, nm in enumerate(NM)
                for sh, cw, resp in [ROWARG]]
    P(Q.BAN); P("PA12 D1 (POST RESULT): pointwise T6, then Monte Carlo if trusted. Not blind (DEPARTURE_D1_T6_POINTWISE.md).")
    C = Q.stage("CONTROLS", lambda: (_ for _ in ()).throw(RuntimeError("CONTROLS cache missing")))
    TR = Q.stage("TRUST", lambda: (_ for _ in ()).throw(RuntimeError("TRUST cache missing")))
    Z = Q.stage("Z", lambda: (_ for _ in ()).throw(RuntimeError("Z cache missing")))

    def s_d1():
        global ROWARG
        ROWARG = ("M", "Du", "none")
        base = run(rowargs(Q.SETS["DS2"], [(0.0, 0.0)], Ul=[0.5])); x10 = run(rowargs((30.0, 200.0), [(0.0, 0.0)], Ul=[0.5]))
        S, n = S_point(x10, base); Sm, _ = S_point(base, base)
        return dict(S=S, n_points=n, passes=bool(S >= 0.03), MUTATE_sigma_x1_S=Sm, MUTATE_fails=bool(not (Sm >= 0.03)),
                    unsolved_base=int(sum((r["status"] >= 2).sum() for r in base)), unsolved_x10=int(sum((r["status"] >= 2).sum() for r in x10)))
    D1 = Q.stage("D1_T6", s_d1)
    T2row = {f"{s}|{sh}-{cw}|{resp}": Z[f"{s}|{sh}-{cw}|{resp}"]["conv"]["frac_solved"] >= 0.99 for s, sh, cw, resp in ROWS}
    old6 = Z["T6_sigma_x10"]
    P(f"old T6 (frozen): sigma x 10 moves free-Upsilon rms {old6['base']:.4f} -> {old6['rms']:.4f} ({100*old6['rel_move']:.1f} %), rule >= 5 %: FAIL")
    P(f"new T6 (D1): S = {D1['S']:.4f} dex over {D1['n_points']} half-A points (rule >= 0.03): {'PASS' if D1['passes'] else 'FAIL'}; "
      f"MUTATE sigma x 1: S = {D1['MUTATE_sigma_x1_S']:.4f} -> {'fails as it must' if D1['MUTATE_fails'] else 'DOES NOT FAIL'}; unsolved base {D1['unsolved_base']}, x10 {D1['unsolved_x10']} of 89")
    others = Z["T6_c_plus_0.3"]["bites"] and Z["T6_abundance_plus_0.3"]["bites"]
    trusted = bool(C["S1_pass"] and C["S2_pass"] and TR["T1"] and any(T2row.values()) and TR["T3_all"] and TR["T4"] and TR["T5"] and others and D1["passes"] and D1["MUTATE_fails"])
    P(f"trusted under D1 (S1, S2, T1, T2 on >= 1 row, T3, T4, T5, c / abundance twins, pointwise T6): {trusted}")

    MC = None
    if trusted:
        def s_MC():
            global ROWARG
            r = {}; DLS = Q.P7.draws(NM, 20, 7000)
            for s, sh, cw, resp in ROWS:
                k = f"{s}|{sh}-{cw}|{resp}"
                if not T2row[k]: continue
                ROWARG = (sh, cw, resp)
                res = run(rowargs(Q.SETS[s], {gi: [(DLS[d][0][gi], DLS[d][1][gi]) for d in range(20)] for gi in range(len(NM))}))
                gs = [Q.gstar(NM, {nm: x["g"][di] for nm, x in zip(NM, res)}) for di in range(20)]
                rm = np.array([g["rms"] for g in gs]); rx = np.array([g["rms_fixed"] for g in gs]); um = np.array([g["U"] for g in gs])
                r[k] = dict(rms_med=float(np.median(rm)), p16=float(np.percentile(rm, 16)), p84=float(np.percentile(rm, 84)), U_med=float(np.median(um)),
                            fixed_med=float(np.median(rx)), fixed_p16=float(np.percentile(rx, 16)), fixed_p84=float(np.percentile(rx, 84)),
                            frac_pass=float(np.mean([g["gate"] for g in gs])), frac_pass_free_only=float(np.mean([g["gate_free"] for g in gs])),
                            word=("PASSES" if (np.median(rm) <= LINE and 0.5 <= np.median(um) <= 0.8 and np.median(rx) <= LINE) else "FAILS"),
                            conv={kk: v for kk, v in Q.conv(res).items() if kk != "unsolved_gals"})
                print("MC", k, r[k], flush=True)
            return r
        MC = Q.stage("MC", s_MC)
    P("row | T2 solved % | Z free rms U | Z fixed rms | Z word G* | MC med free [16,84] U | MC med fixed [16,84] | MC pass frac (G* / free only) | MC solved % | MC word")
    words = {}
    for s, sh, cw, resp in ROWS:
        k = f"{s}|{sh}-{cw}|{resp}"; z = Z[k]; m = MC.get(k) if MC else None
        ev = trusted and T2row[k] and (m is not None and m["conv"]["frac_solved"] >= 0.99)
        wz = z["Z"]["word"] if ev else "NOT EVALUABLE"; wm = m["word"] if ev else "NOT EVALUABLE"; words[k] = (wz, wm)
        ms = (f"{m['rms_med']:.4f} [{m['p16']:.4f},{m['p84']:.4f}] {m['U_med']:.2f} | {m['fixed_med']:.4f} [{m['fixed_p16']:.4f},{m['fixed_p84']:.4f}] | "
              f"{m['frac_pass']:.2f} / {m['frac_pass_free_only']:.2f} | {100*m['conv']['frac_solved']:.2f}") if m else "not run | - | - | -"
        P(f"{k} | {100*z['conv']['frac_solved']:.2f} | {z['Z']['rms']:.4f} {z['Z']['U']:.2f} | {z['Z']['rms_fixed']:.4f} | {wz} | {ms} | {wm}")
    if not trusted: cls = "NOT EVALUABLE (grader not trusted)"
    elif any(w == ("PASSES", "PASSES") for w in words.values()): cls = "DS PASSES ON HALF A"
    elif all(w[0] == "NOT EVALUABLE" for w in words.values()): cls = "NOT EVALUABLE"
    else: cls = "NO REGISTERED DS ROW PASSES ON HALF A"
    P(f"CLASS WORD under D1 (both footings; halo rows use no a0): {cls}  [frozen word without D1: NOT EVALUABLE (grader not trusted)]")
    json.dump(dict(banner=Q.BAN, D1_T6=D1, old_T6=old6, trusted_D1=trusted, MC=MC, words=words, class_word_D1=cls), open("pa12_d1_A.json", "w"), indent=1)
    open("pa12_d1_A.out", "w").write("\n".join(OUT) + "\n")
