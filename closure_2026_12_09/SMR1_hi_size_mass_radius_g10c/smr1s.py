#!/usr/bin/env python3
"""
SMR1 part S / smr1s.py -- the symmetric convention: HUDs and SPARC both graded at R_out = 3 R_HI.
Frozen in FROZEN_CRITERIA_S.md (131091c5c8) before any number.  Helpers are SMR1's (smr1.py).
Run:  python3 -B smr1s.py  |  python3 -B smr1s.py --mutate  (plants the record radii; exit 1 when it bites)
No network.  No gate word.  kappa = 1/2 and 5.41 FITTED.
"""
import os, sys, math, json, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import smr1 as M                         # noqa: E402

MUT = "--mutate" in sys.argv
SUF = "_MUTATE" if MUT else ""
NR, NQ = 300, 300
SIG = 0.06
OUT = []
G, MSUN, KPC = M.K.G, M.K.MSUN, M.K.KPC


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


def main():
    t0 = time.time()
    A, H = M.hud_rows()
    S, faint, gasr = M.sparc_rows()
    SPC = M.K.load_sparc_cat()
    sp = [s for s in S if s["RHI"] > 0 and s["MHI"] > 0]
    cS = float(np.median([s["R"] / s["RHI"] for s in sp]))
    nmiss = 0
    for s in S:
        if s["RHI"] > 0:
            s["R3"] = 3.0 * s["RHI"]
        else:
            s["R3"] = 3.0 * s["R"] / cS
            nmiss += 1
        s["q_sym"] = s["q"] * (s["R"] / s["R3"]) ** 2
        c = SPC[s["name"]]
        Mb = (0.5 * c["L36"] + 1.33 * c["MHI"]) * 1e9
        s["q_pm"] = G * Mb * MSUN / (s["R3"] * KPC) ** 2 / (M.FEXT * M.A0C)
        s["q_rec"] = s["q"]
    for x in H:
        x["q_P"] = x["q3"] * (x["rh"] / x["RHI_w16"]) ** 2
        x["q_S1"] = x["q3"] * (x["rh"] / x["RHI"]) ** 2
        x["q_L"] = x["q3"] * (3 * x["rh"] / (cS * x["RHI_w16"])) ** 2
    P("=" * 100)
    P("SMR1 part S -- symmetric convention: HUDs and SPARC both at R_out = 3 R_HI  %s" % ("MUTANT" if MUT else ""))
    P("=" * 100)
    P("   n105 %d  SPARC %d (no RHI: %d, placed at 3 R_S/c_S, c_S %.4f)  faint %d  gas-rich %d"
      % (len(H), len(S), nmiss, cS, len(faint), len(gasr)))
    P("   SPARC q median: committed (R_S) %.4f ; symmetric primary (3 RHI) %.4f ; point-mass secondary %.4f"
      % (np.median([s["q_rec"] for s in S]), np.median([s["q_sym"] for s in S]), np.median([s["q_pm"] for s in S])))
    P("   HUD q median: route P %.4f ; S1 %.4f ; record 3 rh %.4f"
      % (np.median([x["q_P"] for x in H]), np.median([x["q_S1"] for x in H]), np.median([x["q3"] for x in H])))

    idx = {x["name"]: i for i, x in enumerate(S)}
    fi = np.array([idx[x["name"]] for x in faint])
    gi = np.array([idx[x["name"]] for x in gasr])
    NUM = dict(lane="SMR1 part S", mutant=MUT, c_S=cS, n_no_RHI=nmiss, central={}, mc={}, controls={})

    def masks(foot, qa):
        ci = M.cis(foot, S, faint, gasr)
        _, Da, nua = M.arr(S, "q", foot)
        _, Df, nuf = M.arr(faint, "q", foot)
        _, Dg, nug = M.arr(gasr, "q", foot)
        return M.sparc_mask(qa, Da, nua, qa[fi], Df, nuf, qa[gi], Dg, nug, ci)

    def central(foot, hkey, skey):
        qa = np.array([s[skey] for s in S])
        SM = masks(foot, qa)
        _, Dh, nuh = M.arr(H, "q3", foot)
        qh = np.array([x[hkey] for x in H])
        r = M.scan105(qh, Dh, nuh, SM)
        r["sparc_feasible"] = int(sum(int(m[0].sum()) for m in SM))
        return r

    # ---------- controls (routes P and L with SPARC at its committed radius; K1)
    for foot in ("canonical", "alt"):
        for lab, hk in (("P", "q_P"), ("L", "q_L"), ("K1", "q3")):
            r = central(foot, hk, "q_rec")
            NUM["controls"]["%s|%s" % (foot, lab)] = dict(feasible=r["feasible"], best105=r["best105"])
    c = NUM["controls"]
    ok = (c["canonical|P"]["feasible"] == 3043 and c["alt|P"]["feasible"] == 2934
          and c["canonical|L"]["feasible"] == 0 and c["alt|L"]["feasible"] == 0
          and c["canonical|K1"]["feasible"] == 0 and round(c["canonical|K1"]["best105"], 3) == -0.566)
    P()
    P("CONTROLS %s  P can %d alt %d ; L can %d alt %d ; K1 can %d (best105 %+.4f)"
      % (ok, c["canonical|P"]["feasible"], c["alt|P"]["feasible"], c["canonical|L"]["feasible"],
         c["alt|L"]["feasible"], c["canonical|K1"]["feasible"], c["canonical|K1"]["best105"]))
    if not ok:
        P("HARNESS BROKEN -> NOT EVALUABLE")
        json.dump(NUM, open(os.path.join(HERE, "numbers_S%s.json" % SUF), "w"), indent=1, default=float)
        open(os.path.join(HERE, "smr1s%s.out" % SUF), "w").write("\n".join(OUT) + "\n")
        sys.exit(2)

    # ---------- symmetric routes
    if MUT:
        ROUTES = [("SYM primary (MUTANT: record radii)", "q3", "q_rec")]
    else:
        ROUTES = [("SYM primary: HUD raw W16, SPARC scaled", "q_P", "q_sym"),
                  ("SYM S1: HUD calibrated, SPARC scaled", "q_S1", "q_sym"),
                  ("SYM PM: HUD raw W16, SPARC point mass", "q_P", "q_pm")]
    P()
    for foot in ("canonical", "alt"):
        for lab, hk, sk in ROUTES:
            r = central(foot, hk, sk)
            b = r["best_loss"]
            NUM["central"]["%s|%s" % (foot, lab)] = r
            P("   %-9s %-40s SPARC-feasible %5d  feasible %5d  best105 %+.3f  bestloss 105 %+.3f faint %+.3f "
              "gas %+.3f all %+.3f rms %.4f"
              % (foot, lab, r["sparc_feasible"], r["feasible"], r["best105"], b[4], b[5], b[6], b[7], b[8]))

    # ---------- Monte Carlo on both samples
    P()
    for foot in ("canonical", "alt"):
        for lab, hk, sk in ROUTES[:2] if not MUT else ROUTES:
            _, Dh, nuh = M.arr(H, "q3", foot)
            qh = np.array([x[hk] for x in H])
            qa = np.array([s[sk] for s in S])
            sq = np.array([x["sq"] for x in H])
            sa = np.array([s["sq"] for s in S])
            res = {}
            for kind, seed, N in (("R", 20261211, NR), ("Q", 20261212, NQ)):
                rng = np.random.default_rng(seed)
                npass = nsp = 0
                for _ in range(N):
                    if MUT:
                        dh, ds = 0.0, 0.0
                    else:
                        dh = rng.normal(0, SIG, len(qh))
                        ds = rng.normal(0, SIG, len(qa))
                    qhd = qh * 10 ** (-2 * dh)
                    qad = qa * 10 ** (-2 * ds)
                    if kind == "Q":
                        qhd = qhd * 10 ** (rng.normal(0, 1, len(qh)) * sq)
                        qad = qad * 10 ** (rng.normal(0, 1, len(qa)) * sa)
                    SM = masks(foot, qad)
                    nsp += any(m[0].any() for m in SM)
                    npass += M.scan105(qhd, Dh, nuh, SM, full=False)["feasible"] > 0
                res[kind] = (npass, nsp, N)
            feas = NUM["central"]["%s|%s" % (foot, lab)]["feasible"]
            f_R = res["R"][0] / NR
            f_Q = res["Q"][0] / NQ
            w = M.word(feas, f_R)
            tag = "ROBUST" if f_Q >= 0.5 else "FRAGILE"
            NUM["mc"]["%s|%s" % (foot, lab)] = dict(feasible=feas, pass_R=res["R"][0], sparc_ok_R=res["R"][1],
                                                     pass_Q=res["Q"][0], sparc_ok_Q=res["Q"][1],
                                                     f_R=f_R, f_Q=f_Q, word=w, tag=tag)
            P("MC %-9s %-40s feasible %5d  f_R %.3f (%d/%d; SPARC ok %d)  f_Q %.3f (%d/%d; SPARC ok %d) -> %s, %s  [%.0fs]"
              % (foot, lab, feas, f_R, res["R"][0], NR, res["R"][1], f_Q, res["Q"][0], NQ, res["Q"][1], w, tag,
                 time.time() - t0))
    P()
    for foot in ("canonical", "alt"):
        m = NUM["mc"]["%s|%s" % (foot, ROUTES[0][0])]
        cen = NUM["central"]["%s|%s" % (foot, ROUTES[0][0])]
        P("WORD %-9s symmetric 3 R_HI: SPARC-feasible %d ; G10c %s, %s [feasible %d, f_R %.3f, f_Q %.3f]"
          % (foot, cen["sparc_feasible"], m["word"], m["tag"], m["feasible"], m["f_R"], m["f_Q"]))
    P("Information only. The record's G10c word is Carl's decision. kappa = 1/2, 5.41 FITTED.")
    NUM["word"] = {f: NUM["mc"]["%s|%s" % (f, ROUTES[0][0])]["word"] for f in ("canonical", "alt")}
    json.dump(NUM, open(os.path.join(HERE, "numbers_S%s.json" % SUF), "w"), indent=1, default=float)
    open(os.path.join(HERE, "smr1s%s.out" % SUF), "w").write("\n".join(OUT) + "\n")
    if MUT:
        bites = all(NUM["central"]["%s|%s" % (f, ROUTES[0][0])]["feasible"] == 0 and NUM["word"][f] == "FAILS"
                    for f in ("canonical", "alt"))
        P("MUTANT %s" % ("BITES" if bites else "DOES NOT BITE"))
        sys.exit(1 if bites else 0)


if __name__ == "__main__":
    main()
