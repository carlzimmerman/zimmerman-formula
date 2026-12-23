#!/usr/bin/env python3
"""LDR3 how much of the law's lead rests on the LEVEL of the halos and how much on the slope (post hoc; asked by the second program). The halos' level gets a wider error; the law's level range is kept or freed. python3 -B ldr3_level.py [names] -> ldr3_level.out. z <sample>: the line with a term in redshift, by splitting hosts at their median redshift at equal star mass. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
import sys
if len(sys.argv) > 2 and sys.argv[1] == "z":
    from ldr3_line import *; nm = sys.argv[2]; S = real(nm, True); k = np.bincount(S["i"], minlength=len(S["lm"])) > 0; p = np.polyfit(S["lm"][k] - 11, S["z"][k], 2); far = S["z"] > np.polyval(p, S["lm"] - 11); L = {f: heldln(S, f, nb=0)[0] for f in FT}
    for lab, u in (("nearer", ~far), ("farther", far)):
        X = dict(S); X["ok"] = S["ok"] & u; q = u[S["i"]]; [X.__setitem__(x, S[x][q]) for x in ("i", "R", "dv", "dl")]; X = ready(X); v = {f: line3(X, L[f], f, nm, nb=30) for f in FT}; print(f"{nm} {lab:8s} hosts {int((u & k).sum()):5d} mean z {S['z'][u & k].mean():.3f} " + " ".join(f"[{f}] level {np.exp(w[0, 0]):.2f} +- {w[1:, 0].std():.2f} slope {w[0, 1]:+.2f} +- {w[1:, 1].std():.2f}" for f, w in v.items()), flush=True)
elif __name__ == "__main__":
    from ldr3_fc3 import *; import ldr3_fair as F, ldr3_judge as J; nm = sys.argv[1] if len(sys.argv) > 1 else "BCD"
    def go(y, C, f, sl, lo, hi): F.LO, F.HI = np.log(lo), np.log(hi); r = {s: fair(y, C, f, sh=0., sl=sl, line=l) for s, l in SRC.items()}; F.LO, F.HI = J.LO, J.HI; return r
    for f in FT:
        y, C = data(nm, f)
        for lab, sl, lo, hi in (("halo level to 15 per cent (rule A2)", .15, .65, 1.05), ("halo level to 30 per cent", .30, .65, 1.05), ("both levels free: slope alone", 3., .2, 3.)):
            r = go(y, C, f, sl, lo, hi); D = {s: j["D"] for s, j in r.items()}; w = min(D, key=D.get); print(f"[{f}] {'+'.join(nm)} {lab:38s} law {r[w]['law']:.1f} at {r[w]['level']:.2f}; lead over UniverseMachine {D['UniverseMachine']:+.1f}; smallest lead {D[w]:+.1f} ({w}, p {r[w]['ph']:.3f}); ahead by 9 of {sum(d >= 9 for d in D.values())}, ahead of {sum(d > 0 for d in D.values())} of 13", flush=True)
