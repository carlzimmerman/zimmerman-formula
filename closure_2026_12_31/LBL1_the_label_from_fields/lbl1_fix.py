#!/usr/bin/env python3
"""LBL1, repair of 1 January 2027. The frozen page says: P_k is the climb out of the calm charge OF KIND k, and v_k the round speed of its own pull. For the cluster lbl1.py took them from its settled AND its loose charge (which is of no kind): at 500 kpc 1.16 million (km/s)^2 in place of 0.21 million. So the cluster seemed to hold bits that it does not hold. Found by setting the program beside LBL3, written blind. This file puts the two rows right; nothing else changes. SFW1, NSC1 and WDS1 use lbl1.py and had the same fault.
    import lbl1_fix                                                     before a run
    python3 -B lbl1_fix.py run LANE SET GAL ORB DRAW OUT.json          LANE: lbl1 (shapes to l = 6), sfw1, nsc1
    python3 -B lbl1_fix.py table | grade"""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.join(HERE, ".."); DATA = os.path.join(UP, "..", "_external_data"); sys.path[:0] = [HERE, os.path.join(UP, "SFW1_the_stars_say_which_piece"), os.path.join(UP, "NSC1_no_stars_no_calm_charge")]; sys.dont_write_bytecode = True
import numpy as np, lbl1 as L
_old = L.cluster
def cluster(lib, S):
    lR, T = _old(lib, S); R = np.exp(lR); T[12] = L.cum(L.A0*T[2]*R, lR, True); T[13] = L.A0*np.vectorize(lib.fEh)(T[2]); return lR, T      # T[2]: pull of the settled charge over a0
L.cluster = cluster
GR = dict(lm=6, ns=256, nth=16)
if __name__ == "__main__":
    a = sys.argv
    if a[1:2] == ["run"]:
        if a[2] == "lbl1":
            old = L.Sim.__init__
            def new(s, *z, **k): old(s, *z, **k); s.lf = 6
            L.Sim.__init__ = new
        elif a[2] == "sfw1": import sfw1
        elif a[2] == "nsc1": import nsc1
        else: sys.exit(__doc__)
        r = L.run(a[3], a[4], a[5], 10000, int(a[6]), rule="place_t", grid=GR, snap=a[7][:-5]); r["rule"] = f"{a[2]}, place_t, shapes to l = 6, the cluster's climb from its settled charge alone"
        json.dump(r, open(a[7]+".tmp", "w")); os.replace(a[7]+".tmp", a[7])
    elif a[1:2] == ["table"]:
        b = L.lib(**GR); lR, T = cluster(b, "P"); _, U = _old(b, "P"); print("R in kpc | climb out of the cluster's calm charge, (km/s)^2: as it was, put right | round speed of its own pull, km/s: as it was, put right")
        for R in (100, 200, 300, 500, 800, 1000, 1500): f = lambda q, k: np.interp(np.log(R), lR, q[k]); print(f"{R:5d} | {f(U, 12):9.0f} {f(T, 12):9.0f} | {math.sqrt(R*f(U, 13)):5.0f} {math.sqrt(R*f(T, 13)):5.0f}")
    elif a[1:2] == ["grade"]:
        X = lambda f: os.path.exists(os.path.join(DATA, f)); J = lambda f: json.load(open(os.path.join(DATA, f)))["out"]; m = lambda o, i: np.mean([u["all"][i] for u in o[-5:]])
        print("Cluster runs again with the cluster's climb put right: mass over the lone galaxy (RULES.md's, same draw), dex, mean of the last five outputs: 4/3 Re, 10, 30, 100, 300 kpc | end: galaxy's, cluster's, broken. Lines -0.035 to +0.045 on 4/3 Re. Alt, set P. No vote. Information only; adopts nothing; kappa = 1/2, 5.41, L* FITTED; footings never pooled")
        for n, t, old in (("lbl1", "LBL1, the field rule", "lbl1/runs_l6/L6_{g}_{o}_d{d}_place_t.json"), ("sfw1", "SFW1, the stars' frame", "sfw1/runs/P_{g}_{o}_d{d}_stars.json"), ("nsc1", "NSC1, the stars' reach", "nsc1/runs/P_{g}_{o}_d{d}_reach.json")):
            for g, o in (("3e10", "round500"), ("1e11", "o1000_150"), ("1e11", "round500"), ("3e10", "o1000_150")):
                for d in (1, 2):
                    b = f"lbl1/runs/P_{g}_alone_d{d}_orig.json"; b = b if X(b) else f"wds1/runs/P_{g}_alone_d{d}_orig.json"
                    for w, f in (("put right", f"wds1/runs_fix/{n}_P_{g}_{o}_d{d}.json"), ("as it was", old.format(g=g, o=o, d=d))):
                        if not (X(f) and X(b) and X(f"wds1/runs_fix/{n}_P_{g}_{o}_d{d}.json")): continue
                        r, q = J(f), J(b); z = [math.log10(m(r, i)/m(q, i)) for i in range(5)]; e = r[-1]["share"]; print(f"  {t:23s} {g} {o:9s} draw {d} {w}: "+" ".join(f"{v:+.3f}" for v in z)+f" | {e[0]:.3f} {e[1]:.3f} {e[2]:.3f} | {'inside' if -.035 <= z[0] <= .045 else 'OUTSIDE'}")
    else: sys.exit(__doc__)
