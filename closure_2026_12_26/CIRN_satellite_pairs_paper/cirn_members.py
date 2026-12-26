"""CIRN, after the second reading of the draft, no vote: turning discs "by motions only", for true satellites only.
In the second program every companion seen near a big galaxy was made to turn, also one that only seems near, because on the real sky the two cannot be told apart. So its limit holds for a pattern shared by all companions seen, not for discs of satellites. Here, in the simulated skies, only the companions that belong to the halo of the big galaxy turn, the same ones that the first way sets on a disc ("mine" in cir1_sky.py, claim_a). Places and speeds stay. For a random axis two turned companions at angle a from exactly opposite move against each other with chance 1 - a/180, a turned one and one that is not with chance 1/2, two that are not as in the sky itself. So no random draw is needed.
python3 -B -W ignore cirn_members.py um|tng AXIS     one sky from one side (AXIS 0, 1, 2) -> sums in the scratch folder given as third argument
python3 -B -W ignore cirn_members.py all SCRATCH     puts them together -> cirn_members.json
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys, json, time; sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); L_ = os.path.join(H, "..", "CIR1_do_companions_circle"); sys.path.insert(0, L_)
import numpy as np
from cir1_lib import *
BINS = ((0, 8), (0, 15), (15, 30), (30, 60), (60, 120), (120, 150), (150, 180)); SETS = {"claim": CUT["claim"], "wide": CUT["wide"], "wide 150": {**CUT["wide"], "R": (20., 150.)}}
if sys.argv[1] != "all":
    import cir1_sky as K
    w, ax, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]; t0 = time.time(); Q = K.sky(w, ax); m, up = Q["m"], Q["up"]; N = {s: np.zeros((len(BINS), 5)) for s in SETS}; hosts = {s: 0 for s in SETS}      # pairs, both true, one true, against in the sky, against if the true ones turn
    for i, l, x, R, dv in K.around(Q, np.where((m > 10.) & (m < 11.6))[0], 500., 1500.):
        if not lone(m[i], l, R, dv, m, SETS["wide"]): continue
        for s, c in SETS.items():
            k = comps(m[i], l, R, dv, m, c)
            if k.sum() < 2: continue
            op, sg, a, b = pairs(x[k], dv[k]); mine = up[l[k]] == up[i]; two, one = mine[a] & mine[b], mine[a] ^ mine[b]; ag = sg < 0; ex = np.where(two, 1 - op / 180, np.where(one, .5, ag)); hosts[s] += 1
            for j, (lo, hi) in enumerate(BINS): q = (op >= lo) & (op < hi); N[s][j] += q.sum(), two[q].sum(), one[q].sum(), ag[q].sum(), ex[q].sum()
    json.dump(dict(N={s: v.tolist() for s, v in N.items()}, hosts=hosts), open(os.path.join(out, "members_%s_%d.json" % (w, ax)), "w")); print(w, ax, hosts, "%.0fs" % (time.time() - t0))
else:
    F = json.load(open(os.path.join(L_, "cir1_forecast.json"))); A = json.load(open(os.path.join(L_, "cir1_read_A.json"))); Z = json.load(open(os.path.join(H, "cirn_second_limits.json"))); J = {}
    real = {"claim": A["claim, new pairs"]["0-8"], "wide": A["wide, new pairs"]["D"], "wide 150": Z["150 kpc"]["D"]}
    for w in ("um", "tng"):
        P = [json.load(open(os.path.join(sys.argv[2], "members_%s_%d.json" % (w, a)))) for a in range(3)]
        for s in SETS:
            N = sum(np.array(p["N"][s]) for p in P); sh = N[:, 1:] / N[:, :1]; v, e, n = real[s]; t = e if s == "claim" else float(np.hypot(e, .006)); val = lambda c: sh[0, c] if s == "claim" else sh[1, c] - sh[4, c]; b, f = val(2), val(3)
            r = J.setdefault(s, {})[w] = dict(pairs=int(N[0 if s == "claim" else 1, 0]), both_true=sh[0 if s == "claim" else 1, 0], one_true=sh[0 if s == "claim" else 1, 1], base=b, full=f, limit=(v + 1.645 * t - b) / (f - b), best=(v - b) / (f - b), quarter=.25 * f + .75 * b, away=(.25 * f + .75 * b - v) / t, by_angle=dict(sky=sh[1:, 2].tolist(), quarter=(.25 * sh[1:, 3] + .75 * sh[1:, 2]).tolist(), both_true=sh[1:, 0].tolist()))
            print("%-9s %-4s %6d pairs near opposite, both true satellites %.2f, one %.2f | in the sky %+.3f, all true satellites turned %+.3f | real %+.3f +- %.3f: best %.1f, below %.1f in 100; one galaxy in four %.3f, %.1f errors away" % (s, w, r["pairs"], r["both_true"], r["one_true"], b, f, v, t, 100 * r["best"], 100 * r["limit"], r["quarter"], r["away"]))
    print("one galaxy in four, by angle (0-15, 15-30, 30-60, 60-120, 120-150, 150-180), UniverseMachine: " + " ".join("%.3f" % q for q in J["wide"]["um"]["by_angle"]["quarter"]))
    json.dump(J, open(os.path.join(H, "cirn_members.json"), "w"), indent=1); print("CIRN; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
