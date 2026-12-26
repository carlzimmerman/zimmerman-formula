"""CIRN: two looks made for the paper, after CIR1's readings; no word hangs on them. Rules, lists and skies are CIR1's own.
1. Inside 150 kpc, where the 2014 claim was made: D (share against at 0-15 degrees less the share at 60-120) with the wide form's speeds, real and simulated, and with turning discs planted: how many galaxies can have one there?
2. Companions as bright as those of 2014: D for pairs with both companions above 10^9 and above 10^9.5 suns.
python3 -B cirn_extra.py real | um AXIS | tng AXIS | table
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys, json, time; sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); L_ = os.path.join(H, "..", "CIR1_do_companions_circle"); sys.path.insert(0, L_)
import numpy as np
from cir1_lib import *
import cir1_rules as RU
O = os.path.join(X, "cirn"); os.makedirs(O, exist_ok=True); IN = {**CUT["wide"], "R": (20., 150.)}; md = sys.argv[1]; t0 = time.time(); f = lambda q: "%+.3f +- %.3f (%d)" % tuple(q)
def D(T, k, patch=True, nb=500): a = T[:, 1]; hit = T[:, 2] < 0; return share(T[:, 0], T[:, 5] if patch else None, hit, k & (a < 15), nb=nb, minus=k & (a >= 60) & (a < 120))
def near(T, k, patch=True, nb=500): return share(T[:, 0], T[:, 5] if patch else None, T[:, 2] < 0, k & (T[:, 1] < 8), nb=nb)
if md == "real":
    import cir1; J = {}; T = cir1.table_a("wide", R=(20., 150.)); new = T[:, 4] == 0; J["inside 150, new"] = D(T, new); J["inside 150, all"] = D(T, new | True); J["inside 150, new, within 8"] = near(T, new); J["inside 150, new, right angles"] = int((new & (T[:, 1] >= 60) & (T[:, 1] < 120)).sum())
    print("inside 150 kpc, speeds to 400 km/s, z to 0.08: D new pairs", f(J["inside 150, new"]), "against", J["inside 150, new, right angles"], "at right angles | all pairs", f(J["inside 150, all"]), "| within 8 degrees, against, new", f(J["inside 150, new, within 8"]), flush=True)
    W = cir1.table_a("wide"); L = cir1.list_a(); m = np.where(np.isfinite(L["m"]), L["m"], 0); lo = np.minimum(m[W[:, 6].astype(int)], m[W[:, 7].astype(int)]); new = W[:, 4] == 0
    for c in (9., 9.5): J["both above %g" % c] = D(W, new & (lo > c)); J["both above %g, right angles" % c] = int((new & (lo > c) & (W[:, 1] >= 60) & (W[:, 1] < 120)).sum()); print("wide form, both companions above 10^%g suns: D new pairs" % c, f(J["both above %g" % c]), "against", J["both above %g, right angles" % c], "at right angles", flush=True)
    A = cir1.table_a("claim"); k = (A[:, 4] == 0) & (A[:, 1] < 8); u, n = np.unique(A[k, 0], return_counts=True); J["claim, new pairs, galaxies"] = [int(k.sum()), int((A[k, 2] < 0).sum()), len(u), int(n.max())]; print("claim's rules: %d new pairs, %d against, round %d galaxies, at most %d pairs each" % tuple(J["claim, new pairs, galaxies"])); json.dump(J, open(os.path.join(H, "cirn_extra_real.json"), "w"))
elif md in ("um", "tng"):
    import cir1_sky as K; ax = int(sys.argv[2]); T = K.claim_a(K.sky(md, ax), IN, plant=md == "um"); np.save(os.path.join(O, "in150_%s_%d.npy" % (md, ax)), T); print(md, ax, len(T), "pairs")
else:
    J = json.load(open(os.path.join(H, "cirn_extra_real.json"))); S_ = {}
    def load(w): v = [np.load(os.path.join(O, "in150_%s_%d.npy" % (w, a))) for a in range(3)]; T = np.vstack(v); T[:, 0] += 1e8 * np.repeat(range(3), [len(q) for q in v]); return T
    for w in ("um", "tng"): T = load(w); k = T[:, 6] == 0; S_[w] = D(T, k, False, 200); print("inside 150 kpc, simulated sky %-4s D %s | within 8 degrees, against %s" % (w, f(S_[w]), f(near(T, k, False, 200))))
    T = load("um"); u = np.unique(T[:, 0]); r = np.random.default_rng(3).uniform(size=len(u)); x = r[np.searchsorted(u, T[:, 0])]; P, Y, Z = [0.], [S_["um"][0]], [near(T, T[:, 6] == 0, False, 200)[0]]
    for p in (.05, .1, .25, .5): k = np.where(x < p, T[:, 6] == 1, T[:, 6] == 0); d = D(T, k, False, 200); n = near(T, k, False, 200); P.append(p); Y.append(d[0]); Z.append(n[0]); print("inside 150 kpc, a turning disc of companions round %2d%% of galaxies: D %s | within 8 degrees, against %s" % (100 * p, f(d), f(n)))
    v, e, _ = J["inside 150, new"]; s = np.hypot(e, .006); lim = np.interp(v + 1.645 * s, Y, P); print("real D %+.3f +- %.3f: best %.0f per cent of galaxies, below %.1f per cent at 95 per cent (one-sided)" % (v, e, 100 * np.interp(v, Y, P), 100 * lim))
    c = json.load(open(os.path.join(L_, "cir1_forecast.json"))); y = [c["claim um all"]["0-8"][0]] + [c["claim planted %g" % p]["0-8"][0] for p in (.05, .1, .25, .5)]; R = json.load(open(os.path.join(L_, "cir1_read_A.json")))["claim, new pairs"]["0-8"]; lo = c["claim tng all"]["0-8"][0] - y[0]
    print("claim's own rules, share within 8 degrees %.3f +- %.3f: below %.1f per cent of galaxies (UniverseMachine), %.1f per cent if TNG300's lower start is used" % (R[0], R[1], 100 * np.interp(R[0] + 1.645 * R[1], y, P), 100 * np.interp(R[0] + 1.645 * R[1], np.array(y) + lo, P))); json.dump(dict(P=P, D=Y, near=Z, sky=S_, limit=lim), open(os.path.join(H, "cirn_extra_table.json"), "w"))
print("%s %.0fs" % (md, time.time() - t0)); print("CIRN; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
