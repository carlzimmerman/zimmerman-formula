"""CLR1_closing_rule, AFTER THE FACT, no vote: does the lensing weight of the lone pairs decide the clock of part A2 (KWH1)? Its stored pair runs, its own score, light and clusters; only the weight changes.
python3 -B clr1_weight.py -> clr1_weight.out.   Row "halos times alpha" is left out (it was run at KWH1's own weights only); without it every one of KWH1's printed pair scores still comes back (first line).
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. information only; adopts nothing; changes no gate word"""
import sys, os, math, json; import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); KW = os.path.join(UP, "KWH1_whole_halo_of_the_soft_clock"); a0 = sys.argv; sys.argv = ["x"]; sys.path.insert(0, KW); import kwh1_pairs as W; sys.argv = a0
Q = []; FT = ("canonical", "alt"); TH = (.5, .8, .95); MU = W.MU7; WS = W.WS
def P(s=""): print(s, flush=True); Q.append(s)
LI = json.load(open(KW + "/kwh1_light_real.json"))["light"]; CL = {(f, t): json.load(open(f"{KW}/kwh1_clusters_run_{f}_{t:g}.json")) for f in FT for t in TH}; PA = json.load(open(KW + "/kwh1_pairs_run.json"))["S"]
z = np.load(os.path.join(W.EXT, "wgh1", "score.npz")); D, p0 = z["D"], np.log(z["p"]); FRn, DRn = list(WS.FR), list(WS.DR)
def stored(f, n, mu, th):
    p = f"{W.K.STORE}/pair/" + "_".join(str(x).replace(" ", "-") for x in (f, n, mu, 1., th, False)) + ".json"; assert os.path.exists(p), p; return json.load(open(p))
R = {(f, n, mu, th): stored(f, n, mu, th) for f in FT for n in FRn for mu in MU for th in TH}
def pairs(f, mu, th, weights):
    """KWH1's grade() without the row 'halos times alpha'"""
    i = FT.index(f); o0 = np.zeros(4); c = []
    for al, er in weights:
        a, s = .5 * math.log(al), .5 * er / al; X = []
        for k in WS.SD:
            lp = [np.log(R[f, n, mu, th][k]) - p0[i, r, 0, k] for r, n in enumerate(FRn)]; N = [WS.score(D[r, k, 0], D[r, k, 1], o0, a, s) for r in range(len(DRn))]
            rows = [(WS.score(D[r, k, 0], D[r, k, 1], lp[0], a, s), N[r]) for r in range(len(DRn))] + [(WS.score(D[0, k, 0], D[0, k, 1], lp[r], a, s), N[0]) for r in range(1, len(FRn))]; w = min(rows, key=lambda x: x[0]); X.append(w[0] ** 2 - w[1] ** 2)     # KWH1's order (pick): the row with the lowest score, then its own count without slow fall taken off
        c += [max(X[0], 0) ** .5, max(np.mean(X[1:]), 0) ** .5]
    return min(c)
own = [(al, er) for _, al, er in W.ALPHA]; d = max(abs(pairs(f, mu, th, own) - PA[f"{f}|{th:g}"][j]) for f in FT for th in TH for j, mu in enumerate(MU)); P(f"known answer: KWH1's own weights {own} give its printed pair scores back; largest difference {d:.3f}")
WT = {"as KWH1 counted": own, "all pairs, 0.876 +- 0.127": [(.876, .127)], "old sky, 0.73 +- 0.15": [(.73, .15)], "only the near pairs, 0.93 +- 0.22": [(.93, .22)], "fresh sky, 1.20 +- 0.23": [(1.20, .23)], "no word on the weight, 1 +- 1": [(1., 1.)], "error halved, middle as now, 0.876 +- 0.064": [(.876, .064)], **{f"error halved, middle at {x:.2f} +- 0.064": [(x, .064)] for x in (1., 1.1, 1.2, 1.3, 1.4)}, "weight known exactly, 0.876": [(.876, .001)], "weight known exactly, 0.73": [(.73, .001)], "weight known exactly, 1.00": [(1., .001)], "weight known exactly, 1.20": [(1.20, .001)]}
word = lambda t: "OPEN AGAIN" if t < 3 else "ONLY STRAINED" if t < 5 else "STAYS SHUT"
for f in FT:
    P(f"\n== {f}: least joint count of light and pairs, where (stiffness per Mpc, theta), light and pairs there, KWH1's word by its own lines | with clusters")
    for lab, w in WT.items():
        t = {(mu, th): (LI[f][f"{th:g}"][j], pairs(f, mu, th, w), CL[f, th][f"{mu:g}"]["C"]) for j, mu in enumerate(MU) for th in TH}; g = {k: math.hypot(v[0], v[1]) for k, v in t.items()}; h = {k: math.hypot(g[k], v[2]) for k, v in t.items()}; b, e = min(g, key=g.get), min(h, key=h.get)
        P(f"  {lab:46s} {g[b]:.2f} at {b[0]:g}, {b[1]:g} (light {t[b][0]:.2f}, pairs {t[b][1]:.2f}) {word(g[b]):14s} | {h[e]:.2f} at {e[0]:g}, {e[1]:g}")
P("\ninformation only; adopts nothing; changes no gate word"); open(HERE + "/clr1_weight.out", "w").write("\n".join(Q) + "\n")
