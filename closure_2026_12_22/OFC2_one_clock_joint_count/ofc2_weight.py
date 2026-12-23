"""OFC2 AFTER THE FACT, no vote: the joint count with other lensing weights of the lone pairs (WGH1's own rows, KTP1's table). python3 -B ofc2_weight.py -> ofc2_weight.out
The weight enters as in WGH1: ln A of the speeds is ln(weight)/2 +- error/(2 weight). All rows but "halos times alpha", which was run at 0.876 only and is left out here.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. information only; adopts nothing; changes no gate word"""
from ofc2_core import *; import ofc2_core as K; Q = []
def P(s=""): print(s, flush=True); Q.append(s)
CD = load(); Z = np.load(HERE+"/ofc2_model/map.npz"); H0 = curves_table(); NN = (1.0, 1.5, 2.0, 3.0); best = lambda *t: math.sqrt(min(sum(t)))
def table(al, sa):
    K.AL, K.SA = al, sa; o = {f: (m, weakest(np.where(np.arange(S.shape[2]) == 8, np.nan, S-B))) for f, (m, S, B) in pairs_counts().items()}; K.AL, K.SA = .876, .127; return o
W = {"all pairs, 0.876 +- 0.127 (as counted)": (.876, .127), "old sky, 0.73 +- 0.15": (.73, .15), "only the near pairs, 0.93 +- 0.22": (.93, .22), "fresh sky, 1.20 +- 0.23": (1.20, .23), "no word on the weight, 1 +- 1": (1., 1.), "error halved, middle as now, 0.876 +- 0.064": (.876, .064), **{f"error halved, middle at {x:.2f} +- 0.064": (x, .064) for x in (1., 1.1, 1.2, 1.3, 1.4)}, "weight known exactly, 0.876": (.876, .001), "weight known exactly, 1.20": (1.20, .001)}; TT = {k: table(*v) for k, v in W.items()}
P("X at n = "+", ".join(f"{n:g}" for n in NN)+"; behind it the pairs' own part (errors) at the best place, then the pairs alone against an n = 1 clock of 0, 2 and 3.5 per Mpc")
for f in FT:
    a0 = A0[f]; Y = {}; P(f"\n== {f}")
    for n in NN:
        N = np.load(f"{HERE}/ofc2_model/null_{f}_{n:g}.npz"); A = np.array([A_grid(CD[k], a0, n)[0][:, 0] for k in NAMES]); D = A-N["off"][0]; Y[n] = (D.mean(0), (N["sd"][0]**2).sum(0)/144)
    for lab, T in TT.items():
        o = []
        for n in NN: m, e2 = Y[n]; c, h, p = np.maximum(m/np.sqrt(e2+.04), 0)**2, read(H0[f], Z[f"{f}|{n}|half"]), read(T[f], Z[f"{f}|{n}|four"]); j = int(np.argmin(c+h+p)); o.append((math.sqrt((c+h+p)[j]), math.sqrt(p[j])))
        P(f"  {lab:46s} "+"  ".join(f"{a:.2f} ({b:.2f})" for a, b in o)+"   | "+" ".join(f"{math.sqrt(read(T[f], x)):.2f}" for x in (0., 2., 3.5)))
P("\n"+END); open(HERE+"/ofc2_weight.out", "w").write("\n".join(Q)+"\n")
