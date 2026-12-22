"""WGH1 step 5, reading (iii): the same score on MGP1's blind program (its functions unedited, its folder with the true area as working folder). python3 -B wgh1_score_blind.py <alpha> <total error> <name>, run inside that folder -> wgh1_scoreb_<name>.out there"""
import sys, os; sys.path.insert(0, os.getcwd()); from replay import *; from D import go; import math
al, er, nm = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]; a, s = .5 * math.log(al), .5 * er / al; ST = "wgh1_scoreb.npz"; MU = [("can", m) for m in (0., .5, .76, .95, 2., 3.5)] + [("alt", m) for m in (0., .5, .76, .95, 2., 3.5)]
def score(D, e, p): y = np.log(D) - np.log(p); v = e ** 2 + .05 ** 2; A = ((y / v).sum() + a / s ** 2) / ((1 / v).sum() + 1 / s ** 2); return math.sqrt(((y - A) ** 2 / v).sum() + ((A - a) / s) ** 2)
P = np.load("P.npy", allow_pickle=True).item(); Z = dirs(len(P["x"]), 12); W = lambda x, v: widths(x, v, P["mt"], P["w"], Z)[0][:, 0]
if not os.path.exists(ST):
    f = np.load("D_main.npz"); R = {"main": (f["D"], f["e"])}
    for n, x, y, k in (("z10", "z10", "main", {}), ("t06", "t06", "t06", {}), ("v1500", "v1500", "v1500", dict(vc=1500.)), ("both", "both", "main", {})): R[n] = go(x, y, nb=200, verbose=False, **k)[:2]
    x, v, _ = run(P, S=0, T=3.8, dt=.004); s0 = W(x, v); B = dict(P); B["x"], B["v"], _ = run(P, S=0, T=3.8, dt=.004, back=True); sb = W(P["x"], P["v"]); pp = []
    for ft, m in MU: pp.append([W(*run(P, mu=m, foot=ft, T=3.8, dt=.004)[:2]) / s0, W(*run(B, mu=m, foot=ft, T=3.8, dt=.004)[:2]) / sb, W(*run(P, mu=m, foot=ft, T=3.8, dt=.004, mfix=3.)[:2]) / s0])
    np.savez(ST, rows=list(R), D=np.array([R[k] for k in R]), p=np.array(pp))
z = np.load(ST); rows = [str(x) for x in z["rows"]]; D, p = z["D"], z["p"]; Q = dict(P, M1=P["M1"] * al, M2=P["M2"] * al, r1=P["r1"] * al ** (1 / 3), r2=P["r2"] * al ** (1 / 3)); q0 = W(*run(Q, S=0, T=3.8, dt=.004)[:2]); L = [f"{nm}: alpha {al:.3f} +- {er:.3f}; no slow fall, main row {score(D[0, 0], D[0, 1], np.ones(4)):.2f}"]
for i, (ft, m) in enumerate(MU):
    r = {n: score(D[j, 0], D[j, 1], p[i, 0]) for j, n in enumerate(rows)}; r["back first"] = score(D[0, 0], D[0, 1], p[i, 1]); r["held 3"] = score(D[0, 0], D[0, 1], p[i, 2])
    if m == 0: r["halos times alpha"] = score(D[0, 0], D[0, 1], W(*run(Q, mu=m, foot=ft, T=3.8, dt=.004)[:2]) / q0)
    w = min(r, key=r.get); L.append(f"{ft} mu_K {m}: main {r['main']:.2f}, weakest {w} {r[w]:.2f}")
print("\n".join(L)); open(f"wgh1_scoreb_{nm}.out", "w").write("\n".join(L) + "\n")
