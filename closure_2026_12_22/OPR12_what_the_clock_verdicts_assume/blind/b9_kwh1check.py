"""Why KWH1's pair scores come back 0.2 higher at 3.5 and 5 on canonical: my moved widths against KWH1's stored ones, and against the step."""
from b0 import *; import b5_move as B5
P = Out("b9_kwh1check.out"); Q = {n: v for p in (0, 1) for n, v in np.load(BIG + f"/move_asis_{p}.npz").items()}; T, orph = B5.start("asis"); st = lambda x: " ".join(f"{y:+.3f}" for y in x); z = np.load(EXT + "/wgh1/score.npz")
P("ln of my width over the stored one, rings 1 to 4: published draw | mean of 12 draws"); a = np.log(Q["none|main"][:, 0] / z["p"][0, 0, 0]); P("  no clock:", st(a[0]), "|", st(a[1:].mean(0)))
for f in FT:
    for m in (3.5, 5., 6.3, 8., 10.):
        k = np.array(json.load(open(EXT + f"/kwh1/pair/{f}_main_{m:g}_1.0_0.5_False.json" if os.path.exists(EXT + f"/kwh1/pair/{f}_main_{m:g}_1.0_0.5_False.json") else EXT + f"/kwh1/pair/{f}_main_{m}_1.0_0.5_False.json"))); d = np.log(Q[f"{f}|2|{m:g}|main"][:, 0] / k); P(f"  {f} {m:g}:", st(d[0]), "|", st(d[1:].mean(0)))
for eta, DT in ((.02, .004), (.005, .001), (.002, .001)):
    w = B5.wid(B5.move(T, 3.8, 3.5, 2, "canonical", eta=eta, DT=DT)[0], orph, (1.,))[:, 0]; n = B5.wid(B5.move(T, eta=eta, DT=DT)[0], orph, (1.,))[:, 0]; d = np.log(w / n); P(f"  canonical 3.5, clock over no clock, step {eta:g}: {st(d[0])} | {st(d[1:].mean(0))}")
k = np.array(json.load(open(EXT + "/kwh1/pair/canonical_main_3.5_1.0_0.5_False.json"))); d = np.log(k / z["p"][0, 0, 0]); P(f"  the same from KWH1's and WGH1's stored widths: {st(d[0])} | {st(d[1:].mean(0))}"); 
def S(x, e, lp, al, er): a, s = .5 * math.log(al), .5 * er / al; C = np.diag(e ** 2 + .0025) + s ** 2; y = x - lp - a; return math.sqrt(y @ np.linalg.solve(C, y))
P("KWH1's stored widths put through this program's score, canonical, and mine, published draw, alpha .876, rows main, z, third, dv, redshifts, held, late, back: raw score")
D = z["D"]; N = ("main", "held 3", "lag-0.5-Gyr", "back-first"); mine = ("main", "held 3", "late", "back")
for m in (3.5, 5., 8.):
    K_ = [np.array(json.load(open(EXT + f"/kwh1/pair/canonical_{n.replace(' ', '-')}_{m}_1.0_0.5_False.json")))[0] for n in N]; A = [np.log(K_[i] / z["p"][0, i, 0, 0]) for i in range(4)]; B_ = [np.log(Q[f"canonical|2|{m:g}|{n}"][0, 0] / Q["none|back" if n == "back" else "none|main"][0, 0]) for n in mine]
    for lab, L in (("stored", A), ("mine", B_)): r = [S(D[i, 0, 0], D[i, 0, 1], L[0], .876, .127) for i in range(5)] + [S(D[0, 0, 0], D[0, 0, 1], L[i], .876, .127) for i in (1, 2, 3)]; P(f"  {m:g} {lab}: " + " ".join(f"{x:.2f}" for x in r) + "   ln: " + " | ".join(st(x) for x in L))
P("  no slow fall: " + " ".join(f"{S(D[i, 0, 0], D[i, 0, 1], np.zeros(4), .876, .127):.2f}" for i in range(5))); P.close()
