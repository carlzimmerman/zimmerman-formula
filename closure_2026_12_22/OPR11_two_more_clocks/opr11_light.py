"""OPR11 A1: light round lone galaxies with the threshold clock's own halo: the law down to the pull y0, then flux held at D0 (cold mass D0 a0 r^2/G) out to the halo's end. CLF5's lenses, company, fit, rows imported unchanged; loop as FCP1's.
python3 -B opr11_light.py known | real -> opr11_light_<mode>.out/.json. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; ME = os.path.dirname(os.path.abspath(__file__)); mode = sys.argv[1]; sys.path[:0] = [os.path.join(os.path.dirname(ME), d) for d in ("CLF5_lone_galaxies_weigh_the_clock",)]
import clf5_fit as F5; from clf5_fit import *; LG = []; BAD = 0; Y0 = (.01, .03, .05, .08, .10, .13, .16, .185); XC = np.flatnonzero(XF <= 90.)
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
ROWS = lambda c: {"main": {}, "without rings inside 84 kpc": dict(r=V[2:]), "without rings beyond 400 kpc": dict(r=V[:10]), "lone rule 0.6 dex": dict(sel=c["l6"], co=1), "sources behind z + 0.3": dict(src="0.3"), "scatter 0.25 dex": dict(scat=.25)}
TH = np.r_[0, np.geomspace(1e-3, 9., 90)]; TM = .5 * (TH[1:] + TH[:-1]); DT = np.diff(TH)
def cold(y, y0):
    """cold mass inside y = r/r_M in ordinary masses, and its slope"""
    u = .5 * (1 / y ** 2 + np.sqrt(1 / y ** 4 + 4 / y ** 2)); D0 = y0 / (1 + y0); y1 = np.sqrt(1 + y0) / y0; m = np.where(y < y1, u * y * y - 1, D0 * y * y); up = -2 * u / y * (1 + u) / (2 + u); return m, np.where(y < y1, 2 * u * y + up * y * y, 2 * D0 * y)
def end(X, y0): return np.where(X * y0 <= 1, np.sqrt(X * (X + 1)), np.sqrt(X * (1 + y0) / y0))                                    # on the law: pull 1/X at share X
def excess(y, X, y0):
    """(mass in the cylinder - pi p^2 Sigma) over M at p = y r_M, for each share: [y, X]"""
    r = y[:, None] * np.cosh(TM); q2 = 1 / np.cosh(TM) ** 2; s = np.tanh(TM); w = cold(r, y0)[1] * (1 - s - q2 / (2 * s)) * y[:, None] * np.sinh(TM) * DT; c = np.c_[np.zeros(len(y)), np.cumsum(w, 1)]; e = end(X, y0); th = np.arccosh(np.maximum(e / y[:, None], 1.)); m = cold(y, y0)[0]
    I = np.array([np.interp(t, TH, k) for t, k in zip(th, c)]); return np.where(y[:, None] >= e, 1 + X, 1 + m[:, None] + I)
_o = {}
def own(ft, y0):
    k = ft, y0
    if k not in _o: _o[k] = np.array([ringav((10 ** l * excess(PP / rM(10 ** l, ft), XF, y0) / np.pi / PP[:, None] ** 2 / 1e6).T) for l in LB])
    return _o[k]
def mod(b, h): return np.array([np.einsum("rm,mxr->xr", h, b[k:k + NM]) for k in range(33)])
if __name__ == "__main__":
    D = Data(); CO = CP["CO"]; R5 = json.load(open(F5.HERE + "/clf5_real.json"))["rows"]; t = {}; memo = {}
    if mode == "known":
        F5.ONE_ = One(); a, b = base("ONE", "canonical", 0.), own("canonical", 1e-4); d = np.abs(b[:, XC] / a[:, XC] - 1); ck(np.median(d) < .003 and np.percentile(d, 99) < .03, f"without a threshold my halo is CLF5's halo on the law: difference median {np.median(d):.4f}, 99 per cent {np.percentile(d, 99):.4f}, largest {d.max():.3f}")
    ys = (1e-4,) if mode == "known" else Y0
    for nm, o in ROWS(D.c).items():
        if mode == "known" and nm != "main": continue
        key = (id(o.get("sel")), o.get("src", "0.2"), o.get("scat", .15))
        if key not in memo: B = [D.bin(b, 0, o.get("sel"), key[1], key[2]) for b in range(NB)]; memo[key] = B, [model("ORD", None, None, x["h"]) for x in B], {(f, y): [mod(own(f, y), x["h"]) for x in B] for f in FT for y in ys}
        B, OD, M = memo[key]; r = o.get("r", V); F = Fit([x["y"] for x in B], [inv(x["C"], x["n"], r) for x in B], r, CO[o.get("co", 0)], .15); F.cols = None; od = F(OD, True)["chi2"]; F.cols = XC
        for f in FT:
            q = {y: F(M[f, y], True) for y in ys}; best = min([od] + [v["chi2"] for v in q.values()]); t.setdefault(nm, {})[f] = dict(ORD=od, y={f"{y:g}": dict(chi2=v["chi2"], S=math.sqrt(max(v["chi2"] - best, 0)), bin=v["bin"], N=v["N"], X=[float(XF[XC][j]) for j in v["X"]]) for y, v in q.items()})
            P(f"{nm}, {f}: ordinary {od:.1f}; chi-square " + " ".join(f"{v['chi2']:.1f}" for v in q.values()) + "; S " + " ".join(f"{v['S']:.2f}" for v in t[nm][f]["y"].values()))
            if mode == "known": c5 = R5[nm][f]["chi2"][0]; ck(abs(q[1e-4]["chi2"] - c5) < .15, f"{f}: without a threshold {q[1e-4]['chi2']:.2f}, CLF5 {c5:.2f}")
    if mode == "real":
        J = {f: {f"{y:g}": min((t[n][f]["y"][f"{y:g}"]["S"], n) for n in t) for y in Y0} for f in FT}; P("\ny0: " + " ".join(f"{y:g}" for y in Y0))
        for f in FT:
            P(f"{f}: weakest row " + " ".join(f"{v[0]:.2f}" for v in J[f].values()))
            for y in Y0: v = t["main"][f]["y"][f"{y:g}"]; P(f"    y0 {y:g}: chi-square {v['chi2']:.1f} by bin {np.round(v['bin'], 1).tolist()}, N {np.round(v['N'], 2).tolist()}, X {np.round(v['X'], 1).tolist()}")
        json.dump(dict(y0=Y0, light=J, rows=t), open(f"{ME}/opr11_light_{mode}.json", "w"), indent=0)
    P("ALL PASS" if not BAD else f"{BAD} FAIL"); open(f"{ME}/opr11_light_{mode}.out", "w").write("\n".join(LG) + "\n"); sys.exit(BAD > 0)
