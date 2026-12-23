"""KWH1 step 3: light round lone galaxies with the whole halo. CLF5's lenses, errors, company, fit and voting rows, imported unchanged; only the halo is new. FROZEN_CRITERIA.md section 4, DEPARTURES.md.
python3 -B kwh1_light.py check | dry | real | mutate. check: CLF5's own scores through this program (section 6 c). dry: ordinary halos plus the cross shear, no tangential sum. real stops unless the checks and dry have been written."""
import os, sys; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.join(os.path.dirname(HERE), "CLF5_lone_galaxies_weigh_the_clock"), HERE]
import kwh1_table as K; import clf5_fit as F5; from clf5_fit import *; HERE = K.HERE; TH3 = (.8, .5, .95); MU7 = (2., 3.5, 5., 6.3, 8., 10., 16.); LG = []; BAD = 0
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
KF = 27; ND = np.array([ED[r] + (ED[r + 1] - ED[r]) * (np.arange(KF) + .5) / KF for r in range(NR)]); PF = ND.ravel(); rav = lambda y: (y.reshape(y.shape[:-1] + (NR, KF)) * ND).sum(-1) / ND.sum(1); NM_ = int((K.MT < 1.).sum()); LMT = np.log(K.MT[:NM_]); _t = {}
def tab(th):
    """R, G and the true share over m and X, all from kwh1_table. A share that no halo has at some m is replaced by the nearest halo that exists there, with its own true share (DEPARTURES 4)"""
    if th not in _t:
        z = [np.load(f"{K.STORE}/w_{th:g}_{i:03d}.npz") for i in range(NM_)]; o = np.array([x["o"] for x in z]); G = np.array([x["G"] for x in z])
        for i in range(NM_): j = np.flatnonzero(np.isfinite(o[i, :, 1])); n = np.array([j[np.argmin(abs(np.log(K.XT[j] / x)))] for x in K.XT]); o[i], G[i] = o[i, n], G[i, n]
        _t[th] = K.XT, o, G
    return _t[th]
_b = {}
def whole(ft, mu, th):
    """ring averages [mass 10^LB, X, ring], Msun/pc^2, for one galaxy with its whole halo"""
    if (ft, mu, th) in _b: return _b[ft, mu, th]
    X, o, G = tab(th); out = np.zeros((len(LB), len(X), NR))
    for i, l in enumerate(LB):
        r = rM(10 ** l, ft); f = np.clip(np.interp(np.log(mu / 1e3 * r), LMT, np.arange(len(LMT))), 0, len(LMT) - 1.001); k = int(f); w = f - k; R = np.exp((1 - w) * np.log(o[k, :, 1]) + w * np.log(o[k + 1, :, 1])); g = (1 - w) * G[k] + w * G[k + 1]; y = np.zeros((len(X), len(PF)))
        for x in range(len(X)): q = PF / (r * R[x]); y[x] = np.where(q < 1, np.interp(q, K.QT, g[x]), 1 + (1 - w) * o[k, x, 6] + w * o[k + 1, x, 6])
        out[i] = rav(y * 10 ** l / np.pi / PF ** 2 / 1e6)
    _b[ft, mu, th] = out; return out
def wmodel(ft, mu, th, h): b = whole(ft, mu, th); return np.array([np.einsum("rm,mxr->xr", h, b[k:k + NM]) for k in range(33)])
ROWS = lambda c: {"main": {}, "A 1 +- 0.3": dict(sA=.3), "without rings inside 84 kpc": dict(r=V[2:]), "without rings beyond 400 kpc": dict(r=V[:10]), "lone rule 0.6 dex": dict(sel=c["l6"], co=1), "sources behind z + 0.3": dict(src="0.3"), "scatter 0.25 dex": dict(scat=.25)}
GR = [(m, t) for m in MU7 for t in TH3]
if __name__ == "__main__":
    mode = sys.argv[1]; F5.ONE_ = One(); D = Data(); CO = CP["CO"]; J = {}
    if mode == "check":
        R = json.load(open(F5.HERE + "/clf5_real.json")); keys = [("ORD", None, None)] + [("ONE", f, m) for f in FT for m in MU1] + [("TERM", f, m) for f in FT for m in MUT]
        x = [D.bin(b, 0) for b in range(NB)]; M = {k: [model(*k, x[b]["h"]) for b in range(NB)] for k in keys}; F = Fit([q["y"] for q in x], [inv(q["C"], q["n"], V) for q in x], V, CO[0], .15)
        for ft in FT:
            for kd, ms in (("ONE", MU1), ("TERM", MUT)): s = scores(F, M, ft, kd)[0]; i = ms.index(6.3); W = R["rows"]["main"][ft][kd][i]; ck(abs(s[i] - W) < .02, f"(c) {kd} 6.3 {ft}, main row: {s[i]:.3f}; CLF5 has {W:.3f}")
        # the same TERM halo, core only, from this lane's own tables: the largest share without a shell
        X, o, G = tab(.8); 
        for ft in FT:
            y = np.zeros((len(LB), 1, NR))
            for i, l in enumerate(LB):
                r = rM(10 ** l, ft); m = 6.3e-3 * r; k = int(np.argmin(abs(LMT - np.log(m)))); j = np.flatnonzero((o[k, :, 3] < 0) & (o[k, :, 5] >= .999) & (o[k, :, 1] <= o[k, :, 2] * 1.0001)); j = j[-1]; q = PF / (r * o[k, j, 1]); y[i, 0] = rav((np.where(q < 1, np.interp(q, K.QT, G[k, j]), 1 + o[k, j, 6]) * 10 ** l / np.pi / PF ** 2 / 1e6)[None])[0]
            c = F([np.array([np.einsum("rm,mxr->xr", x[b]["h"], y[a:a + NM]) for a in range(33)]) for b in range(NB)]); od = F(M["ORD", None, None]); s = math.sqrt(max(c - min(od, c), 0)); P(f"    core alone from this lane's tables, X on its grid, {ft} 6.3: {s:.2f} (CLF5's TERM {R['rows']['main'][ft]['TERM'][0]:.2f} against its own family)")
    else:
        for f in ("checks", "light_check") + (("light_dry",) if mode == "real" else ()): assert "ALL PASS" in open(f"{HERE}/kwh1_{f}.out").read(), f + " has not passed"
        memo = {}; c = D.c; t = {}
        for nm, o in ROWS(c).items():
            key = (id(o.get("sel")), o.get("src", "0.2"), o.get("scat", .15))
            if key not in memo:
                B = [D.bin(b, 1 if mode == "dry" else 0, o.get("sel"), key[1], key[2]) for b in range(NB)]; M = {(f, m, th): [wmodel(f, m, th, B[b]["h"]) for b in range(NB)] for f in FT for m, th in GR}; M["ORD"] = [model("ORD", None, None, B[b]["h"]) for b in range(NB)]; memo[key] = B, M
            B, M = memo[key]; r = o.get("r", V); y = [x["y"] for x in B]
            if mode == "dry": k_ = math.log10(1.3 / .7) / DN; i_ = int(k_); jy = [int(np.argmin(abs(np.log(YF * (B[b]["h"][5] * 10 ** LMg).sum() / OWN[b])))) for b in range(NB)]; y = [v + (1 - k_ + i_) * M["ORD"][b][i_, jy[b]] + (k_ - i_) * M["ORD"][b][i_ + 1, jy[b]] for b, v in enumerate(y)]
            F = Fit(y, [inv(x["C"], x["n"], r) for x in B], r, CO[o.get("co", 0)], o.get("sA", .15))
            for ft in FT:
                if mode == "mutate": k_ = math.log10(1.3 / .7) / DN; i_ = int(k_); X = tab(.8)[0]; ix = int(np.argmin(abs(X - 20))); pm = [M[FT[1 - FT.index(ft)], 6.3, .8][b][:, ix] for b in range(NB)]; F.y = [3 * ((1 - k_ + i_) * x[i_] + (k_ - i_) * x[i_ + 1]) for x in pm]
                od = F(M["ORD"], True); q = {}
                for m, th in GR:
                    X = tab(th)[0]; a = F(M[ft, m, th], True); F.cols = np.flatnonzero(X <= 60); a60 = F(M[ft, m, th]); F.cols = None; q[f"{m:g}|{th:g}"] = dict(chi2=a["chi2"], chi2_60=a60, N=a["N"], A=a["A"], X=[float(X[j]) for j in a["X"]], bin=a["bin"])
                best = min(od["chi2"], min(v["chi2"] for v in q.values())); b60 = min(od["chi2"], min(v["chi2_60"] for v in q.values()))
                for v in q.values(): v["S"] = math.sqrt(max(v["chi2"] - best, 0)); v["S60"] = math.sqrt(max(v["chi2_60"] - b60, 0))
                t.setdefault(nm, {})[ft] = dict(ORD=dict(chi2=od["chi2"], N=od["N"], A=od["A"]), W=q); P(f"{nm}, {ft}: chi-square ORDINARY {od['chi2']:.1f}; " + "; ".join(f"theta {th:g} " + " ".join(f"{q[f'{m:g}|{th:g}']['S']:.2f}" for m in MU7) for th in TH3))
        P(); P("mu: " + " ".join(f"{m:g}" for m in MU7))
        for ft in FT:
            for th in TH3:
                w = [min((t[n][ft]["W"][f"{m:g}|{th:g}"]["S"], n) for n in t) for m in MU7]; P(f"{ft} theta {th:g}: weakest row " + " ".join(f"{x[0]:.2f}" for x in w) + "   (" + ", ".join(sorted(set(x[1] for x in w))) + ")"); J.setdefault(ft, {})[f"{th:g}"] = [x[0] for x in w]; J[ft][f"{th:g}|60"] = [min(t[n][ft]["W"][f"{m:g}|{th:g}"]["S60"] for n in t) for m in MU7]
                for m in MU7: v = t["main"][ft]["W"][f"{m:g}|{th:g}"]; P(f"    mu {m:g}: chi-square {v['chi2']:.1f} by bin {np.round(v['bin'], 1).tolist()}, N {np.round(v['N'], 2).tolist()}, X {np.round(v['X'], 1).tolist()}, A {v['A']:.2f}; X to 60: {v['chi2_60']:.1f}")
        if mode == "mutate":
            R = json.load(open(HERE + "/kwh1_light_real.json"))["light"]
            for ft in FT: v, m, th = min((R[ft][f"{th:g}"][i], m, th) for i, m in enumerate(MU7) for th in TH3); z = J[ft][f"{th:g}"][MU7.index(m)]; ck(word(z) != word(v), f"{ft}, the setting the real light likes best (mu {m:g}, theta {th:g}): real {v:.2f} {word(v)}, planted {z:.1f} {word(z)}")
        json.dump(dict(mu=MU7, light=J, rows=t), open(f"{HERE}/kwh1_light_{mode}.json", "w"), indent=0)
    P("ALL PASS" if not BAD else f"{BAD} FAIL"); P("Termination line: KWH1; " + K.END); open(f"{HERE}/kwh1_light_{mode}.out", "w").write("\n".join(LG) + "\n"); sys.exit(1 if mode == "mutate" or BAD else 0)
