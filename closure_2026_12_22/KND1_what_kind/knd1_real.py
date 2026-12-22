#!/usr/bin/env python3
"""KND1 steps 3 and 5 (FROZEN_CRITERIA.md, 5f2a1a67c0): the real split. Parts run side by side: python3 -W ignore -B knd1_real.py main | rows <k> <of> | report | light, then join -> knd1_real.out, .json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
from knd1_core import *; from knd1_weigh import weigh; from multiprocessing import Pool; SH = os.path.join(X_, "real"); os.makedirs(SH, exist_ok=True); NB = 200; Z = np.array([0.])
sm = lambda v: (float(v[0]), float(v[1:].std())); rg_ = lambda v: "{:.2f} [{:.2f}, {:.2f}]".format(np.exp(v[0]), *np.exp(np.percentile(v[1:], [2.5, 97.5])))
def base(seed=11, **a): c, p = load(), table(); S = take(c, p, a.pop("S_", PR["S"]), **a); M = draws(S, NB, np.random.default_rng(seed)); return S, M, np.array([cells(S, m) for m in M])
def caldraw(S, CW):
    """shift of the red hosts' mean S against the blue ones' in each redraw of the calibration"""
    h = S["S"]; o = []
    for q, c, C, B in (("red", True, PR["Cr"], PR["BCr"]), ("blue", False, PR["Cb"], PR["BCb"])): k = (S["red"] == c) & (CW[0] > 0); A = np.c_[np.ones(k.sum()), PR["lv"][k] - 2.25, S["lm"][k] - 11.1]; o.append(np.average(A @ (B - C).T, axis=0, weights=CW[0][k]))
    return np.r_[0, (o[0] - o[1])[:NB]]
def both(W, T, e, dl=0., dev=None):
    """ln N at S0 for slopes e: {colour: (draws, footing)}"""
    o = {}
    for q in ("red", "blue"): y = at(W[q][1], e) - (e * LN10 * dl if q == "red" else 0); o[q] = np.array([lnN(y, T[q][f]) for f in (0, 1)]).T + (0 if dev is None else dev[q])
    return o
def main():
    S, M, CW = base(); S0 = zero(S, CW[0]); W = widths(S, CW, S0); nh = np.bincount(S["i"], minlength=len(S["ok"])); rk = np.clip(np.searchsorted(ED, S["R"], side="right") - 1, 0, 9); e = peak(W["red"][0] + W["blue"][0]); z = np.zeros(len(e)); dl = caldraw(S, CW); job, T = [], {}
    for q, c in (("red", True), ("blue", False)):
        k = (S["red"][S["i"]] == c); i, R, dv, r = S["i"][k], S["R"][k], S["dv"][k], rk[k]; w = CW[:, i] / nh[i]; w = w * (len(i) / w.sum(1, keepdims=True)); V = Vh(S["lm"][i], "canonical"); n = np.zeros((NB + 1, 10)); a = R < 300
        for t in range(10): u = r == t; n[:, t] = w[:, u].sum(1) * (1 - fit(dv[u] / V[u], V[u], 2000., w[:, u], np.zeros(u.sum(), int), 1)[1][:, 0])
        job += [(n[b], R[a], S["lm"][i][a], w[0, a], 0.) for b in range(NB + 1)]
    with Pool(4) as pool: tt = pool.map(lawtab, job, chunksize=10)
    T = dict(red=tt[:NB + 1], blue=tt[NB + 1:]); o = {}; dev = {}
    for nm, ee, dd in (("0", z, 0 * dl), ("S", e, dl)):
        for q in T: y = at(W[q][1], ee) - (ee * LN10 * dd if q == "red" else 0); o[q + nm] = np.array([[lnN(y[b], T[q][b][f]) for f in (0, 1)] for b in range(NB + 1)]); dev[q + nm] = o[q + nm] - np.array([lnN(y, T[q][0][f]) for f in (0, 1)]).T
    has = CW[0] > 0; np.savez(os.path.join(SH, "main.npz"), e=e, er=peak(W["red"][0]), eb=peak(W["blue"][0]), S0=S0, dS=meanS(S, CW[0], True) - S0, dl=dl, Tr=T["red"][0], Tb=T["blue"][0], hr=S["red"][has], hS=S["S"][has], hl=S["lm"][has], hw=CW[0][has], qr=np.average(10 ** S["dl"][S["red"][S["i"]]], weights=(CW[0][S["i"]] / nh[S["i"]])[S["red"][S["i"]]]), qb=np.average(10 ** S["dl"][~S["red"][S["i"]]], weights=(CW[0][S["i"]] / nh[S["i"]])[~S["red"][S["i"]]]), nhost=[int((has & S["red"]).sum()), int((has & ~S["red"]).sum())], npair=[int(S["red"][S["i"]].sum()), int((~S["red"][S["i"]]).sum())], **o, **{"dev_" + k: v for k, v in dev.items()})
ROWS = ["matched in cells of S", "slope from red alone", "pairs weighted", "pairs 30 to 200 kpc", "pairs 75 to 300 kpc", "z below 0.1", "z above 0.1", "Wisconsin star masses", "v as it stands", "colour by g - r", "beta red +0.25, blue -0.25", "beta red -0.25, blue +0.25", "S less its trend with star mass (added, D1)", "only the brightest within 1 Mpc (no word)"]
def row(nm):
    a, k, beta = {}, {}, (0., 0.)
    if nm.startswith("z b"): a["zr"] = (.02, .1)
    if nm.startswith("z a"): a["zr"] = (.1, .16)
    if nm.startswith("Wis"): a["lmw"] = True
    if nm.startswith("v as"): a["S_"] = PR["lv"]
    if nm.startswith("colour"): a["col"] = "gr"
    if nm.startswith("only"): a["lone"] = False
    if "200" in nm: k["rmax"] = 200.
    if "75" in nm: k["rmin"] = 75.
    if nm.startswith("beta"): beta = (.25, -.25) if "+0.25, b" in nm else (-.25, .25)
    if nm.startswith("S less"): c, p = load(), table(); l = c["lm"][p["h"]]; g = np.isfinite(PR["S"]) & (l >= 10.9); a["S_"] = PR["S"] - np.polyval(np.polyfit(l[g], PR["S"][g], 1), l)
    S, M, CW = base(**a); S0 = zero(S, CW[0]); W = widths(S, CW, S0, pair=nm.startswith("pairs w"), **k); T = tables(S, CW[0], beta=beta, **k); e = peak(W["red"][0] if nm.startswith("slope") else W["red"][0] + W["blue"][0]); l0 = both(W, T, 0 * e)
    if nm.startswith("matched"): C2_ = np.array([cells(S, m, S["S"]) for m in M]); W2 = widths(S, C2_, S0, eg=Z); T2 = tables(S, C2_[0]); lS = {q: np.array([lnN(W2[q][1][:, 0], T2[q][f]) for f in (0, 1)]).T for q in W2}
    else: lS = both(W, T, e, 0. if nm.startswith("v as") else caldraw(S, CW))
    return dict(e=e, X0=l0["red"] - l0["blue"], XS=lS["red"] - lS["blue"], N0r=l0["red"], N0b=l0["blue"], n=[int((CW[0] > 0)[S["red"]].sum()), int((CW[0] > 0)[~S["red"]].sum())])
def report():
    S, M, CW = base(); o = {}; g = np.isfinite(S["S"]) & (CW[0] > 0)
    for q, c in (("red", True), ("blue", False)):          # thirds of S at fixed star mass, each red third weighted to the blue cells
        k = g & (S["red"] == c); r = S["S"] - np.polyval(np.polyfit(S["lm"][k], S["S"][k], 1), S["lm"]); t = np.percentile(r[k], [100 / 3, 200 / 3])
        for j, u in enumerate((r < t[0], (r >= t[0]) & (r < t[1]), r >= t[1])):
            s = dict(S); kp = u[S["i"]] | (S["red"][S["i"]] != c)
            for x in ("i", "j", "R", "dv", "dl"): s[x] = S[x][kp]
            CWj = np.array([cells(s, m) for m in M]); W = widths(s, CWj, 2.3, eg=Z); T = tables(s, CWj[0]); o[f"{q}{j}"] = np.array([lnN(W[q][1][:, 0], T[q][f]) for f in (0, 1)]).T; o[f"{q}{j}s"] = 10 ** np.average(S["S"][k & u], weights=CWj[0][k & u])
    k = g & S["red"] & np.isfinite(PR["D"]); kk = k[S["i"]] & (S["R"] < 300); i = S["i"][kk]; nh = np.bincount(S["i"], minlength=len(S["ok"])); w = CW[:101, i] / nh[i]; w = w * (len(i) / w.sum(1, keepdims=True)); V = Vh(S["lm"][i], "canonical"); rk = np.clip(np.searchsorted(RG, S["R"][kk], side="right") - 1, 0, 3); ab = {}
    for n, v in (("S", S["S"]), ("D", PR["D"])): m = np.polyfit(S["lm"][k], v[k], 1); x = v - np.polyval(m, S["lm"]); ab[n] = (x - np.average(x[k], weights=CW[0][k])) / np.sqrt(np.cov(x[k], aweights=CW[0][k])); ab[n + "sd"] = np.sqrt(np.cov(x[k], aweights=CW[0][k]))
    o["corr"] = np.corrcoef(ab["S"][k], ab["D"][k])[0, 1]; gr = np.linspace(-.3, .5, 9); L = np.zeros((101, 9, 9)); sg = GRID[::2]
    for a, x in enumerate(gr):
        for b, y in enumerate(gr): Ve = V * np.exp(x * ab["S"][i] + y * ab["D"][i]); A = np.concatenate([_likk(Ve, S["dv"][kk], w[t:t + 51], rk, sg) for t in range(0, 101, 51)]); L[:, a, b] = A
    F = np.c_[[np.ones(81), *[f.ravel() for f in np.meshgrid(gr, gr, indexing="ij")]]]; X = np.c_[F[0], F[1], F[2], F[1] ** 2, F[2] ** 2, F[1] * F[2]]; res = []
    for l in L: y = l.ravel(); t = y > y.max() - 12; c = np.linalg.lstsq(X[t], y[t], rcond=None)[0]; res.append(np.linalg.solve([[2 * c[3], c[5]], [c[5], 2 * c[4]]], [-c[1], -c[2]]))
    o["SD"] = np.array(res); np.savez(os.path.join(SH, "report.npz"), **o, sdS=ab["Ssd"], sdD=ab["Dsd"])
def _likk(Ve, dv, w, rk, sg): A = _lik_((Ve, dv, w, rk, sg)); t = np.clip(A.argmax(1), 1, A.shape[1] - 2); r = np.arange(len(A)); y0, y1, y2 = A[r, t - 1], A[r, t], A[r, t + 1]; d = np.clip(.5 * (y0 - y2) / (y0 - 2 * y1 + y2), -1, 1); return y1 - .25 * (y0 - y2) * d
from knd1_core import _lik as _lik_
def light():
    import lvm1_grade as lg, rbs1_core as rc; from knd1_prep import wisc, U, design; from scipy.spatial import cKDTree; from astropy.io import fits; import glob
    D = fits.open(os.path.join(REPO_, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; h = lg.LT["h"]; ra, de, z, lm = (np.array(D[n], float)[h] for n in ("RA", "DEC", "Z", "LOGMSTAR")); s = lg.Light(); w = wisc(); d, i = cKDTree(U(w["RA"], w["DEC"])).query(U(ra, de)); m = (d * 206265 < 1.5) & (np.abs(w["Z"][i] - z) < .002); lv = np.log10(w["VDISP_MEDIAN"][i]); SS = np.where(s.red, design(lv, lm) @ PR["Cr"], design(lv, lm) @ PR["Cb"]); K = np.concatenate([np.c_[t["RAJ2000"], t["DECJ2000"], t["FLUX_RADIUS"], t["FWHM_IMAGE"], t["MAG_AUTO"]] for t in (fits.open(f)[1].data for f in glob.glob(os.path.join(REPO_, "..", "_external_data", "kids_dr4_structure", "strip_1[2468]0.fits")) + [os.path.join(REPO_, "..", "_external_data", "kids_dr4_structure", f"strip_{a}.fits") for a in (200, 220)]) if t is not None and len(t)]); d, i = cKDTree(U(K[:, 0], K[:, 1])).query(U(ra, de)); mk = (d * 206265 < 1) & (K[i, 2] > 0); size = np.log10(K[i, 2] * .2 * np.interp(z, np.sort(z), rc.load()["DA"][h][np.argsort(z)] * 1e3) / 206265); o = {}
    for nm, v, mm, sgn in (("central speed", SS, m, 1), ("size", size, mk, 1)):
        for q, c in (("red", True), ("blue", False)):
            k = lg.LT["lone"] & mm & (s.red == c) & np.isfinite(v); A = np.c_[np.ones(len(z)), lm - 11, z - .15]; g = v - A @ np.linalg.lstsq(A[k], v[k], rcond=None)[0]; md = np.median(g[k])
            for hf, u in (("low", g < md), ("high", g >= md)): o[f"{nm}|{q}|{hf}"] = [int((k & u).sum())] + [list(map(float, s.N(f, k & u, s.weights(k & u, "lone", c)))) for f in FEET]
    json.dump(o, open(os.path.join(SH, "light.json"), "w"))
def join():
    O = []; P = lambda s="": (print(s), O.append(s)); m = dict(np.load(os.path.join(SH, "main.npz"))); R = {}; host = dict(red=m["hr"], S=m["hS"], lm=m["hl"], w=m["hw"]); S0 = float(m["S0"]); P("KND1 the real split. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"); P(f"hosts red {m['nhost'][0]:,}, blue {m['nhost'][1]:,}; pairs {m['npair'][0]:,}, {m['npair'][1]:,}; central speeds compared at {10 ** S0:.0f} km/s, red hosts' mean {m['dS']:+.3f} dex"); rows = {}
    for f_ in sorted(os.listdir(SH)):
        if f_.startswith("row"): q = np.load(os.path.join(SH, f_), allow_pickle=True)["r"].item(); rows.update(q)
    mot = np.load(os.path.join(REPO_, "_external_data", "lvm1", "motion.npz"))
    for f, ft in enumerate(FEET):
        l0, lS = (m["red0"] - m["blue0"])[:, f], (m["redS"] - m["blueS"])[:, f]; w = words(l0, lS); r = R[ft] = dict(word1=w, X0=sm(l0), XS=sm(lS)); P(f"\n[{ft}] WORD 1: {w}"); P(f"  same star mass: X0 {rg_(l0)}; same star mass and central speed: X_S {rg_(lS)}; ln X0 - ln X_S {(l0 - lS)[0]:.2f} +- {(l0 - lS)[1:].std():.2f}; share of the gap (in ln) that goes with central speed {1 - lS[0] / l0[0]:.2f}"); P(f"  companions' speeds go as the central speed to the power {m['e'][0]:.2f} +- {m['e'][1:].std():.2f} (red alone {m['er'][0]:.2f} +- {m['er'][1:].std():.2f}, blue alone {m['eb'][0]:.2f} +- {m['eb'][1:].std():.2f})"); P(f"  N at own central speeds: red {rg_(m['red0'][:, f])}, blue {rg_(m['blue0'][:, f])}; at the blue hosts' central speed: red {rg_(m['redS'][:, f])}, blue {rg_(m['blueS'][:, f])}"); fr = []
        for nm in ROWS:
            q = rows[nm]; a, b = q["X0"][:, f], q["XS"][:, f]; dv = (m["dev_red0"] - m["dev_blue0"])[:, f], (m["dev_redS"] - m["dev_blueS"])[:, f]; a, b = a + dv[0], b + dv[1]; ww = words(a, b); fr += [nm] if ww != w and "no word" not in nm else []; P(f"    {nm}: hosts {q['n'][0]:,} / {q['n'][1]:,}, slope {q['e'][0]:.2f}, X0 {np.exp(a[0]):.2f}, X_S {rg_(b)} -> {ww}"); r.setdefault("rows", {})[nm] = [float(np.exp(a[0])), float(np.exp(b[0])), float(b[1:].std()), ww]
        r["fragile1"] = fr; P(f"  FRAGILE: {fr or 'no'}")
        Nr, Nb = np.exp(m["red0"][:, f]), np.exp(m["blue0"][:, f])
        def w2(Nr, Nb, G_):
            a, b = (np.array([n[0] - g["W"][0], np.hypot(n[1:].std(), g["W"][1:].std())]) for n, g in ((Nr, G_["red"]), (Nb, G_["blue"]))); return a, b, "RED STILL SHORT" if a[0] - 2 * a[1] > 1.5 else "TOO HEAVY INSIDE" if a[0] + 2 * a[1] < 0 or b[0] + 2 * b[1] < 0 else "WEIGHING CLOSES IT" if a[1] < .5 and 0 < a[0] < 1.5 and 0 < b[0] < .8 else "CANNOT TELL"
        g = weigh(ft, S0, host); a, b, wd = w2(Nr, Nb, g); r.update(word2=wd, W={q: sm(g[q]["W"]) for q in g}, R_red=a.tolist(), R_blue=b.tolist()); P(f"\n[{ft}] WORD 2: {wd}"); P(f"  stars weighed inside, over their light: red {g['red']['W'][0]:.2f} +- {g['red']['W'][1:].std():.2f} (n {g['red']['n']}, scatter {g['red']['scatter']:.2f} ln), blue {g['blue']['W'][0]:.2f} +- {g['blue']['W'][1:].std():.2f} (n {g['blue']['n']}, {g['blue']['scatter']:.2f})"); P(f"  needed outside: red {Nr[0]:.2f} +- {Nr[1:].std():.2f}, blue {Nb[0]:.2f} +- {Nb[1:].std():.2f}; left for gas: red {a[0]:.2f} +- {a[1]:.2f} (known 0 to 1.5), blue {b[0]:.2f} +- {b[1]:.2f} (known 0 to 0.8)")
        T = dict(red=m["Tr"], blue=m["Tb"]); dn = {q: float((lambda y0: (lnN(y0 + .05, T[q][f]) - lnN(y0 - .05, T[q][f])) / .1)(np.interp(m[f"{q}0"][0, f], np.log(NS_), T[q][f]))) for q in T}; P(f"  slope with central speed, d ln / d ln: need outside red {m['er'][0] * dn['red']:.2f} +- {m['er'][1:].std() * dn['red']:.2f}, blue {m['eb'][0] * dn['blue']:.2f} +- {m['eb'][1:].std() * dn['blue']:.2f}; stars weighed inside red {g['red']['slope'][0]:.2f} +- {g['red']['slope'][1:].std():.2f}, blue {g['blue']['slope'][0]:.2f} +- {g['blue']['slope'][1:].std():.2f}"); fr = []
        lw = rows["Wisconsin star masses"]; tb_ = {q: float(np.exp((np.log(twobody(m[k])) / 2) * -dn[q])) for q, k in (("red", "qr"), ("blue", "qb"))}; sc = lambda G_, x: {q: dict(G_[q], W=G_[q]["W"] * x) for q in G_}; full = [mot[f"lone|main|{q}"][:, f] for q in ("red", "blue")]
        for nm, x in (("JAM table 2 (mass follows light, cylindrical)", lambda: (Nr, Nb, weigh(ft, S0, host, tb=2, nb=300))), ("JAM table 3 (mass follows light, spherical)", lambda: (Nr, Nb, weigh(ft, S0, host, tb=3, nb=300))), ("JAM table 5 (stars plus NFW, spherical)", lambda: (Nr, Nb, weigh(ft, S0, host, tb=5, nb=300))), ("Qual 3 only", lambda: (Nr, Nb, weigh(ft, S0, host, keep=lambda d: d["Q"] == 3, nb=300))), ("z above 0.04", lambda: (Nr, Nb, weigh(ft, S0, host, keep=lambda d: d["z"] > .04, nb=300))), ("weights 0.05 dex up", lambda: (Nr, Nb, sc(g, 10 ** .05))), ("weights 0.05 dex down", lambda: (Nr, Nb, sc(g, 10 ** -.05))), ("two-body force", lambda: (Nr * tb_["red"], Nb * tb_["blue"], g)), ("Wisconsin star masses", lambda: (np.exp(lw["N0r"][:, f]), np.exp(lw["N0b"][:, f]), weigh(ft, S0, host, lmw=True, nb=300))), ("N of LVM1's full sample", lambda: (*full, g))): u, v, y = w2(*x()); fr += [nm] if y != wd else []; P(f"    {nm}: left for gas red {u[0]:.2f} +- {u[1]:.2f}, blue {v[0]:.2f} +- {v[1]:.2f} -> {y}"); r.setdefault("rows2", {})[nm] = [*u, *v, y]
        r["fragile2"] = fr; P(f"  FRAGILE: {fr or 'no'}")
    p = np.load(os.path.join(SH, "report.npz")); L = json.load(open(os.path.join(SH, "light.json"))); P("\nReported, no word")
    for q in ("red", "blue"): P(f"  {q}, thirds of central speed at fixed star mass: " + "; ".join(f"{float(p[f'{q}{j}s']):.0f} km/s N {rg_(p[f'{q}{j}'][:, 0])} / {np.exp(p[f'{q}{j}'][0, 1]):.2f}" for j in range(3)))
    sd = p["SD"]; P(f"  within the red galaxies, change of ln(companions' speed) for one standard step: of central speed at fixed age {sd[0, 0]:+.3f} +- {sd[1:, 0].std():.3f}, of age at fixed central speed {sd[0, 1]:+.3f} +- {sd[1:, 1].std():.3f} (the two correlate {float(p['corr']):.2f}; steps {float(p['sdS']):.3f} dex, {float(p['sdD']):.3f} in the break)")
    for k_, v in L.items(): P(f"  light, {k_.replace('|', ', ')}: lenses {v[0]:,}, N {v[1][0]:.2f} [{v[1][1]:.2f}, {v[1][2]:.2f}] / {v[2][0]:.2f} [{v[2][1]:.2f}, {v[2][2]:.2f}]")
    json.dump(R, open(os.path.join(HERE_, "knd1_real.json"), "w"), indent=1, default=float); open(os.path.join(HERE_, "knd1_real.out"), "w").write("\n".join(O) + "\n")
if __name__ == "__main__":
    if sys.argv[1] == "rows": k, of = int(sys.argv[2]), int(sys.argv[3]); np.savez(os.path.join(SH, f"row{k}.npz"), r=np.array({n: row(n) for n in ROWS[k::of]}, dtype=object))
    else: globals()[sys.argv[1]]()
