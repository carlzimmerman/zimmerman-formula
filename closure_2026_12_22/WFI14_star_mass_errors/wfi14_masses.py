"""WFI14 step 1: the error of DESI's star masses from star masses with other light (Wisconsin, GAMA, NSA) and from weighed masses (MaNGA JAM). Masses, redshifts and labels only; no speed, no shear.
python3 -W ignore -B wfi14_masses.py build | plant | real  -> WFI14_STORE/masses.npz, shapes.npz (outside git), wfi14_masses_<mode>.out. kappa = 1/2, 5.41 and L* are FITTED; adopts nothing; "cold" means cold dark energy, never a particle."""
import csv, glob, os, sys; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); X = os.path.join(REPO, "_external_data"); Y = os.path.join(REPO, "..", "_external_data"); ST = os.environ.get("WFI14_STORE", os.path.join(X, "wfi14"))
EB = (10.6, 10.9, 11.2, 11.7); CL = ("light", "middle", "heavy"); ZM = .30; OUT = []
U = lambda r, d: np.c_[np.cos(np.radians(d)) * np.cos(np.radians(r)), np.cos(np.radians(d)) * np.sin(np.radians(r)), np.sin(np.radians(d))]
def P(s): print(s, flush=True); OUT.append(s)
def table(p):
    r = list(csv.reader(l for l in open(p) if not l.startswith("#"))); return {h: np.array([x[i] for x in r[1:]]) for i, h in enumerate(r[0])}
num = lambda a: np.array([float(v) if v not in ("", "null", "nan") else np.nan for v in a])
def build():
    """one row per DESI galaxy with its own redshift (flag 0): A, and B, C, N, J where matched within 1.5 arcsec and 0.002 in redshift"""
    from astropy.io import fits
    D = fits.open(os.environ["WFI7_CAT"], memmap=True)[1].data; g = {k: np.array(D[n], float) for k, n in dict(ra="RA", de="DEC", z="Z", A="LOGMSTAR", red="QUIESCENT", fl="Z_ASSIGNED_FLAG", ap="APP_MAG_R", gr="G_R").items()}; k = np.flatnonzero((g["fl"] == 0) & (g["A"] > 9.5) & (g["z"] > .02) & (g["z"] < ZM)); o = {q: v[k] for q, v in g.items()}; o["row"] = k; T = cKDTree(U(o["ra"], o["de"]))
    def put(nm, ra, de, z, val, ok, extra={}):
        e, i = T.query(U(ra, de)); m = np.flatnonzero(ok & (e * 206265 < 1.5) & (np.abs(o["z"][i] - z) < .002) & np.isfinite(val)); o[nm] = np.full(len(k), np.nan); o[nm][i[m]] = val[m]
        for q, v in extra.items(): o[q] = np.full(len(k), np.nan); o[q][i[m]] = v[m]
        P(f"{nm}: {np.isfinite(o[nm]).sum():,} of {len(k):,} DESI galaxies above log 9.5, z 0.02 to {ZM}")
    w = fits.open(os.path.join(Y, "sdss_wisconsin_pca", "wisconsin_pca_bc03-26.fits.gz"))[1].data; f = lambda n: np.array(w[n], float); wm = f("MSTELLAR_MEDIAN"); put("B", f("RA"), f("DEC"), f("Z"), wm, (wm > 8) & (np.array(w["SPECPRIMARY"]) == 1) & ((np.array(w["LEGACY_TARGET1"]).astype(np.int64) & (64 | 128 | 256)) != 0), dict(Bp=(f("MSTELLAR_P84") - f("MSTELLAR_P16")) / 2, vd=f("VDISP_MEDIAN")))
    a = table(os.path.join(Y, "gama_dr4_gkv", "gkv_stellarmass_g09.csv")); lm = num(a["logmstar"]); put("C", num(a["RA"]), num(a["DEC"]), num(a["redshift"]), lm, lm > 8, dict(Cp=num(a["dellogmstar"])))
    n = [table(p) for p in sorted(glob.glob(os.path.join(X, "lam3_sdss_2026_11_03", "nsa_ra*.csv")))]; n = [x for x in n if len(x.get("ra", []))]; a = {q: num(np.concatenate([x[q] for x in n])) for q in ("ra", "dec", "z", "sersic_mass", "sersic_th50", "sersic_n")}; put("N", a["ra"], a["dec"], a["z"], np.log10(np.maximum(a["sersic_mass"], 1.)) - 2 * np.log10(.7), a["sersic_mass"] > 1e8, dict(th=a["sersic_th50"], ns=a["sersic_n"]))
    J = fits.open(os.path.join(X, "lam1_dynpop_2026_11_03", "SDSSDR17_MaNGA_JAM_v2.fits")); j, t = J[1].data, {i: J[i].data for i in (4, 5)}; _, uq = np.unique(np.array(j["mangaid"]).astype(str), return_index=True); one = np.zeros(len(j), bool); one[uq] = True; L = np.array(j["Lum_tot_MGE"], float); L = L if np.nanmedian(L) < 20 else np.log10(L); m4, m5 = (np.array(t[i]["log_ML_dyn_Re"], float) for i in (4, 5))
    put("J", np.array(j["obj_ra"], float), np.array(j["obj_dec"], float), np.array(j["z"], float), L + m4, one & (np.array(j["Qual"]) >= 1) & np.isfinite(m5), dict(J2=L + m5, Jq=np.array(j["Qual"], float), re=np.array(j["Re_arcsec_MGE"], float), Js=L + np.array(t[4]["log_ML_stellar"], float)))
    P("light of the MaNGA table, median of log: " + f"{np.nanmedian(L):.2f}"); np.savez(os.path.join(ST, "masses.npz"), **o)
# ------------------------------------------------------------------ differences and errors
def trend(d, M, z, red, poly=False):
    """running median of d with M (0.1 dex steps, straight between), a straight line in z, per colour; or (few galaxies) a robust plane"""
    r = np.zeros(len(d))
    for c in (True, False):
        k = np.flatnonzero(red == c)
        if len(k) < 20: r[k] = np.median(d[k]) if len(k) else 0; continue
        if poly:
            a = np.c_[np.ones(len(k)), M[k] - 11, (M[k] - 11) ** 2, z[k] - .1]; u = np.ones(len(k), bool)
            for _ in range(8): b = np.linalg.lstsq(a[u], d[k][u], rcond=None)[0]; e = d[k] - a @ b; u = np.abs(e - np.median(e[u])) < 3.5 * 1.4826 * np.median(np.abs(e[u] - np.median(e[u])))
            r[k] = a @ b; continue
        e = d[k].copy(); zt = 0.
        for _ in range(3):
            y = d[k] - zt; t = np.arange(10.3, 11.9, .1); g = [(M[k] > x - .1) & (M[k] < x + .1) for x in t]; v = np.array([np.median(y[q]) if q.sum() > 25 else np.nan for q in g]); f = np.isfinite(v); mt = np.interp(M[k], t[f], v[f]); y = d[k] - mt; zb = np.quantile(z[k], np.linspace(0, 1, 9)); q = np.clip(np.searchsorted(zb, z[k], "right") - 1, 0, 7); zc = np.array([np.median(z[k][q == i]) for i in range(8)]); zv = np.array([np.median(y[q == i]) for i in range(8)]); zt = np.interp(z[k], zc, zv)
        r[k] = mt + zt
    return r
def diffs(A, Xs, z, red, poly=False, on="mean"):
    """every other mass put on A's scale; returns the mass that sets the class (the mean of all, A, or the first other one: amendment A1) and A less each"""
    W = [x - np.nanmedian(x - A) for x in Xs]; pick = lambda: np.mean([A] + W, 0) if on == "mean" else A if on == "A" else W[0]
    for _ in range(4): M = pick(); W = [w + trend(A - w, M, z, red, poly) for w in W]
    return pick(), [A - w for w in W]
LN = lambda x, s2: np.exp(-.5 * x * x / s2) / np.sqrt(2 * np.pi * s2)
def unpack(p, n): q = p.reshape(n, 3); s1 = np.exp(q[:, 0]); s2 = s1 * (1.5 + np.exp(q[:, 1])); f = .4 / (1 + np.exp(-q[:, 2])); return s1, s2, f
def comps(s): return ((1 - s[2], s[0] ** 2), (s[2], s[1] ** 2))
def fit(tri, ab, ac, start=None, fixed=None, tails=True):
    """errors of A, B, C (core, wide, share of wide) from triples (A - B, A - C) and pairs; pairs in bins of 0.01 dex"""
    e = np.arange(-2, 2.0001, .01); m = .5 * (e[1:] + e[:-1]); hb, hc = (np.histogram(np.clip(x, -1.99, 1.99), e)[0] for x in (ab, ac)); ub, uc = hb > 0, hc > 0; x, y = (tri[0], tri[1]) if tri is not None else (np.empty(0), np.empty(0))
    def nl(p):
        s1, s2, f = unpack(p, 3); f = f if tails else np.zeros(3); a, b, c = (comps((s1[i], s2[i], f[i])) for i in range(3)); L = 0.
        if len(x):
            q = 0.
            for wa, va in a:
                for wb, vb in b:
                    for wc, vc in c: sx, sy = va + vb, va + vc; det = sx * sy - va * va; q = q + wa * wb * wc * np.exp(-.5 * (sy * x * x - 2 * va * x * y + sx * y * y) / det) / (2 * np.pi * np.sqrt(det))
            L -= np.log(q + 1e-12).sum()
        for h, u, o in ((hb, ub, b), (hc, uc, c)): L -= (h[u] * np.log(sum(wa * wo * LN(m[u], va + vo) for wa, va in a for wo, vo in o) + 1e-12)).sum()
        return L + .5 * ((p.reshape(3, 3) - np.array([np.log(.08), .5, -1.5])) ** 2 / np.array([4., 1., 4.])).sum()       # weak prior, keeps empty parts from running away
    p0 = np.tile([np.log(.08), .5, -1.5], 3) if start is None else start; r = minimize(nl, p0, method="L-BFGS-B", options=dict(maxiter=300)); return r.x, r.fun
rms = lambda s: np.sqrt((1 - s[2]) * s[0] ** 2 + s[2] * s[1] ** 2)
def beyond(s, t):
    from scipy.special import erfc
    return (1 - s[2]) * erfc(t / s[0] / 2 ** .5) + s[2] * erfc(t / s[1] / 2 ** .5)
def three(o, names="ABC", boot=8, seed=1, sel=None, say=True, on="other"):
    """LOW: per colour and class; o: columns; returns dict[(colour, class)] -> (A, B, C each core, wide, share), errors of rms. on = other: classes by the other mass, so A's error is not picked; on = A: classes by A, so the others' are not (amendment A1)"""
    a, b, c = names; n = len(o["A"]); s = np.ones(n, bool) if sel is None else sel; hb, hc = np.isfinite(o[b]) & s, np.isfinite(o[c]) & s; red = o["red"] == 1; R = {}
    tr, pb, pc = hb & hc, hb, hc; D = {}
    for nm, k, xs in (("t", tr, (b, c)), ("b", pb, (b,)), ("c", pc, (c,))): i = np.flatnonzero(k); D[nm] = (i, *diffs(o["A"][i], [o[x][i] for x in xs], o["z"][i], red[i], on=on))
    rng = np.random.default_rng(seed); isT = np.zeros(n, bool); isT[D["t"][0]] = True
    for col in (True, False):
        for q in range(3):
            if not col and q == 2: R[col, q] = R[col, 1]; continue        # blue: middle and heavy are fitted together (amendment A1)
            g = {nm: np.flatnonzero((v[1] >= EB[q]) & (v[1] < EB[q + 1 + (not col and q == 1)]) & (red[v[0]] == col) & (nm == "t" or ~isT[v[0]])) for nm, v in D.items()}; get = lambda pick: ((D["t"][2][0][pick(g["t"])], D["t"][2][1][pick(g["t"])]), D["b"][2][0][pick(g["b"])], D["c"][2][0][pick(g["c"])]); p, _ = fit(*get(lambda v: v)); sh = np.array(unpack(p, 3)).T; B = []
            for _ in range(boot): pb_, _ = fit(*get(lambda v: v[rng.integers(0, len(v), len(v))] if len(v) else v), start=p); B.append([rms(x) for x in np.array(unpack(pb_, 3)).T])
            er = np.std(B, 0) if boot else np.zeros(3); R[col, q] = (sh, er, [len(g[x]) for x in "tbc"])
            if say: P(f"  {'red ' if col else 'blue'} {CL[q] if col or q == 0 else 'mid+hv':6s} ({len(g['t'])} with three, {len(g['b'])} {a}{b}, {len(g['c'])} {a}{c}): rms " + ", ".join(f"{x} {rms(sh[i]):.3f} +- {er[i]:.3f} (core {sh[i][0]:.3f}, wide {sh[i][1]:.2f} in {sh[i][2]:.3f})" for i, x in enumerate(names)) + f"; {a} beyond 0.3 dex {beyond(sh[0], .3):.4f}, beyond 0.5 {beyond(sh[0], .5):.4f}")
    return R
def join(R, RB): return {k: (np.array([R[k][0][0], RB[k][0][1], RB[k][0][2]]), np.array([R[k][1][0], RB[k][1][1], RB[k][1][2]]), R[k][2]) for k in R}
def shared(o, R, jn="J", other="B", boot=200, say=True, sel=None):
    """part that A and B share against the weighed mass, J's own error still in it: A's and B's shapes held; per colour, classes joined"""
    k = np.flatnonzero(np.isfinite(o[other]) & np.isfinite(o[jn]) & (o["A"] > 10.3) & (True if sel is None else sel)); red = o["red"][k] == 1; M, (dB, dJ) = diffs(o["A"][k], [o[other][k], o[jn][k]], o["z"][k], red, poly=True); q = np.clip(np.searchsorted(EB, M, "right") - 1, 0, 2); g = (M > EB[0] - .15) & (M < EB[3]); H = {}; rng = np.random.default_rng(3)
    for col in (True, False):
        def nl(p, i, scale=False):
            v = np.exp(2 * p[0]); w = v * (1.5 + np.exp(p[1])) ** 2; f = .3 / (1 + np.exp(-p[2])); z_ = np.exp(p[3]) if scale else 1.; L = 0.
            for c in range(3):
                u = i[q[i] == c]
                if not len(u): continue
                a, b = comps(R[col, c][0][0]), comps(R[col, c][0][1]); s = 0.
                for wa, va in a:
                    for wb, vb in b:
                        for wc, vc in ((1 - f, v), (f, w)): va_ = va * z_; sx, sy = va_ + vb, va_ + vc; det = sx * sy - va_ ** 2; s = s + wa * wb * wc * np.exp(-.5 * (sy * dB[u] ** 2 - 2 * va_ * dB[u] * dJ[u] + sx * dJ[u] ** 2) / det) / (2 * np.pi * np.sqrt(det))
                L -= np.log(s + 1e-12).sum()
            return L + .5 * ((p[1] - .5) ** 2 + (p[2] + 1.5) ** 2 / 4)
        i = np.flatnonzero(g & (red == col)); r = minimize(nl, [np.log(.1), .5, -1.5], args=(i,), method="Nelder-Mead"); t = lambda p: np.sqrt((1 - .3 / (1 + np.exp(-p[2]))) * np.exp(2 * p[0]) + .3 / (1 + np.exp(-p[2])) * np.exp(2 * p[0]) * (1.5 + np.exp(p[1])) ** 2); B = [t(minimize(nl, r.x, args=(i[rng.integers(0, len(i), len(i))],), method="Nelder-Mead", options=dict(maxiter=300)).x) for _ in range(boot // 10)]; r2 = minimize(lambda p: nl(p, i, True), np.r_[r.x, 0.], method="Nelder-Mead", options=dict(maxiter=800)); H[col] = (t(r.x), np.std(B), len(i), float(np.exp(r2.x[3] / 2)), r.x)
        if say: P(f"  {'red ' if col else 'blue'}: {len(i)} galaxies with {other} and {jn}: left over against the weighed mass {t(r.x):.3f} +- {np.std(B):.3f} dex (core {np.exp(r.x[0]):.3f}), weighing error still in it; A's own error as the weighed mass sees it over LOW's {np.exp(r2.x[3] / 2):.2f}")
    return H
def direct(o, names="ABC", sel=None):
    """no fit: DESI alone far off while the two others agree within 0.15 dex"""
    _, b, c = names; k = np.flatnonzero(np.isfinite(o[b]) & np.isfinite(o[c]) & (True if sel is None else sel)); M, (x, y) = diffs(o["A"][k], [o[b][k], o[c][k]], o["z"][k], o["red"][k] == 1); g = (M > EB[0]) & (M < EB[3]); m = (x + y) / 2; ag = np.abs(x - y) < .15; return [(int((g & (o["red"][k] == c_)).sum()), float(np.mean((np.abs(m) > .3)[g & ag & (o["red"][k] == c_)]))) for c_ in (1, 0)]
def plant(o, eA, eB, eC, sh, eJ, seed, eN=.09):
    """real rows, gaps, colours and redshifts; true masses such that true mass plus planted error has the real distribution of A, per colour (amendment A1: the true mass is chosen first, the error after it, as a survey limited in light does)"""
    r = np.random.default_rng(seed); n = len(o["A"]); mix = lambda e: np.where(r.random(n) < e[2], e[1], e[0]) * r.standard_normal(n); c = sh * r.standard_normal(n); e = c + mix(eA); T = o["A"].copy(); Q = np.r_[0, np.geomspace(.01, 50, 60), 100 - np.geomspace(50, .005, 80)[1:], 100]
    for col in (True, False):
        k = np.flatnonzero((o["red"] == 1) == col)
        for _ in range(8): t = np.maximum.accumulate(np.percentile(T[k], Q) + 1e-9 * np.arange(len(Q))); T[k] += .7 * np.interp(T[k], t, np.percentile(o["A"][k], Q) - np.percentile(T[k] + e[k], Q))
    V = dict(A=T + e, B=T + c + mix(eB) - .1 + .03 * (T - 11), C=T + c + mix(eC) + .08 - .05 * (T - 11), N=T + c + eN * r.standard_normal(n) - .2, J=1.1 * (T - 11) + 11.2 + eJ * r.standard_normal(n)); V["J2"] = V["J"]; p = {k: v.copy() for k, v in o.items()}
    for q in V: p[q] = np.where(np.isfinite(o[q]), V[q], np.nan)
    return p
if __name__ == "__main__":
    mode = sys.argv[1]; np.seterr(all="ignore")
    if mode == "build": build()
    else:
        o = dict(np.load(os.path.join(ST, "masses.npz")))
        if mode == "plant":
            for t, (a, b, c, sh, j) in enumerate((((.10, .35, .08), (.06, .2, 0.), (.09, .2, 0.), .08, .05), ((.20, .5, .05), (.06, .2, .02), (.09, .3, .05), .05, .05), ((.05, .15, 0.), (.06, .2, 0.), (.09, .2, 0.), .15, .05))):
                P(f"planted {t}: rms A {rms(a):.3f}, B {rms(b):.3f}, C {rms(c):.3f}; A beyond 0.3 dex {beyond(a, .3):.4f}; shared {sh:.2f}, weighing {j:.2f}, so against the weighed mass {np.hypot(sh, j):.3f}"); q = plant(o, a, b, c, sh, j, 10 + t); R = three(q, boot=0); P("  the same with classes by A, for the errors of B and C"); RB = three(q, boot=0, on="A"); H = shared(q, join(R, RB), boot=60); w = lambda f: np.array([f(R[k][0][0]) for k in R]); n_ = np.array([sum(R[k][2]) for k in R]); e = np.abs(w(rms) - rms(a)); tl = np.average(w(lambda s: beyond(s, .3)), weights=n_)
                P(f"  {'PASS' if e.max() < .015 else 'FAIL'} rms of A, largest slip {e.max():.3f} (line 0.015), of B {max(abs(rms(RB[k][0][1]) - rms(b)) for k in RB):.3f}; " + (f"{'PASS' if abs(tl / beyond(a, .3) - 1) < 1 / 3 else 'FAIL'} share beyond 0.3 dex {tl:.4f}, planted {beyond(a, .3):.4f}; " if beyond(a, .3) > .002 else f"share beyond 0.3 dex {tl:.4f}, planted {beyond(a, .3):.4f}; ") + f"{'PASS' if max(abs(np.sqrt(max(H[c_][0] ** 2 - j * j, 0)) - sh) for c_ in H) < .03 else 'FAIL'} shared part " + " ".join(f"{np.sqrt(max(H[c_][0] ** 2 - j * j, 0)):.3f}" for c_ in H))
    if mode != "real": open(os.path.join(HERE, f"wfi14_masses_{mode}.out"), "w").write("\n".join(OUT) + "\n")
        else:
            red = o["red"] == 1; rb = lambda d: 1.4826 * np.median(np.abs(d - np.median(d))); k = np.isfinite(o["J"]) & np.isfinite(o["J2"]); d = (o["J"] - o["J2"])[k]; jr = {c: np.std(np.clip((d - np.median(d))[red[k] == c], -.5, .5)) / 2 ** .5 for c in (True, False)}; P("J's own error at its smallest (two model families, over root 2): " + ", ".join(f"{'red' if c else 'blue'} {jr[c]:.3f}" for c in jr) + f"; stated errors, median: B {np.nanmedian(o['Bp']):.3f}, C {np.nanmedian(o['Cp']):.3f}")
            P("LOW, classes by the other mass: A's error"); R = three(o); P("LOW, classes by A: errors of B and C (A's here is the error of the galaxies as picked by A)"); RB = three(o, on="A"); L = join(R, RB)
            P("N for B:"); R2 = three(o, "ACN"); P("B and N share SDSS light:"); R3 = three(o, "ABN")
            P("left over against the weighed mass"); H = shared(o, L); cs = {c: float(np.sqrt(max(H[c][0] ** 2 - jr[c] ** 2, 0))) for c in H}; P("shared part c: " + ", ".join(f"{'red' if c else 'blue'} {cs[c]:.3f} (with no weighing error taken off {H[c][0]:.3f})" for c in cs) + "; with weighed star mass alone (halo taken off by the model):"); shared(dict(o, J=o["Js"]), L); P("with N for B:"); shared(o, join(R3, three(o, "ABN", on="A", boot=0, say=False)), other="N")
            P("HIGH, rms of A: " + "; ".join(f"{'red' if c else 'blue'} {CL[q]} {np.hypot(rms(L[c, q][0][0]), cs[c]):.3f}" for c, q in L)); P("DESI alone beyond 0.3 dex while B and C agree within 0.15: " + "; ".join(f"{'red' if i == 0 else 'blue'} {n} galaxies, share {x:.4f}" for i, (n, x) in enumerate(direct(o)))); P("the same with C and N: " + "; ".join(f"{'red' if i == 0 else 'blue'} {n} galaxies, share {x:.4f}" for i, (n, x) in enumerate(direct(o, "ACN"))))
            # four at once
            k = np.flatnonzero(np.isfinite(o["B"]) & np.isfinite(o["C"]) & np.isfinite(o["N"])); M, dd = diffs(o["A"][k], [o[x][k] for x in "BCN"], o["z"][k], red[k]); y = np.c_[np.zeros(len(k)), -np.array(dd).T]; g = (M > EB[0]) & (M < EB[3]); pr = [(i, j) for i in range(4) for j in range(i)]
            for c in (True, False):
                u = g & (red[k] == c); v = np.array([np.var(np.clip(y[u, i] - y[u, j] - np.median(y[u, i] - y[u, j]), -.5, .5)) for i, j in pr]); G = np.zeros((6, 5))
                for t, (i, j) in enumerate(pr): G[t, i] = G[t, j] = 1; G[t, 4] = -2 * ({i, j} == {1, 3})
                s = np.linalg.lstsq(G, v, rcond=None)[0]; P(f"four at once, {'red' if c else 'blue'}, {u.sum()} galaxies: rms " + ", ".join(f"{x} {np.sign(q) * np.sqrt(abs(q)):.3f}" for x, q in zip("ABCN", s)) + f"; shared by B and N {np.sign(s[4]) * np.sqrt(abs(s[4])):.3f}")
            # what it depends on
            for nm, other in (("B", "B"), ("C", "C")):
                k = np.flatnonzero(np.isfinite(o[other])); M, (d,) = diffs(o["A"][k], [o[other][k]], o["z"][k], red[k], on="other"); z = o["z"][k]; w = lambda u: f"{rb(d[u]):.3f}/{np.std(np.clip(d[u], -1, 1)):.3f}/{np.mean(np.abs(d[u]) > .3):.3f}"
                for c in (True, False): P(f"A less {nm}, {'red' if c else 'blue'}, core/rms/share beyond 0.3 by class and redshift (0.02 to 0.1, to 0.16, to 0.3): " + " | ".join(f"{CL[q]}: " + ", ".join(w(u) if u.sum() > 40 else "few" for u in [(red[k] == c) & (M > EB[q]) & (M < EB[q + 1]) & (z > a) & (z < b) for a, b in ((.02, .1), (.1, .16), (.16, .3))]) for q in range(3)))
                if nm == "B":
                    th = o["th"][k] * o["z"][k]; f = np.isfinite(th) & (M > EB[0]) & (M < EB[3]); q_ = np.zeros(len(k)); q_[f] = np.log10(th[f]) - np.polyval(np.polyfit(M[f], np.log10(th[f]), 1), M[f]); P("A less B by size at equal mass (small, middle, large third), core/rms/share beyond 0.3 and median: " + " | ".join(f"{'red' if c else 'blue'}: " + ", ".join(w(u) + f"/{np.median(d[u]):+.3f}" for u in [f & (red[k] == c) & (q_ > lo) & (q_ <= hi) for lo, hi in zip(*(lambda t: (t[:-1], t[1:]))(np.quantile(q_[f & (red[k] == c)], (0, 1 / 3, 2 / 3, 1))))]) for c in (True, False)))
            k = np.flatnonzero(np.isfinite(o["J"]) & (o["A"] > 10.4)); a = np.c_[np.ones(len(k)), o["A"][k] - 11, o["z"][k], ~red[k], (~red[k]) * (o["A"][k] - 11), (~red[k]) * o["z"][k]]; y = o["J"][k]; u = np.ones(len(k), bool)
            for _ in range(8): b = np.linalg.lstsq(a[u], y[u], rcond=None)[0]; e = y - a @ b; u = np.abs(e) < 3.5 * rb(e[u])
            cv = np.linalg.inv(a[u].T @ a[u]) * e[u].var(); q = np.array([0, 0, 0, 1, 0, .07]); P(f"weighed mass less A, blue over red at log 11: {q @ b:+.3f} +- {np.sqrt(q @ cv @ q):.3f} at redshift 0.07 (light not corrected for redshift), {b[3]:+.3f} +- {cv[3, 3] ** .5:.3f} drawn on to redshift 0")
            np.savez(os.path.join(ST, "shapes.npz"), A=np.array([[L[c, q][0][0] for q in range(3)] for c in (True, False)]), B=np.array([[L[c, q][0][1] for q in range(3)] for c in (True, False)]), A2=np.array([[R2[c, q][0][0] for q in range(3)] for c in (True, False)]), eA=np.array([[L[c, q][1][0] for q in range(3)] for c in (True, False)]), c=np.array([cs[True], cs[False]]), cmax=np.array([H[True][0], H[False][0]])); open(os.path.join(HERE, "wfi14_masses_real.out"), "w").write("\n".join(OUT) + "\n")
