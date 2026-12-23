"""OPR7B gate G6: ONE1's KiDS statistic written again from its definition, with this action's halo for every lens. python3 -B b7_kids.py [known|grid]
A halo that ends where its law pull is u has the charge X = 1/u baryon masses, so a lens needs one number X(k M_b). Cells depend on the lens mass alone (edges are fixed in g_bar, cut at 3 Mpc), so they are tabulated in mass. Own halo only here; neighbours in b7_kids_nb.py.
Gate: |R_s data - model| within 2 sigma for all, late, early; chi2 of the four outer bins <= 9.49; early minus late within 2 sigma. R_s = A(outer 0-3)/A(inner 7-12), k fitted on the inner window in the full sample and in each of 50 leave-one-out samples."""
import sys, json; from b7_core import *; from scipy.spatial import cKDTree
D = REPO + "/real_research/data/lensing_rar/"; Go, Mo, Mp = 6.674e-11, 1.989e30, 3.0857e22; BINS = [0, 1, 2, 3, 7, 8, 9, 10, 11, 12]; OUT, INN = slice(0, 4), slice(4, 10); NP_ = 50
l = np.load(D + "lr_lenses.npz"); p = np.load(D + "cfg110_perlens.npz"); patch = np.load(D + "cfg96_stack.npz")["patch"]; E = p["gbar_edges"]; ML = l["Mgal"]; lM = np.log10(ML)
def chi_of(z): zz = np.linspace(0, 1, 4001); e = 1 / np.sqrt(0.3 * (1 + zz) ** 3 + 0.7); return np.interp(z, zz, np.r_[0, np.cumsum(0.5 * (e[1:] + e[:-1]) * np.diff(zz))]) * 2.998e8 / 70e3
def uv(a, d): a, d = np.radians(a), np.radians(d); return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]
def catalogue():
    from astropy.io import fits
    with fits.open(D + "KiDS_DR4_brightsample.fits", memmap=True) as h: b = h[1].data; r, z, ra, de = (np.array(b[q], float) for q in ("MAG_AUTO_CALIB", "zphot_ANNz2", "RAJ2000", "DECJ2000"))
    with fits.open(D + "KiDS_DR4_brightsample_LePhare.fits", memmap=True) as h: m = np.array(h[1].data["MASS_MED"], float) + 0.15
    g = (r < 20) & (z >= 0.02) & (z <= 0.8) & np.isfinite(m) & (m > 7); return ra[g], de[g], z[g], m[g]
def lonely(fac=1.6):
    """no galaxy at least 0.3 dex heavier in stars within fac R_h on the sky and 230 Mpc in depth. Searched in slices of lens mass against the galaxies heavy enough to matter for that slice."""
    f = f"{SC}/lonely_{fac}.npz"
    if os.path.exists(f): return np.load(f)["ok"]
    ra, de, z, m = catalogue(); c = chi_of(z); X = uv(ra, de); x = uv(l["ra"], l["dec"]); RH = np.minimum(3, np.sqrt(Go * ML * Mo / 1e-15) / Mp); th = fac * RH * (1 + l["z"]) / l["chi"]; ok = np.ones(len(x), bool); lm = l["logM"]
    for b in np.arange(np.floor(lm.min() * 10) / 10, lm.max() + 0.1, 0.1):
        L_ = np.where((lm >= b) & (lm < b + 0.1))[0]; H_ = np.where(m >= b + 0.3 - 1e-6)[0]
        if not len(L_) or not len(H_): continue
        T = cKDTree(X[H_])
        for a in range(0, len(L_), 2000):
            q = L_[a:a + 2000]; Ls = T.query_ball_point(x[q], 2 * np.sin(th[q] / 2)); n = np.array([len(v) for v in Ls])
            if n.sum() == 0: continue
            k = np.repeat(q, n); h = H_[np.concatenate([np.array(v, int) for v in Ls if v])]; bad = (m[h] >= lm[k] + 0.3) & (np.abs(c[h] - l["chi"][k]) < 230) & ~((ra[h] == l["ra"][k]) & (de[h] == l["dec"][k])); ok[k[bad]] = False
    np.savez(f, ok=ok); return ok
OK = lonely(); MG = np.arange(lM.min() - 0.01, lM.max() + 0.03, 0.01); idx = np.where(OK)[0]
R2 = (3 * Mp) ** 2; lo = Go * Mo * 10 ** MG[:, None] / E[[b + 1 for b in BINS]][None]; hi = np.minimum(Go * Mo * 10 ** MG[:, None] / E[BINS][None], R2); good = hi > lo; xg, wg = np.polynomial.legendre.leggauss(24); GB = Go * Mo * 10 ** MG[:, None, None] / (lo[..., None] + (hi - lo)[..., None] * (xg + 1) / 2)
def sums(sel):
    """patch sums of the shear, of the weights, and of the weights shared out on the mass grid"""
    i = idx[sel]; pa = patch[i]; W = p["WW"][i][:, BINS]; Gm = p["WG"][i][:, BINS]; f = (lM[i] - MG[0]) / 0.01; j = f.astype(int); w = f - j; K = np.zeros((NP_, len(MG), 10)); np.add.at(K, (pa, j), W * (1 - w)[:, None]); np.add.at(K, (pa, j + 1), W * w[:, None])
    return dict(g=np.array([np.bincount(pa, Gm[:, c], NP_) for c in range(10)]).T, w=np.array([np.bincount(pa, W[:, c], NP_) for c in range(10)]).T, K=K, n=len(i))
typ = l["typ"][idx]; SET = dict(all=sums(np.ones(len(idx), bool)), late=sums(typ == 0), early=sums(typ == 1))
def dsig(u, X):
    """excess surface density over M_b/r_M^2 of a halo with charge X ending where the law gives it; line of sight z = u sinh t"""
    xt = np.sqrt(X * (X + 1)) if np.isfinite(X) else 1e7; o = np.empty(len(u))
    for i, U in enumerate(u):
        if U >= xt: o[i] = (1 + X) / (np.pi * U * U); continue
        t = np.linspace(0, np.arccosh(xt / U), 3001) ; ch, sh = np.cosh(t), np.sinh(t); x = U * ch; dm = x / np.sqrt(0.25 + x * x); wt = np.full(3001, t[1]); wt[1:-1:2] *= 4 / 3; wt[2:-1:2] *= 2 / 3; wt[[0, -1]] /= 3
        o[i] = (0.5 + np.sqrt(0.25 + U * U) + (wt * dm * U * sh * (1 - sh / ch)).sum()) / (np.pi * U * U) - (wt * dm / (2 * np.pi * U * ch)).sum()
    return o
UG = np.geomspace(3e-3, 3e4, 420); XG = np.geomspace(0.05, 400, 90); _f = SC + "/ds.npz"
if os.path.exists(_f): RT = np.load(_f)["R"]; DI = np.load(_f)["D"]
else: DI = dsig(UG, np.inf); RT = np.array([dsig(UG, X) for X in XG]) / DI; np.savez(_f, R=RT, D=DI)
def ratio(u, X):
    a = np.clip((np.log(u) - np.log(UG[0])) / np.log(UG[1] / UG[0]), 0, len(UG) - 1.001); b = np.clip((np.log(X) - np.log(XG[0])) / np.log(XG[1] / XG[0]), 0, len(XG) - 1.001); i, j = a.astype(int), b.astype(int); a, b = a - i, b - j; return (1 - b) * ((1 - a) * RT[j, i] + a * RT[j, i + 1]) + b * ((1 - a) * RT[j + 1, i] + a * RT[j + 1, i + 1])
KK = np.geomspace(0.25, 60, 60)
def cells(a0, k, Xf, direct=False):
    g = k * GB; u = np.sqrt(a0 / g); X = Xf(np.log10(k) + MG)[:, None, None] * np.ones_like(g); f = a0 * u ** 0 * 4 * np.interp(np.log(u), np.log(UG), DI) if direct else law(g / a0) * a0
    return np.where(good, (f * ratio(u, X) * wg).sum(-1) / 2, 0.0)
def full(a): return np.where(good, (law(GB / a0_) * a0_ * wg).sum(-1) / 2, 0.0)
def jack(v): return np.sqrt((NP_ - 1) / NP_ * ((v - v.mean(0)) ** 2).sum(0))
def grade(a0, Xf, extra=None, direct=False, kmax=60):
    LAW = np.where(good, (law(GB / a0) * a0 * wg).sum(-1) / 2, 0.0); ks = KK[KK <= kmax]; CE = [cells(a0, k, Xf, direct) for k in ks]; res = {}
    for nm, s in SET.items():
        w, wl = s["w"].sum(0), s["w"].sum(0) - s["w"]; dat = 4 * Go * s["g"].sum(0) / w; datl = 4 * Go * (s["g"].sum(0) - s["g"]) / wl; sk = jack(datl); mp = np.einsum("pmb,mb->pb", s["K"], LAW); M, Ml = mp.sum(0) / w, (mp.sum(0) - mp) / wl; q = 1 / sk ** 2
        amp = lambda N, m, c: (N[..., c] * m[..., c] * q[c]).sum(-1) / (m[..., c] ** 2 * q[c]).sum(-1)
        dI, dO, dIl, dOl = amp(dat, M, INN), amp(dat, M, OUT), amp(datl, Ml, INN), amp(datl, Ml, OUT); tab = []
        for ik, k in enumerate(ks): cp = np.einsum("pmb,mb->pb", s["K"], CE[ik]) + (extra[nm][ik] if extra else 0); tab.append((cp.sum(0) / w, (cp.sum(0) - cp) / wl))
        aI = np.array([amp(t[0], M, INN) for t in tab]); aIl = np.array([amp(t[1], Ml, INN) for t in tab]); aO = np.array([amp(t[0], M, OUT) for t in tab]); aOl = np.array([amp(t[1], Ml, OUT) for t in tab]); pr = np.array([t[0][:4] / M[:4] for t in tab]); prl = np.array([t[1][:, :4] / Ml[:, :4] for t in tab]); lk = np.log(ks)
        def root(c, v):
            i = np.where((c[:-1] - v) * (c[1:] - v) <= 0)[0]
            return np.nan if len(i) == 0 else lk[i[0]] + (v - c[i[0]]) / (c[i[0] + 1] - c[i[0]]) * (lk[i[0] + 1] - lk[i[0]])
        k0 = root(aI, dI); kl = np.array([root(aIl[:, j], dIl[j]) for j in range(NP_)])
        if not np.isfinite(k0) or not np.isfinite(kl).all(): return None
        at = lambda c, v: np.interp(v, lk, c); Rm = at(aO, k0) / at(aI, k0); Rml = np.array([at(aOl[:, j], kl[j]) / at(aIl[:, j], kl[j]) for j in range(NP_)]); Rd, Rdl = dO / dI, dOl / dIl; df = Rdl - Rml
        P = dat[:4] / M[:4] / dI - np.array([at(pr[:, c], k0) for c in range(4)]) / at(aI, k0); Pl = datl[:, :4] / Ml[:, :4] / dIl[:, None] - np.array([[at(prl[:, j, c], kl[j]) for c in range(4)] / at(aIl[:, j], kl[j]) for j in range(NP_)]); d_ = Pl - Pl.mean(0); C = (NP_ - 1) / NP_ * d_.T @ d_
        res[nm] = dict(k=float(np.exp(k0)), Rd=float(Rd), Rm=float(Rm), diff=float(Rd - Rm), s=float(jack(df)), z=float((Rd - Rm) / jack(df)), chi2=float(P @ np.linalg.solve(C, P) * (NP_ - 6) / (NP_ - 1)), dl=df)
    dd = res["early"]["diff"] - res["late"]["diff"]; sd = float(jack(res["early"]["dl"] - res["late"]["dl"])); out = {n: {a: b for a, b in v.items() if a != "dl"} for n, v in res.items()}; out["type"] = dd / sd
    out["worst"] = max(*(abs(res[n]["z"]) for n in res), abs(dd / sd)); out["PASS"] = bool(out["worst"] <= 2 and res["all"]["chi2"] <= 9.49); return out
def line(r): return "no fit" if r is None else f"z all/late/early {r['all']['z']:+.2f}/{r['late']['z']:+.2f}/{r['early']['z']:+.2f}, type {r['type']:+.2f}, chi2 {r['all']['chi2']:.2f}; R_s {r['all']['Rm']:.3f} against {r['all']['Rd']:.3f}, k {r['all']['k']:.2f} -> {'PASS' if r['PASS'] else 'FAIL'}"
def Xof(a0, mu, th):
    lm = np.arange(7.5, 13.3, 0.1); X = []; mark = []
    for q in lm:
        m = mof(10 ** q, a0, mu); R = L.edge(m, th); mark.append(R <= 0)
        if R <= 0: R = L.edge0(m, th)
        X.append(1 / law(m / R ** 2) if R > 0 else 0.05)
    X = np.array(X); f = lambda q: np.exp(np.interp(q, lm, np.log(X))); return f, lm, X, np.array(mark)
if __name__ == "__main__":
    md = sys.argv[1]; O = []; P_ = lambda s: (O.append(s), print(s, flush=True)); P_(f"lone lenses at 1.6 R_h: {len(idx):,} (record 17,335); all/late/early {SET['all']['n']}, {SET['late']['n']}, {SET['early']['n']}")
    if md == "known":
        bad = len(idx) != 17335
        for f, X, ref in (("canonical", 59.4861, (-0.312, -1.397, 0.178, 0.861, 2.833, 1.188)), ("alt", 59.5029, (0.509, -1.173, 0.936, 0.728, 2.387, 1.458))):
            r = grade(A0[f], lambda q: np.full(np.shape(q), X)); v = (r["all"]["z"], r["late"]["z"], r["early"]["z"], r["all"]["Rm"], r["all"]["k"], r["all"]["chi2"]); w = [abs(a - b) for a, b in zip(v, ref)]; bad |= max(w[:3]) > 0.3 or w[3] > 0.03; P_(f"{f} share {X}: {line(r)}; MK1's own-halo run {ref}; largest difference in errors {max(w[:3]):.4f} (line 0.3), shape ratio {w[3]:.4f} (line 0.03), k {w[4]:.4f}, chi2 {w[5]:.4f}")
        P_("KNOWN ANSWER " + ("FAIL" if bad else "PASS"))
    else:
        RES = {}
        for th in (0.5, 0.8, 0.95):
            for f in A0:
                for mu in (1, 2, 3, 4, 5, 6.3, 8, 10):
                    Xf, lm, X, mk = Xof(A0[f], mu, th); r = grade(A0[f], Xf); kk = r["all"]["k"] if r else 1; no = bool(mk[(lm >= lM[idx].min() + np.log10(kk)) & (lm <= lM[idx].max() + np.log10(kk))].any()); RES[f"{f}|{th:g}|{mu:g}"] = dict(r or {}, nohalo=no); P_(f"theta {th:4g} {f:9s} mu_L {mu:4g}: charge at 1e10, 1e11 {float(Xf(10)):.1f}, {float(Xf(11)):.1f}; {line(r)}{' [some lenses have no halo with the law everywhere inside]' if no else ''}")
        json.dump(RES, open(HERE + "/b7_kids.json", "w"), indent=0)
    open(HERE + f"/b7_kids_{md}.out", "w").write("\n".join(O) + "\n")
