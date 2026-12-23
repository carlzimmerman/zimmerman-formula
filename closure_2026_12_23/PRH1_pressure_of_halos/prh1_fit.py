"""PRH1 step 4: S = the pull that companions feel over the pull that light feels, host class by host class; one function for the sky and for the simulated universes.
Light: excess surface density round the hosts, each host counted by its companions (less chance ones), fitted by an NFW halo plus the host's stars. Motion: isotropic Jeans equation for tracers with the companions' own number profile gives the spread that light asks for; the companions' speeds are fitted by that spread times sqrt(S), a mixture of masses, and a flat floor of chance pairs in each ring.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; cold dark energy, never a particle."""
import os, sys; from prh1_hosts import *; from scipy.optimize import least_squares, minimize; from scipy.special import erf
G = 4.30091e-6; RC = np.array([280, 380, 560, 880, 1300.]); VM = np.array([1500., 1500, 2000, 2500, 4000]); RED = np.geomspace(50, 50 * 2 ** 5.5, 12); VB = np.arange(0, 4001, 40.); NRV = 5; NFR = 10; ALL = range(5); LT = np.log(10)
GX, GW = np.polynomial.hermite_e.hermegauss(9); GW = GW / GW.sum()
MAIN = dict(beta=0., rin=70., rout=1.42, sc=.15, comp=True, count=True, boost=False, floor="ring", src="", vin=40., drop=None, rv=1.)
def complete(R, red):
    """share of companions near a host with a measured redshift over the share far out (RBC1's fibre table)"""
    x = np.log([34, 45, 59, 77, 101, 133, 175, 230, 300, 392, 560, 840]); r = np.array([.60, .62, .66, .65, .69, .71, .72, .74, .76, .77, .78, .79]) / .79; b = np.array([.70, .65, .68, .69, .72, .74, .75, .78, .78, .79, .79, .80]) / .80; l = np.log(R); return np.where(red, np.interp(l, x, r), np.interp(l, x, b))
# --------------------------------------------------- data sets: hosts (class, shell, patch, star mass, light sums) and pairs (host, R, V, weight)
def skyset(part="both", o=MAIN):
    d = np.load(os.path.join(W, "hosts_sky.npz")); n = len(d["z"]); T, X_, D_, RT, RD, pt, ok = np.zeros((n, 11)), np.zeros((n, 11)), np.zeros((n, 11)), np.zeros((n, 11)), np.zeros((n, 11)), np.zeros(n, int), np.zeros(n, bool); z = d["z"]; wz = np.zeros(n); V2 = np.zeros((n, 11))
    for a, s in enumerate(("kids", "decade")):
        if part not in ("both", s): continue
        f = np.load(os.path.join(W, f"shear_{s}{o['src']}.npz")); i = f["idx"]; O, Or = f["O"], f["Or"]; q = O[:, 2].sum() / (O[:, 3].sum()) ; e2 = 1.
        k = i; T[k], X_[k], D_[k], RT[k], RD[k] = O[:, 0], O[:, 1], O[:, 2], Or[:, 0], Or[:, 2]; pt[k] = f["pt"] + 20 * a; ok[k] = True
        v = (O[:, 1, 3:9] ** 2).sum() / O[:, 2, 3:9].sum(); s_ = 1 / v; T[k] *= s_; X_[k] *= s_; D_[k] *= s_; RT[k] *= s_; RD[k] *= s_                                   # weights of the two shape catalogues put on inverse variance, from the cross signal
        b = np.clip(((z[k] - .05) / .01).astype(int), 0, 26); w = D_[k][:, 2:8].sum(1); wz[k] = (np.bincount(b, w, 27) / np.maximum(np.bincount(b, minlength=27), 1))[b]
    ok &= ~d["hid"]; q = np.searchsorted(SH, z, "right") - 1; c = np.digitize(d["lm"], EB) - 1; new = np.cumsum(ok) - 1; I = d["I"]; k = ok[I]; w = wz[I]; cp = complete(d["R"], d["rc"]) if o["comp"] else np.ones(len(I)); return dict(c=c[ok], q=q[ok], pt=pt[ok], lm=d["lm"][ok], T=T[ok], X=X_[ok], D=D_[ok], RT=RT[ok], RD=RD[ok], wz=wz[ok], red=d["red"][ok], I=new[I[k]], R=d["R"][k].astype(float), V=np.abs(d["V"][k]).astype(float), cp=cp[k], lc=d["lc"][k])
def boxset(nm, share, noise=.12, ext=1.6, keep=1., s_star=1.):
    """share[class, shell]: weight of each shell in the sky's stacks; every shell counts the box's hosts again with its own limit for companions"""
    d = np.load(os.path.join(W, f"box_{nm}_{noise}_{ext}.npz")); A = np.pi * (RED[1:] ** 2 - RED[:-1] ** 2); fe = np.geomspace(50, 50 * 2 ** 5.5, 45); fA = np.pi * (fe[1:] ** 2 - fe[:-1] ** 2); rm = np.sqrt((fe[1:] ** 2 + fe[:-1] ** 2) / 2); out = []; off = 0; rng = np.random.default_rng(5)
    for ax in range(3):
        O = d[f"O{ax}"].astype(float); cum = np.cumsum(O, 1); In = cum[:, :-1] + .5 * O[:, 1:]; ds = In / (np.pi * rm ** 2) - O[:, 1:] / fA; lm = d[f"lm{ax}"]; ds = (ds + 10 ** lm[:, None] / (np.pi * rm ** 2)) / 1e6; Y = (ds * fA).reshape(len(ds), 11, 4).sum(2) / A; c = np.digitize(lm, EB) - 1; I, R, V, lc = (d[f"{k}{ax}"] for k in ("I", "R", "V", "lc")); lost = d[f"lost{ax}"] > 0; kp = ~lost | (rng.random(len(lost)) < keep)
        for q in range(5):
            k = kp & (lc > LIM[q]); out.append(dict(c=c, q=np.full(len(c), q), pt=d[f"pt{ax}"] + 16 * ax, lm=lm, Y=Y, I=I[k] + off, R=R[k].astype(float), V=np.abs(V[k]).astype(float), lc=lc[k])); off += len(c)
    D = {k: np.concatenate([x[k] for x in out]) for k in out[0]}; sh = share[np.clip(D["c"], 0, 4), D["q"]]; D["wz"] = np.zeros(len(D["c"])); D["share"] = share; cen = D["c"] * 5 + D["q"]
    for a in ALL:                                                          # hosts' weight so that shell q holds share[a, q] of the class's companions
        for q in range(5): h = (D["c"] == a) & (D["q"] == q); u = h[D["I"]] & (D["R"] < RC[a]); nt = (u & (D["V"] < 1500)).sum() - (u & (D["V"] > 2500)).sum(); D["wz"][h] = share[a, q] / nt if nt > 0 and share[a, q] > 0 else 0.
    D["D"] = np.repeat(D["wz"][:, None], 11, 1) * A[None] / A[4]; D["T"] = D["Y"] * D["D"]; D["X"] = 0 * D["T"]; D["RT"] = 0 * D["T"]; D["RD"] = D["D"]; D["cp"] = np.ones(len(D["I"])); return D
def company(D, a, rv=1.):
    """companions inside RC and 1,500 km/s less chance ones (those at 2,500 to 4,000 km/s, by shell)"""
    n = len(D["c"]); u = D["R"] < RC[a] * rv; m = np.bincount(D["I"][u & (D["V"] < 1500)], minlength=n).astype(float); f = np.bincount(D["I"][u & (D["V"] > 2500)], minlength=n); h = D["c"] == a; b = np.bincount(D["q"][h], f[h], 5) / np.maximum(np.bincount(D["q"][h], minlength=5), 1); return m - b[D["q"]]
def shares(D):
    s = np.zeros((5, 5))
    for a in ALL: h = D["c"] == a; n = company(D, a); s[a] = np.maximum(np.bincount(D["q"][h], (n * D["wz"])[h], 5), 0); s[a] /= s[a].sum()
    return s
def reduce(D, a, o=MAIN, sel=None):
    """sums per patch: light [patch, 5, 11], speeds [patch, ring, bin], speeds with weights squared, number profile [patch, ring, near or far]"""
    h = (D["c"] == a) & (True if sel is None else sel); n = company(D, a) if o["count"] else np.ones(len(D["c"])); up, pt = np.unique(D["pt"][h], return_inverse=True); NPT = len(up); L = np.zeros((NPT, 6, 11))
    for j, k in enumerate(("T", "X", "D", "RT", "RD")): v = D[k][h] * n[h, None]; [np.add.at(L[:, j], pt, v)]
    np.add.at(L[:, 5], pt, (D["X"][h] * n[h, None]) ** 2); at = np.full(len(D["c"]), -1); at[h] = pt; p = at[D["I"]]; w = D["wz"][D["I"]]; ev = np.geomspace(o["vin"], RC[a] * o["rv"], NRV + 1); u = (p >= 0) & (D["R"] >= ev[0]) & (D["R"] < ev[-1]) & (D["V"] < VM[a]); r = np.clip(np.digitize(D["R"][u], ev) - 1, 0, NRV - 1); b = np.minimum((D["V"][u] / 40).astype(int), 99); H, H2 = np.zeros((NPT, NRV, 100)), np.zeros((NPT, NRV, 100)); np.add.at(H, (p[u], r, b), w[u]); np.add.at(H2, (p[u], r, b), w[u] ** 2)
    er = np.geomspace(40, RC[a] * 1.42, NFR + 1); u = (p >= 0) & (D["R"] >= 40) & (D["R"] < er[-1]) & ((D["V"] < 1500) | (D["V"] > 2500)); N, N2 = np.zeros((NPT, NFR, 2)), np.zeros((NPT, NFR, 2)); r = np.digitize(D["R"][u], er) - 1; r = np.clip(r, 0, NFR - 1); f = (D["V"][u] > 2500).astype(int); ww = (w / D["cp"])[u]; np.add.at(N, (p[u], r, f), ww); np.add.at(N2, (p[u], r, f), ww ** 2)
    ew = np.histogram(D["R"][(p >= 0) & (D["V"] < VM[a])], ev, weights=None)[0]; vw = n[h] * D["wz"][h]; return dict(L=L, H=H, H2=H2, N=N, N2=N2, ev=ev, er=er, ms=(vw * 10 ** D["lm"][h]).sum() / vw.sum(), a=a, nh=int(h.sum()), np=float((n[h]).sum()), pairs=int(ew.sum()))
# --------------------------------------------------- halo, tracers, Jeans
RG = np.geomspace(3, 20000, 700); LG = np.log(RG); RHO = 2.775e11 * .49 / 1e9; TZ = lambda y, x: (.5 * (y[..., 1:] + y[..., :-1]) * np.diff(x)).sum(-1)
def r200(M, z=.17): return (3 * M / (4 * np.pi * 200 * RHO * (.3 * (1 + z) ** 3 + .7))) ** (1 / 3)
def cM(M): return 10 ** (.82 - .097 * np.log10(M / 1e12 * .7))                                                        # Dutton and Maccio 2014 near z 0.17
def nfwds(M, c, R):
    """excess surface density, Msun/pc^2, analytic"""
    rs = r200(M) / c; x = np.maximum(R / rs, 1e-6); d = M / (4 * np.pi * rs ** 3 * (np.log1p(c) - c / (1 + c))); y = np.where(np.abs(x - 1) < 1e-4, 1.0002, x); t = np.where(y < 1, np.arccosh(np.maximum(1 / y, 1)) / np.sqrt(np.abs(1 - y * y)), np.arccos(np.minimum(1 / y, 1)) / np.sqrt(np.abs(y * y - 1))); S = 2 * rs * d * (1 - t) / (y * y - 1); Sm = 4 * rs * d * (t + np.log(y / 2)) / (y * y); return (Sm - S) / 1e6
_sub = np.geomspace(RED[:-1], RED[1:], 9, axis=1); _sa = np.pi * (_sub[:, 1:] ** 2 - _sub[:, :-1] ** 2); _sr = np.sqrt((_sub[:, 1:] ** 2 + _sub[:, :-1] ** 2) / 2); ring = lambda f: (f(_sr) * _sa).sum(1) / _sa.sum(1)
def lightfit(Y, e, ms, a, o):
    use = (RED[:-1] >= o["rin"]) & (RED[1:] <= RC[a] * o["rout"]); st = ring(lambda R: ms / (np.pi * R * R) / 1e6); f = lambda p: np.r_[((ring(lambda R: nfwds(np.exp(p[0]), np.exp(p[1]), R)) + st - Y) / e)[use], (p[1] - np.log(cM(np.exp(p[0])))) / (o["sc"] * LT)]; best = min((least_squares(f, [m0 * LT, np.log(cM(10 ** m0))], bounds=([10 * LT, np.log(1.)], [16.5 * LT, np.log(40.)])) for m0 in (12.3, 13.5, 14.5)), key=lambda q: q.cost); return np.exp(best.x[0]), np.exp(best.x[1]), 2 * best.cost, int(use.sum())
def nuf(p, r): return (r / p[1]) ** -p[0] * (1 + r / p[1]) ** (p[0] - 3)
_ch = np.cosh(np.linspace(0, 7, 260)); _tt = np.linspace(0, 7, 260)
def surf(p, R): r = np.outer(R, _ch); return 2 * TZ(nuf(p, r) * r, _tt)
def numberfit(N, N2, er):
    A = np.pi * (er[1:] ** 2 - er[:-1] ** 2); y = (N[:, 0] - N[:, 1]) / A; s = np.sqrt(N2.sum(1) + N2.sum() * 1e-4) / A; x = np.sqrt((er[1:] ** 2 + er[:-1] ** 2) / 2)
    def f(q):                                                                                                         # amplitude and a flat surplus of neighbours solved for, neither below nothing
        m = surf((q[0], np.exp(q[1])), x); w = 1 / s ** 2; mm, m1, w1, my, y1 = (w * m * m).sum(), (w * m).sum(), w.sum(), (w * m * y).sum(), (w * y).sum(); D_ = mm * w1 - m1 * m1; k, b_ = (my * w1 - y1 * m1) / D_, (y1 * mm - my * m1) / D_
        if b_ < 0: k, b_ = my / mm, 0.
        return (k * m + b_ - y) / s
    b = min((least_squares(f, [g, np.log(r0)], bounds=([0, np.log(15)], [2.2, np.log(3000)])) for g in (.5, 1.3) for r0 in (100, 400)), key=lambda q: q.cost); return (b.x[0], np.exp(b.x[1])), 2 * b.cost
def spread2(nu, M, c, ms, beta, ev):
    """line of sight spread squared in the rings of speeds, for the halo that light asks for; averaged over the companions"""
    rs = r200(M) / c; m = M * (np.log1p(RG / rs) - RG / (RG + rs)) / (np.log1p(c) - c / (1 + c)) + ms; n = nuf(nu, RG); y = n * RG ** (2 * beta) * G * m / RG; cc = np.r_[0, np.cumsum((.5 * (y[1:] + y[:-1]) * np.diff(LG))[::-1])][::-1]; ns = cc * RG ** (-2 * beta); R = np.sqrt(ev[1:] * ev[:-1]); R = np.concatenate([R * k for k in (.93, 1.07)]); r = np.outer(R, _ch); s = np.exp(np.interp(np.log(r), LG, np.log(np.maximum(ns, 1e-300)))); v = TZ(s * r * (1 - beta * (R[:, None] / r) ** 2), _tt) / TZ(nuf(nu, r) * r, _tt); return v.reshape(2, -1).mean(0)
def speedfit(H, H2, s2, a, o, x0=None):
    nb = int(VM[a] / 40); H = H[:, :nb]; H2 = H2[:, :nb]; k = H.sum() / H2.sum(); h = H * k; E = VB[:nb + 1]
    def ll(q):
        sg = np.sqrt(np.exp(q[0]) * s2 + 2 * 15. ** 2); d = q[1] * LT; t = sg[:, None] * np.exp(d * GX - d * d)[None]; c = (erf(E[None, None] / (t[..., None] * 2 ** .5)) * GW[None, :, None]).sum(1); p = np.diff(c, axis=1) / c[:, -1:]; f = 1 / (1 + np.exp(-q[2:])); f = f[:, None]; return -(h * np.log((1 - f) * p + f / nb)).sum() + (q[2:] ** 2).sum() * 1e-4
    best = minimize(ll, np.r_[0., .12, np.full(len(s2), -2.)] if x0 is None else x0, method="L-BFGS-B", bounds=[(-4, 4), (0, .45)] + [(-9, 5)] * len(s2)); return best.x, best.fun
def solve(r, w=None, o=MAIN, x0=None, Y=None, e=None):
    """one estimate from patches weighted w; returns ln S, halo mass, concentration, chi2 of the light, ln spread, mixture"""
    w = np.ones(len(r["L"])) if w is None else w; s = lambda x: np.tensordot(w, x, 1); L = s(r["L"]); a = r["a"]; y = L[0] / L[2] - L[3] / L[4] if Y is None else Y; B = (L[2] / L[4]) / ((r["L"][:, 2, 8:].sum()) / r["L"][:, 4, 8:].sum()) if o["boost"] else 1.; e = np.sqrt(L[5]) / L[2] if e is None else e; M, c, x2, nr = lightfit(y * B, e, r["ms"], a, o); nu, xn = numberfit(s(r["N"]), s(r["N2"]), r["er"]); s2 = spread2(nu, M, c, r["ms"], o["beta"], r["ev"]); q, l = speedfit(s(r["H"]), s(r["H2"]), s2, a, o, x0); return dict(lnS=q[0], M=M, c=c, x2=x2, nr=nr, nu=nu, xn=xn, s2=s2, q=q, Y=y, e=e)
def jack(r, o=MAIN, e=None):
    b = solve(r, None, o, e=e); n = len(r["L"]); J = np.array([solve(r, (np.arange(n) != p) * 1., o, b["q"], e=b["e"])["lnS"] for p in range(n)]); b["err"] = float(np.sqrt((n - 1) / n * ((J - J.mean()) ** 2).sum())); return b
