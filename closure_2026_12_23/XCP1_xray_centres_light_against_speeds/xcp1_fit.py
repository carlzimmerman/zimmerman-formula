"""XCP1 step 3: S = pull on galaxies over pull on light for a stack of clusters in units of the X-ray mass (R / R200X, v / V200X, light / (M / R200^2)); one function for sky and simulated twins. The stack is laid on a cluster of 3e14 Msun at redshift 0.17 and handed to PRH1's NFW, Jeans and speed fits.
No galaxy is singled out as the centre: places are taken from the X-ray centre, speeds from the median of the cluster's own galaxies."""
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "PRH1_pressure_of_halos")); import prh1_fit as F; from prh1_fit import np, least_squares, LT, CC, X, P, time, T0; from xcp1_units import *
MR = 3e14; ZR = .17; R0 = F.r200(MR); V0 = float(v200(MR, ZR)); S0 = MR / R0 ** 2 / 1e6; EK = EDS * R0; EV = np.array([.1, .2, .35, .5, .7, 1.]); ER = np.geomspace(.08, 1.3, 11); NMIN = 8; MAIN = dict(lo=.2, hi=1.5, sc=.15, beta=0., rv=1., src="far", dil=False, nmin=NMIN)
_sub = np.geomspace(EK[:-1], EK[1:], 9, axis=1); _a = np.pi * (_sub[:, 1:] ** 2 - _sub[:, :-1] ** 2); _r = np.sqrt((_sub[:, 1:] ** 2 + _sub[:, :-1] ** 2) / 2); ring = lambda f: (f(_r) * _a).sum(1) / _a.sum(1)
def nfwS(M, c, R):
    rs = F.r200(M) / c; x = np.maximum(R / rs, 1e-6); d = M / (4 * np.pi * rs ** 3 * (np.log1p(c) - c / (1 + c))); y = np.where(np.abs(x - 1) < 1e-4, 1.0002, x); t = np.where(y < 1, np.arccosh(np.maximum(1 / y, 1)) / np.sqrt(np.abs(1 - y * y)), np.arccos(np.minimum(1 / y, 1)) / np.sqrt(np.abs(y * y - 1))); return 2 * rs * d * (1 - t) / (y * y - 1) / 1e6
TK = ring(lambda R: F.nfwds(MR, 4.5, R)); USE = lambda o: (EDS[:-1] >= o["lo"] * .97) & (EDS[1:] <= o["hi"] * 1.05)
def middle(R, V, vx, win):
    """the cluster's own speed: the fullest window of +- V200X inside R200X and <win> km/s, then the median of the galaxies within 2 V200X of it, ten times. Returns middle, members inside R200X"""
    v = V[(R < 1.) & (np.abs(V) < win + 2 * vx)]
    if len(v) < 3: return 0., 0
    s = np.sort(v); c = s[np.abs(s) < win]
    if not len(c): return 0., 0
    m = c[np.argmax(np.searchsorted(s, c + vx) - np.searchsorted(s, c - vx) - 1e-5 * np.abs(c))]
    for _ in range(10): q = v[np.abs(v - m) < 2 * vx]; m2 = np.median(q); done = m2 == m; m = m2
    return m, int((np.abs(v - m) < 2 * vx).sum())
WIN = lambda ty: np.where(np.char.startswith(ty, "photo"), 4500., 1500.)
def settle(C, o=MAIN):
    """middles and members of all clusters; galaxies as seen from the middle in units of V200X"""
    st = np.searchsorted(C["I"], np.arange(len(C["z"]) + 1)); m, n = np.zeros(len(C["z"])), np.zeros(len(C["z"]), int)
    for i in range(len(m)): s = slice(st[i], st[i + 1]); m[i], n[i] = middle(C["R"][s], C["V"][s], C["vx"][i], C["win"][i])
    C["n"] = n; C["mid"] = m; C["x"] = np.abs(C["V"] - m[C["I"]]) / C["vx"][C["I"]]; return C
def weights(C, o=MAIN):
    """each cluster counts by what it can say: light noise, number of members, and an own scatter of 0.35 in ln S"""
    u = USE(o); vl = 1 / np.maximum((C["D"][:, u] * TK[u] ** 2).sum(1), 1e-30); C["g"] = vl; return np.where((C["n"] >= o["nmin"]) & (vl < 25.), 1 / (np.minimum(vl, 25) + 3. / np.maximum(C["n"], 1) + .35 ** 2), 0.)
def reduce(C, w, grp, o=MAIN):
    """sums per group for the jackknife"""
    ok = w > 0; up, p = np.unique(grp[ok], return_inverse=True); k = len(up); L = np.zeros((k, 7, 10)); wg = (w * C["g"])[ok, None]
    for j, q in enumerate(("T", "X", "D", "RT", "RD", "DQ")): np.add.at(L[:, j], p, C[q][ok] * wg)
    np.add.at(L[:, 6], p, C["VT"][ok] * wg ** 2); at = np.full(len(w), -1); at[ok] = p; I = C["I"]; b = at[I]; wi = w[I] / np.maximum(C["n"][I], 1); ev = EV * o["rv"]; q = (b >= 0) & (C["R"] >= ev[0]) & (C["R"] < ev[-1]) & (C["x"] * V0 < 4000); r = np.digitize(C["R"][q], ev) - 1; vb = np.minimum((C["x"][q] * V0 / 40).astype(int), 99); H, H2 = np.zeros((k, 5, 100)), np.zeros((k, 5, 100)); np.add.at(H, (b[q], r, vb), wi[q]); np.add.at(H2, (b[q], r, vb), wi[q] ** 2)
    x = C["x"] * V0; q = (b >= 0) & (C["R"] >= ER[0]) & (C["R"] < ER[-1]) & ((x < 2000) | ((x > 3000) & (x < 5000))); r = np.digitize(C["R"][q], ER) - 1; f = (x[q] > 3000).astype(int); cp = C["cp"][q]; N, N2 = np.zeros((k, 10, 2)), np.zeros((k, 10, 2)); np.add.at(N, (b[q], r, f), wi[q] / cp); np.add.at(N2, (b[q], r, f), (wi[q] / cp) ** 2); return dict(L=L, H=H, H2=H2, N=N, N2=N2, ev=ev * R0, er=ER * R0)
def lightfit(y, e, q, o):
    u = USE(o); f = lambda p: np.r_[((lambda D, S: D * (1 + q * S))(ring(lambda R: F.nfwds(np.exp(p[0]), np.exp(p[1]), R)), ring(lambda R: nfwS(np.exp(p[0]), np.exp(p[1]), R))) - y)[u] / e[u], (p[1] - np.log(F.cM(np.exp(p[0])))) / (o["sc"] * LT)]; b = min((least_squares(f, [m * LT, np.log(4.5)], bounds=([12 * LT, 0.], [16.3 * LT, np.log(25.)])) for m in (14., 14.7)), key=lambda t: t.cost); return np.exp(b.x[0]), np.exp(b.x[1]), 2 * b.cost, int(u.sum())
def solve(r, w=None, o=MAIN, x0=None, y=None, e=None):
    w = np.ones(len(r["L"])) if w is None else w; s = lambda t: np.tensordot(w, t, 1); L = s(r["L"]); y = L[0] / L[2] - L[3] / np.maximum(L[4], 1e-30) if y is None else y; e = np.sqrt(L[6]) / L[2] if e is None else e
    if o["dil"]: B = L[2] / L[4]; y = y * np.maximum(B / B[-2:].mean(), 1.)
    M, c, x2, nr = lightfit(y, e, L[5] / L[2], o); nu, xn = F.numberfit(s(r["N"]), s(r["N2"]), r["er"]); s2 = F.spread2(nu, M, c, 0., o["beta"], r["ev"]); q, _ = F.speedfit(s(r["H"]), s(r["H2"]), s2, 4, F.MAIN, x0); return dict(lnS=float(q[0]), M=M / MR, c=c, x2=x2, nr=nr, nu=nu, s2=s2, q=q, y=y, e=e, sp=float(np.sqrt(np.exp(q[0]) * s2.mean()) / V0), cross=L[1] / L[2], rnd=L[3] / np.maximum(L[4], 1e-30))
def jack(r, o=MAIN, e=None):
    b = solve(r, None, o, e=e); n = len(r["L"]); J = np.array([[(t := solve(r, (np.arange(n) != p) * 1., o, b["q"], e=b["e"]))["lnS"], np.log(t["M"]), np.log(t["sp"])] for p in range(n)]); b["err"], b["errM"], b["errsp"] = (float(q) for q in np.sqrt((n - 1) / n * ((J - J.mean(0)) ** 2).sum(0))); return b
