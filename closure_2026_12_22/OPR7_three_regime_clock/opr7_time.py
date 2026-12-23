"""OPR7 G8: a round halo of the clock followed in time through mu(tau). kpc, Gyr, Msun.
Clock depth Z = |Xi|/a0 from the action's own static equation at every instant (it holds no time derivative): minimum of int r^2 [u^2/2 - J(u) + eta(u, mu Z)] - (4 pi G/a0) rho_c Z, u = -Z'.
Shells of charge: r'' = -G (M_b + M_c)/r^2 + a0 u. Baryons fixed (Hernquist, scale 1.5 kpc (M_b/1e10)^0.35). Stops at the first crossing of shells.
python3 -B opr7_time.py check | run <footing> <M_b> <q/M_b or max> <theta> <mu_L> <z_s> <w> <mu_start> | cloud <footing> <M_b> <q/M_b> <theta> <mu_L> <r0>"""
import os, sys, json, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "CLF3_soft_where_held"))
import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq
import clf3_term as T
GN = 4.49850e-6; A0 = {"canonical": 9.3603e-11 * 3.15576e16 ** 2 / 3.0856776e19, "alt": 1.1312e-10 * 3.15576e16 ** 2 / 3.0856776e19}; MUE = 8.9e6
law = T.law; Jp = T.Jp; J = lambda v: np.where(v < 1e-3, v ** 3 / 3 - v ** 4 / 4, v * v / 2 - v + np.log1p(v)); Ln = lambda v: np.where(v < 1e-3, v * v / 2 - v ** 3 / 3, v - np.log1p(v))
def parts(u, S, th):
    """eta, s = -eta_u, eta_S, s_u, s_S, eta_SS"""
    w = T.u1of(S, th); X = w * w / (1 + w); a = u < X; b = (~a) & (u < w); d = w - X; Jw = X
    eta = np.where(a, S * S / 2 - th * Ln(u), np.where(b, th * (Jw * (w - u) - (J(w) - J(u))), 0)); s = np.where(a, th * u / (1 + u), np.where(b, th * (Jw - Jp(u)), 0)); eS = np.where(a, S, np.where(b, S * (w - u) / d, 0))
    Jpp = lambda v: v * (2 + v) / (1 + v) ** 2; su = np.where(a, th / (1 + u) ** 2, np.where(b, -th * Jpp(u), 0)); sS = np.where(b, S / d, 0); ess = np.where(a, 1.0, np.where(b, (w - u) / d + S * (d - (w - u) * (1 - Jpp(w))) / d ** 2 * S / (th * d * Jpp(w)), 0)); return eta, s, eS, su, sS, ess
class Clock:
    def __init__(s, a0, th, r): s.a0, s.th, s.r = a0, th, r; s.h = np.diff(r); s.m = 0.5 * (r[1:] + r[:-1]); s.wt = (r[1:] ** 3 - r[:-1] ** 3) / 3 / s.h; s.Z = None
    def en(s, Z, mu, dQ): u = (Z[:-1] - Z[1:]) / s.h; zm = 0.5 * (Z[1:] + Z[:-1]); u = np.abs(u); return float((s.wt * s.h * (u * u / 2 - J(u) + parts(u, mu * zm, s.th)[0]) - dQ * zm).sum() + 0.5 * s.r[-1] ** 2 * (mu + 1 / s.r[-1]) * Z[-1] ** 2)
    def solve(s, mu, dQ, tol=1e-10):
        """dQ = G dM_c/a0 per cell"""
        n = len(s.r)
        if s.Z is None: q = dQ.sum(); s.Z = q / np.maximum(s.r, 3 * s.r[np.searchsorted(np.cumsum(dQ), q / 2)]) * np.exp(-mu * s.r)
        Z = s.Z; bc = s.r[-1] ** 2 * (mu + 1 / s.r[-1]); wh = s.wt * s.h
        for it in range(200):
            u = (Z[:-1] - Z[1:]) / s.h; sg = np.where(u < 0, -1.0, 1.0); u = np.abs(u); zm = 0.5 * (Z[1:] + Z[:-1]); _, s_, eS, su, sS, ess = parts(u, mu * zm, s.th); F = sg * (u / (1 + u) - s_); Fu = np.maximum(1 / (1 + u) ** 2 - su, 1e-12); FZ = -sg * mu * sS; B = mu * eS; BZ = np.maximum(mu * mu * ess, 0)
            g = np.zeros(n); D = np.zeros(n); g[:-1] += wh * (F / s.h + B / 2) - dQ / 2; g[1:] += wh * (-F / s.h + B / 2) - dQ / 2; D[:-1] += wh * (Fu / s.h ** 2 + FZ / s.h + BZ / 4); D[1:] += wh * (Fu / s.h ** 2 - FZ / s.h + BZ / 4); O = wh * (-Fu / s.h ** 2 + BZ / 4); g[-1] += bc * Z[-1]; D[-1] += bc
            st = solve_banded((1, 1), np.vstack([np.r_[0, O], D, np.r_[O, 0]]), -g); t = 1.0; slope = float((g * st).sum())
            if not np.isfinite(slope): raise FloatingPointError("clock equation")
            if np.max(np.abs(st)) < tol * Z[0]: Z = Z + st; break
            E0 = s.en(Z, mu, dQ)
            while t > 1e-7 and ((Z + t * st).min() <= 0 or s.en(Z + t * st, mu, dQ) > E0 + 1e-4 * t * min(slope, 0) + 1e-13 * abs(E0)): t /= 2
            Z = Z + t * st
            if t * np.max(np.abs(st)) < tol * Z[0]: break
        s.its = it + 1; s.Z = Z; s.u = (Z[:-1] - Z[1:]) / s.h; return s.u
def baryons(Mb): a = 1.5 * (Mb / 1e10) ** 0.35; return (lambda r: Mb * r * r / (r + a) ** 2), (lambda r: -GN * Mb / (r + a))
def static(a0, th, Mbf, mu, R, fam, n=1500):
    """static held state with its charge ending at R: outside from CLF3's family, inside H_u = baryons + stiffness charge. Returns r, u, charge inside r"""
    lnA, x, S, u, Ph = fam[:5]; k = mu; XR = R * k; j = int(np.clip(np.searchsorted(-x, -XR), 1, len(x) - 1)); w = (x[j - 1] - XR) / (x[j - 1] - x[j]); at = lambda A: np.exp((1 - w) * np.log(A[j - 1]) + w * np.log(A[j]))
    with np.errstate(all="ignore"): SA, uA, FA = at(S), at(u), at(Ph) / XR ** 2
    HA = uA - FA; g = np.isfinite(HA) & (HA > 0); lh, ls = np.log(HA[g]), np.log(SA[g]); r = np.geomspace(2e-3 * R, R, n); X = r * k; nb = GN * Mbf(r) / r ** 2 / a0
    def held(nn, s): a = T.u1of(s, th); Xx = a * a / (1 + a); lo = 0.5 * ((nn - th) + math.sqrt((nn - th) ** 2 + 4 * nn)); b = (nn - th * Xx) / (1 - th); mid = float(law(max(b, 0))) if b > 0 else 0; v = float(law(nn)) if nn >= Xx else (mid if mid >= Xx else lo); return v, min(max((a - max(v, Xx)) / (a - Xx), 0), 1)
    def go(C, full=False):
        s = math.exp(np.interp(math.log(nb[-1] + C / XR ** 2), lh, ls)); U = np.empty(n)
        for i in range(n - 1, 0, -1): a, b = X[i], X[i - 1]; dx = a - b; v0, w0 = held(max(nb[i] + C / a ** 2, 1e-12), s); U[i] = v0; c = 0.5 * (a + b); v1, w1 = held(max(0.5 * (nb[i] + nb[i - 1]) + (C - dx / 2 * a * a * s * w0) / c ** 2, 1e-12), s + dx / 2 * v0); s2 = s + dx * v1; C -= dx * c * c * (s + dx / 2 * v0) * w1; s = s2
        v0, w0 = held(max(nb[0] + C / X[0] ** 2, 1e-12), s); U[0] = v0; e = C - X[0] ** 3 * s * w0 / 3; return U if full else e
    if go(0.0) >= 0: C = 0.0
    else:
        hi = -2 * go(0.0)
        while go(hi) < 0: hi *= 2
        C = brentq(go, 0, hi, xtol=1e-14 * hi, rtol=1e-12)
    U = go(C, True); return r, U, U * a0 * r ** 2 / GN - Mbf(r)
def edge_for(q, *a):
    f = lambda lR: static(*a[:4], math.exp(lR), a[4], n=500)[2][-1] / q - 1; mu = a[3]; g = np.linspace(math.log(0.05 * min(1 / mu, 30)), math.log(min(8 / mu, 900)), 40); p = None
    for y in g:
        try: v = f(y)
        except Exception: v = None
        if p and v is not None and p[1] < 0 <= v: return math.exp(brentq(f, p[0], y, xtol=1e-6))
        if v is not None: p = (y, v)
    return None
# history: mu(t) from z_s, w with KD1's background (h 0.674)
def times():
    h = 0.674; H0 = h * 0.1022712; Om = (0.120940 + 0.0224) / h ** 2; za = np.linspace(math.log(1 / 60), math.log(8.0), 20001); a = np.exp(za); H = H0 * np.sqrt(Om / a ** 3 + 1 - Om); t = 2 / (3 * H[0]) + np.concatenate([[0], np.cumsum(0.5 * (1 / H[1:] + 1 / H[:-1]) * np.diff(za))]); return t, za
TT, LA = times()
def muhist(mL, zs, w): return lambda t: mL * math.exp(0.5 * math.log(MUE / mL) * (1 - math.tanh((np.interp(t, TT, LA) + math.log(1 + zs)) / w)))
class Halo:
    def __init__(s, ft, Mb, th, ri, dMc, mu, ngrid=800, rmax=1500.0, vi=None):
        s.a0, s.Mb = A0[ft], Mb; s.Mbf, s.phb = baryons(Mb); s.b = ri.copy(); s.v = np.zeros_like(ri) if vi is None else vi; s.dM = dMc; s.Mc = np.concatenate([[0], np.cumsum(dMc)]); s.ck = Clock(s.a0, th, np.concatenate([[0.0], np.geomspace(0.03, 1, 60)[:-1], np.linspace(1, 70 * (Mb / 1e10) ** 0.4, 560)[:-1] if Mb > 10 else np.linspace(1, 70, 560)[:-1], np.geomspace(70 * (Mb / 1e10) ** 0.4 if Mb > 10 else 70, rmax, 120)])); s.th = th; s.force(mu)
    # shells: outer faces b[i] carry the motion; charge between faces is uniform
    def cells(s): f = np.concatenate([[0], s.b]); return np.interp(s.ck.r ** 3, f ** 3, s.Mc)
    def force(s, mu):
        Mg = s.cells(); s.ck.solve(mu, GN * np.diff(Mg) / s.a0); c = s.ck; zm = 0.5 * (c.Z[1:] + c.Z[:-1]); I = np.concatenate([[0], np.cumsum(mu * parts(np.abs(c.u), mu * zm, s.th)[2] * c.wt * c.h)])
        f = (GN * s.Mc[1:] / s.a0 - np.interp(s.b ** 3, c.r ** 3, I)) / s.b ** 2; s.ub = np.sign(f) * T.uof(np.maximum(np.abs(f), 1e-14), mu * np.interp(s.b, c.r, c.Z), s.th)[0]           # the pull at a shell from its own flux: exact below the grid
        s.gN = GN * (s.Mbf(s.b) + s.Mc[1:]) / s.b ** 2; s.acc = -s.gN + s.a0 * s.ub; s.mu = mu; return s.acc
    def om2(s):
        """local ringing rate squared: 4 pi G rho H'/(1-H') with H' from the static state, plus gravity over radius"""
        f = np.r_[0, s.b]; rho = s.dM / (4 * math.pi / 3 * np.diff(f ** 3)); rho = np.maximum(rho, np.r_[rho[1:], 0]); u = np.abs(s.ub); return 4 * math.pi * GN * rho * np.maximum((1 + u) ** 2 - 1, s.th / (1 - s.th)) + s.gN / s.b
    def relax(s, mu, n=3000, tol=1e-7):
        """to the rest state of the discrete equations themselves, so that nothing but the switch sets it ringing"""
        for i in range(n):
            st = 0.5 * s.acc / s.om2(); g = np.diff(np.r_[0, s.b]); lim = 0.2 * np.minimum(g, np.r_[g[1:], g[-1]]); s.b = s.b + np.clip(st, -lim, lim); s.force(mu)
            if np.max(np.abs(s.acc / s.gN)) < tol: break
        return float(np.max(np.abs(s.acc / s.gN))), i + 1
    def energy(s):
        bm = 0.5 * (np.r_[0, s.b[:-1]] + s.b); fm = np.r_[s.dM[:-1] / 2 + s.dM[1:] / 2, s.dM[-1] / 2]; kin = 0.5 * float((fm * s.v ** 2).sum())          # charge at the faces
        g = np.geomspace(1e-3, 3e3, 6000); M = np.interp(g ** 3, np.r_[0, s.b] ** 3, s.Mc); dM = np.diff(M); gm = 0.5 * (g[1:] + g[:-1]); grav = float((dM * s.phb(gm)).sum()) - GN * float((0.5 * (M[1:] + M[:-1]) * dM / gm).sum())
        dQ = GN * np.diff(s.cells()) / s.a0; clk = -s.a0 ** 2 / GN * s.ck.en(s.ck.Z, s.mu, dQ); return kin, grav, clk
    def pump(s, mudot):                                                                    # explicit part of dE/dt: -(a0^2/4 pi G) int eta_S Z mu'
        zm = 0.5 * (s.ck.Z[1:] + s.ck.Z[:-1]); eS = parts(np.abs(s.ck.u), s.mu * zm, s.th)[2]; return -s.a0 ** 2 / GN * mudot * float((s.ck.wt * s.ck.h * eS * zm).sum())
def follow(H, muf, t0, t1, dt0=None, rep=0.5, log=print, lawbar=1.0):
    t = t0; dt = dt0; E0 = sum(H.energy()); W = 0.0; rows = []; avg = np.zeros((2, len(H.b))); nx = t0; mu0 = muf(t0); e = 1e-5; steps = 0; mudot = lambda t: (muf(t + e) - muf(t - e)) / (2 * e); p0 = H.pump(mudot(t)); emax = 0
    def report():
        K, Wg, C = H.energy(); E = K + Wg + C; r8 = H.b[np.searchsorted(H.Mc[1:], 0.8 * H.Mc[-1])]; g = np.log10(H.gN / H.a0 / law(GN * H.Mbf(H.b) / H.b ** 2 / H.a0)); i = np.searchsorted(H.b, [0.5 * r8, r8]); return dict(t=t, mu=H.mu, edge=H.b[-1], r80=r8, kin=K, grav=Wg, clock=C, E=E, pumped=W, miss=E - E0 - W, d_half=g[i[0]], d_80=g[i[1]])
    log("   t Gyr      mu   edge  r(80%)   kinetic      gravity       clock     total-pumped-start / |start|   log10 pull/law at half and all of r(80%)")
    while t < t1 - 1e-9:
        if t >= nx - 1e-9: q = report(); rows.append(q); log(f"{t:8.3f} {q['mu']:8.4g} {q['edge']:6.1f} {q['r80']:6.1f}  {q['kin']:.3e} {q['grav']:.4e} {q['clock']:.4e}   {q['miss']/abs(E0):+.1e}   {q['d_half']:+.3f} {q['d_80']:+.3f}"); nx += rep
        om = math.sqrt(float(H.om2().max())); d = dt if dt else min(0.25 / om, 0.05 / max(abs(mudot(t)) / H.mu, 1e-3), 0.02); d = min(d, nx - t if nx > t else d, t1 - t); d = max(d, 1e-6)
        v = H.v + d / 2 * H.acc; b = H.b + d * v
        if np.any(np.diff(np.r_[0, b]) <= 0): i = int(np.argmin(np.diff(np.r_[0, b]))); q = report(); q["cross"] = dict(t=t, shell=i, charge=float(H.Mc[i] / H.Mc[-1]), r=float(H.b[i])); rows.append(q); log(f"shells cross at t {t:.3f} (after {t-t0:.3f} Gyr), r {H.b[i]:.2f} kpc, inside {100*H.Mc[i]/H.Mc[-1]:.1f} per cent of the charge"); return rows, None
        H.b = b; H.force(muf(t + d)); H.v = v + d / 2 * H.acc; p1 = H.pump(mudot(t + d)); W += d * (p0 + p1) / 2; p0 = p1; t += d; steps += 1
        if t > t1 - 1.0: avg += d * np.vstack([H.gN / H.a0, H.b])
        if steps % 2000 == 0: print(f"      .. t {t:.3f} step {steps}", flush=True)
    q = report(); rows.append(q); log(f"{t:8.3f} {q['mu']:8.4g} {q['edge']:6.1f} {q['r80']:6.1f}  {q['kin']:.3e} {q['grav']:.4e} {q['clock']:.4e}   {q['miss']/abs(E0):+.1e}   {q['d_half']:+.3f} {q['d_80']:+.3f}   ({steps} steps)")
    rb = avg[1]; ok = H.Mc[1:] <= 0.8 * H.Mc[-1]; dev = np.log10(avg[0] / law(GN * H.Mbf(rb) / rb ** 2 / H.a0)); return rows, (float(dev[ok][3:].min()), float(dev[ok][3:].max()))
def start(ft, Mb, q, th, mu, fam, ns=int(os.environ.get('OPR7_NS', 60))):
    a0 = A0[ft]; Mbf, _ = baryons(Mb); R = edge_for(q * Mb, a0, th, Mbf, mu / 1e3, fam)
    if R is None: return None
    r, U, Mc = static(a0, th, Mbf, mu / 1e3, R, fam); f = np.linspace(0, 1, ns + 1)[1:] ** 1.5; b = np.interp(f * Mc[-1], np.maximum.accumulate(np.maximum(Mc, 0)), r); b[-1] = R; keep = np.concatenate([[True], np.diff(b) > 1e-9]); b = b[keep]; f = f[keep]; return R, b, np.diff(np.r_[0, f]) * Mc[-1], (r, U, Mc)
if __name__ == "__main__":
    SC = os.environ["OPR7_SCRATCH"]; mode = sys.argv[1]; L = []
    def P(s): L.append(s); print(s, flush=True)
    if mode == "check":
        bad = 0
        def ck(ok, s):
            global bad; bad += not ok; P(("PASS " if ok else "FAIL ") + s)
        th = 0.8; fam = T.family(th); a0 = A0["canonical"]
        # the static solver against CLF3's edge for a compact body: charge 13.3 M_b, edge 53.1 kpc at 1e10, 6.3 per Mpc
        MB = lambda r: 1e10 * np.ones_like(r); r, U, Mc = static(a0, th, MB, 6.3e-3, 53.1, fam); ck(abs(Mc[-1] / 1e10 / 13.3 - 1) < 0.01, f"static state ending at CLF3's edge 53.1 kpc holds {Mc[-1]/1e10:.2f} M_b (CLF3's table: 13.3)")
        # ripples in a uniform charge, k >> mu
        rho = 1e6; mu = 0.1; b = np.linspace(0.25, 120, 960); H = Halo("canonical", 1.0, th, b, 4 * math.pi / 3 * rho * np.diff(np.r_[0, b] ** 3), mu, ngrid=4000, rmax=400.0); H.ck = Clock(a0, th, np.concatenate([[0.0], np.linspace(0.05, 200, 4000)])); a_0 = H.force(mu).copy(); k = 2 * math.pi / 6.0; xi = 1e-4 * np.sin(k * b) / b; H.b = b + xi; a_1 = H.force(mu) - a_0; s = (b > 10) & (b < 60); om = -float((a_1[s] * xi[s]).sum() / (xi[s] ** 2).sum()); th_ = -4 * math.pi * GN * rho * (mu ** 2 - th * k * k) / (mu ** 2 + (1 - th) * k * k) + 4 * math.pi * GN * rho / 3; ck(abs(om / th_ - 1) < 0.05, f"small ripples, wavelength 6 kpc: omega^2 {om:.2f} against {th_:.2f} per Gyr^2 from the growth law of G3 plus 4 pi G rho/3 from the falling background (4 pi G rho theta/(1-theta) = {4*math.pi*GN*rho*th/(1-th):.2f}): the charge rings, it does not clump")
        R, b, dM, _ = start("canonical", 1e10, 5.41, th, 6.3, fam); H = Halo("canonical", 1e10, th, b, dM, 6.3e-3); q = H.relax(6.3e-3); P(f"     rest state of the discrete equations: largest leftover pull {q[0]:.1e} of gravity after {q[1]} steps; edge {H.b[-1]:.2f} against {R:.2f} kpc"); R = H.b[-1]; b0 = H.b.copy(); rows, dv = follow(H, lambda t: 6.3e-3, 0, 5, rep=1.0, log=P); e = max(abs(q["edge"] / R - 1) for q in rows); ck(e < 0.02 and dv is not None, f"a static halo at constant mu stays put for 5 Gyr (edge moves by {100*e:.1f} per cent)"); ck(max(abs(q["miss"]) for q in rows) < 0.01 * abs(rows[0]["E"]), "energy kept to 1 per cent")
        H = Halo("canonical", 1e10, th, b0 * 1.03, dM, 6.3e-3); rows, dv = follow(H, lambda t: 6.3e-3, 0, 5, rep=1.0, log=P); ck(max(abs(q["miss"]) for q in rows) < 0.01 * abs(rows[0]["E"]), "energy kept to 1 per cent with the halo set ringing")
        P("ALL PASS" if not bad else f"{bad} FAIL"); open(f"{HERE}/opr7_time_check.out", "w").write("\n".join(L) + "\n"); sys.exit(bad > 0)
    ft, Mb, q, th, mL = sys.argv[2], float(sys.argv[3]), sys.argv[4], float(sys.argv[5]), float(sys.argv[6]); fam = T.family(th); KM = GN / A0[ft]; hm = T.halo(KM * Mb * (mL / 1e3) ** 2, th, fam); qm = 1 / hm[1]; q = 0.95 * qm if q == "max" else float(q)
    P(f"{mode} {ft} M_b {Mb:.0e} theta {th} mu_L {mL}: charge {q:.2f} M_b (the largest a compact body holds: {qm:.2f} M_b, edge {hm[0]/mL*1e3:.1f} kpc)")
    if mode == "power":                                                                    # ADDENDUM_A1: mu = mu_L (1+z)^p, from redshift z0 to today
        p, z0 = map(float, sys.argv[7:9]); muf = lambda t: mL / 1e3 * math.exp(-p * min(float(np.interp(t, TT, LA)), 0.7)); t0 = float(np.interp(-math.log(1 + z0), LA, TT)); tn = float(np.interp(0, LA, TT)); m0 = muf(t0) * 1e3; st = start(ft, Mb, q, th, m0, fam); se = start(ft, Mb, q, th, mL, fam)
        P(f"history p {p:g}: mu {m0:.3g} per Mpc at redshift {z0:g} ({t0:.2f} Gyr), {mL:g} today ({tn:.2f} Gyr). Static edge at the start {st[0] if st else None} kpc, static edge for the same charge today {se[0] if se else None} kpc")
        if st is None: P("no static start"); sys.exit()
        H = Halo(ft, Mb, th, st[1], st[2], m0 / 1e3); q = H.relax(m0 / 1e3); P(f"at rest to {q[0]:.0e} of gravity, edge {H.b[-1]:.2f} kpc"); rows, dv = follow(H, muf, t0, tn, log=P)
    elif mode == "run":
        zs, w, m0 = map(float, sys.argv[7:10]); muf_ = muhist(mL, zs, w); muf = lambda t: muf_(t) / 1e3; t0 = brentq(lambda t: math.log(muf_(t) / m0), 0.5, 13); st = start(ft, Mb, q, th, m0, fam); se = start(ft, Mb, q, th, mL, fam)
        P(f"history z_s {zs} w {w}: mu falls through {m0:g} per Mpc at {t0:.2f} Gyr, through 2 mu_L at {brentq(lambda t: math.log(muf_(t)/2/mL), 0.5, 13):.2f} Gyr. Static edge before {st[0] if st else None} kpc, static edge for the same charge at mu_L {se[0] if se else None} kpc")
        if st is None: P("no static start"); sys.exit()
        H = Halo(ft, Mb, th, st[1], st[2], m0 / 1e3); q = H.relax(m0 / 1e3); P(f"at rest to {q[0]:.0e} of gravity, edge {H.b[-1]:.2f} kpc"); rows, dv = follow(H, muf, t0, t0 + 10, log=P)
    else:
        r0 = float(sys.argv[7]); f = np.linspace(0, 1, 161)[1:]; b = r0 * f; H = Halo(ft, Mb, th, b, q * Mb * np.diff(np.r_[0, f] ** 3), mL / 1e3); rows, dv = follow(H, lambda t: mL / 1e3, 0, 10, log=P)
    P(f"RESULT {'CROSSED' if dv is None else ('ON THE LAW' if max(abs(dv[0]), abs(dv[1])) <= 0.1 else 'OFF THE LAW')}" + ("" if dv is None else f": time-averaged log10(pull/law) over the inner 80 per cent of the charge {dv[0]:+.3f} to {dv[1]:+.3f}")); tag = "_".join(sys.argv[1:]); open(f"{SC}/time_{tag}.out", "w").write("\n".join(L) + "\n"); json.dump(rows, open(f"{SC}/time_{tag}.json", "w"), default=float)
