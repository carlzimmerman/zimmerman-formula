#!/usr/bin/env python3
"""FRB1, whole galaxy: first-order answer of the held charge of a round galaxy (the action with a soft clock) to a star cluster on an orbit.
Unknowns per (l, m): charge disturbance dm(r) and, for l = 1, the shift X of the stars, which move as one body (their own hot wake is added by the
usual formula, corrected with frb1_local's factor).
  d_t dm = K_rho chi,  d_t chi = Xi1 - phi1;   K_c Xi1 = -4 pi G dm,  K_1 phi1 = -4 pi G (dm + stars + cluster)
with K_a = -d_r(r^2 a d_r) + l(l+1) a (plus mu^2 r^2 in K_c).  Symmetric modes; the cluster drives every mode; force and torque on it follow.
Usage: frb1_global.py [--planted] [--checks]     --planted: along-the-pull stiffness 1/(1+x)^2 replaced by twice its value.
kappa = 1/2 FITTED; footings never pooled. Adopts nothing."""
import json, os, sys
import numpy as np
from scipy.special import sph_harm
from scipy.integrate import solve_ivp
from frb1_model import G, GYR, R, A0, GALS, SOFT, Gal, drag
np.seterr(all="ignore")                                                                              # the Mac library raises false flags in matrix products; finiteness is asserted instead
PL = "--planted" in sys.argv; FG = 4 * np.pi * G; HERE = os.path.dirname(os.path.abspath(__file__))
class Halo:
    def __init__(s, gal, N=240, rin=0.03, edge=None, mu=0.0, lmax=16, eps=0.0):
        s.gal, s.lmax, s.eps = gal, lmax, eps; s.Re3 = edge or gal.R3; s.e = np.geomspace(rin * gal.Re, 6 * s.Re3, N + 1); s.r = np.sqrt(s.e[1:] * s.e[:-1]); s.dr = np.diff(s.e); I = lambda a, q: np.interp(q, R, a)
        Mt = min(I(gal.mt, s.Re3), 1e30); y = G * np.minimum(I(gal.mt, s.e), Mt) / s.e ** 2; ge = y / (1 - y / gal.a0); yn = G * np.minimum(I(gal.mt, s.r), Mt) / s.r ** 2; gn = yn / (1 - yn / gal.a0)      # the clock's pull from the held charge alone
        s.k4 = float(np.abs(gn[s.r < s.Re3] / I(gal.g, s.r[s.r < s.Re3]) - 1).max()); xe, xn = ge / gal.a0, gn / gal.a0; s.cl, s.cp = 1 / (1 + xe) ** 2 * (2 if PL else 1), 1 / (1 + xn)
        s.nd = int((s.e[1:] <= s.Re3 * 1.0001).sum()); s.rhoe, s.rhon = I(gal.rt, s.e), I(gal.rt, s.r); s.mu, s.rbp = mu, np.interp(s.r, R, np.gradient(gal.rb, R)); s.mode = [None] + [s.build(l) for l in range(1, lmax + 1)]
    def K(s, l, cl, cp, mu=0.0, n=None):
        n = n or len(s.r); d = np.zeros(n); f = cl[1:n] * s.e[1:n] ** 2 / np.diff(s.r[:n]); A = np.zeros((n, n)); i = np.arange(n - 1); d[:-1] += f; d[1:] += f; A[i, i + 1] = A[i + 1, i] = -f; d += l * (l + 1) * cp[:n] * s.dr[:n] + mu ** 2 * s.r[:n] ** 2 * s.dr[:n]; d[0] += cl[0] * s.e[0] * l / (1 + l * (s.r[0] / s.e[0] - 1))
        if n == len(s.r): d[-1] += cl[-1] * s.e[-1] * (l + 1)
        A[np.arange(n), np.arange(n)] = d; return A
    def build(s, l):
        n = s.nd; one = np.ones(len(s.r) + 1); K1i = np.linalg.inv(s.K(l, one, one[:-1])); Kci = np.linalg.inv(s.K(l, s.cl, s.cp, s.mu)); U = FG * (Kci - K1i)[:n, :n]; W = s.K(l, s.rhoe, s.rhon, n=n)
        if l == 1:                                                                                       # the stars' own shift as one more unknown
            b = -np.sqrt(4 * np.pi / 3) * s.rbp * s.r ** 2 * s.dr; g = s.gal; w2 = FG / 3 * np.trapz(g.rb * 4 * np.pi * R ** 2 * np.where(R < s.Re3, g.rt, 0), R) / g.Mb; c = -FG * (K1i @ b)[:n]
            U = np.block([[U, c[:, None]], [c[None, :], np.array([[g.Mb * w2]])]]); W = np.block([[W, np.zeros((n, 1))], [np.zeros((1, n)), np.array([[1 / g.Mb]])]])
        C = np.linalg.cholesky(W); H = C.T @ U @ C; w2_, V = np.linalg.eigh((H + H.T) / 2); assert np.isfinite(w2_).all() and np.isfinite(V).all(); return dict(w2=w2_, B=C @ V, U=U, W=W, b=b if l == 1 else None)
    def h(s, l, rc):
        rc = np.atleast_1d(rc); a, b = np.minimum(rc[None, :], s.r[:, None]), np.maximum(rc[None, :], s.r[:, None]); zz = (a * a + b * b + s.eps ** 2) / (2 * a * b); hh = zz - np.sqrt(zz * zz - 1); q = FG / (2 * l + 1) * hh ** l * np.sqrt(hh / (a * b)); p = q[:s.nd]       # hh = a/b for a point; eps blurs the cluster (generating function of the Legendre polynomials)
        return np.vstack([p, s.mode[1]["b"] @ q]) if l == 1 else p
    def run(s, t, rc, ph, M, ramp):
        """prescribed orbit; returns per l the torque and the power on the cluster (per unit cluster mass), the spin of charge and stars, and in-step over static answer"""
        T, W, Lz, dyn, sta = np.zeros((s.lmax + 1, len(t))), np.zeros((s.lmax + 1, len(t))), 0.0, 0.0, 0.0; dt = t[1] - t[0]; rd, pd = np.gradient(rc, t), np.gradient(ph, t)
        for l in range(1, s.lmax + 1):
            q = s.mode[l]; om = np.sqrt(np.maximum(q["w2"], 1e-12))[:, None]; circ = np.ptp(rc) < 1e-12; p = q["B"].T @ s.h(l, rc[:1] if circ else rc); d = 1e-4 * rc; dp = q["B"].T @ ((s.h(l, (rc + d)[:1] if circ else rc + d) - s.h(l, (rc - d)[:1] if circ else rc - d)) / (2 * (d[:1] if circ else d)))
            E = np.exp(1j * om * t[None, :])
            for m in range(l, 0, -2):                                                                     # only l+m even matters in the plane of the orbit
                Y = sph_harm(m, l, 0.0, np.pi / 2).real; F = M * ramp * np.exp(-1j * m * ph)[None, :] * p * Y; cs = lambda a: np.concatenate([np.zeros((len(a), 1)), np.cumsum(0.5 * dt * (a[:, 1:] + a[:, :-1]), axis=1)], axis=1)
                a, b = cs(F / E), cs(F * E); y = (E * a - b / E) / (2j * om); z = (y * p).sum(0) * Y * np.exp(1j * m * ph); T[l] += -2 * m * z.imag; W[l] += 2 * ((y * dp).sum(0) * Y * np.exp(1j * m * ph)).real * rd - 2 * m * z.imag * pd
                yd = (E * a + b / E)[:, -1] / 2; Lz += float(2 * (1j * m * np.conj(y[:, -1]) * yd).sum().real); k = ramp > 0.999; dyn += (z.real[k] / M).mean() * 2; sta += float(((p ** 2 / np.maximum(q["w2"][:, None], 1e-3 * np.median(q["w2"]))).sum(0) * Y ** 2 * np.ones(len(t)))[k].mean() * 2)
        return T, W, Lz, dyn / sta
def orbit(gal, r0, ratio, norb, n):
    """ratio = farthest over nearest point (1: circle). r0 = radius of the circle with the same energy ... for ratio > 1 the farthest point is chosen so that the mean of farthest and nearest is r0"""
    Vc = gal.at(gal.Vc, r0); Tc = 2 * np.pi * r0 / Vc; t = np.linspace(0, norb * Tc, n)
    if ratio == 1: return t, np.full(n, r0), t * Vc / r0, Tc
    ra = 2 * r0 * ratio / (1 + ratio); rp = ra / ratio; q = np.linspace(rp, ra, 400); dP = np.trapz(gal.at(gal.g, q), q); L = np.sqrt(2 * dP / (1 / rp ** 2 - 1 / ra ** 2))
    f = lambda t, y: [y[1], L ** 2 / y[0] ** 3 - gal.at(gal.g, y[0]), L / y[0] ** 2]; z = solve_ivp(f, (0, t[-1]), [ra, 0, 0], t_eval=t, rtol=1e-8, atol=1e-10); return t, z.y[0], z.y[2], Tc
def graded(H, f, ratio=1, norb=10, nt=3000, M=1e6):
    """friction rate (1/time) of the charge per cluster mass M, mean over orbits 1 to norb, per l; and the worlds' rates on the same orbit"""
    g = H.gal; r0 = f * g.Re; t, rc, ph, Tc = orbit(g, r0, ratio, norb, nt); ramp = np.clip(t / Tc, 0, 1); ramp = ramp ** 2 * (3 - 2 * ramp); T, W, Lz, keep = H.run(t, rc, ph, M, ramp); k = t >= Tc; v2 = (np.gradient(rc, t) ** 2 + (rc * np.gradient(ph, t)) ** 2)[k]
    per = -W[:, k].mean(1) / v2.mean(); spin = (np.trapz((-T.sum(0) * M * ramp), t), Lz); return per, spin, keep, (t, rc, ph, v2, k, Tc)
def worlds(g, orb, m):
    t, rc, ph, v2, k, Tc = orb; i = np.where(k)[0][:: max(1, k.sum() // (60 if np.ptp(rc) > 1e-9 else 1) + 1)]; v = np.sqrt(np.interp(t[i], t[k], v2)); out = {}
    for w in "SLH": out[w] = float(np.mean([drag(g, w, rc[j], m, v=u) * u for j, u in zip(i, v)]) / np.mean(v ** 2))
    a = [drag(g, "H", rc[j], m, v=u, cold=True, parts=True) for j, u in zip(i, v)]; out["cold"] = float(np.mean([q[1] * u for q, u in zip(a, v)]) / np.mean(v ** 2)); out["b0"] = float(np.hypot(G * m / np.mean(v ** 2), SOFT)); return out
if __name__ == "__main__":
    out = []; ok = []
    def P(*a): print(*a, flush=True); out.append(" ".join(map(str, a)))
    def T_(name, cond, note=""): ok.append(bool(cond)); P(("PASS " if cond else "FAIL ") + name, note)
    g = Gal("D8", "canonical"); H = Halo(g, lmax=8); O = g.at(g.Vc, g.Re) / g.Re
    T_("K4 the held charge gives the law's curve inside its edge", H.k4 < 0.01, f"worst {H.k4:.1e}")
    lo = [m["w2"].min() / O ** 2 for m in H.mode[1:]]; T_("K4 galaxy and charge moving together cost nothing; no growing mode", abs(lo[0]) < 1e-3 and min(lo) > -1e-3, "lowest (frequency over the orbit's)^2, l = 1, 2, 3: " + ", ".join(f"{a:.4f}" for a in lo[:3]))
    A = H.mode[4]; p = H.h(4, g.Re)[:, 0]; a = p @ A["W"] @ p; q = np.geomspace(1e-3, H.Re3, 40000); hq = FG / 9 * (np.minimum(q, g.Re) / np.maximum(q, g.Re)) ** 4 / np.maximum(q, g.Re); s5 = np.trapz(g.at(g.rt, q) * (np.gradient(hq, q) ** 2 * q ** 2 + 20 * hq ** 2), q); T_("K5 total strength of the answer is the charge's mass (l = 4)", abs(a / s5 - 1) < 0.01, f"{a / s5:.4f}")
    # static answer against the law's own linear equation solved directly (charge out to the edge)
    H2 = Halo(g, lmax=3, edge=40.0); one = np.ones(len(H2.r) + 1); mu_l = np.maximum(1 - (H2.cl / (2 if PL else 1)), 1e-12); mu_p = 1 - H2.cp; e = []
    for l in (2, 3): p = H2.h(l, g.Re)[:, 0]; st = p @ np.linalg.solve(H2.mode[l]["U"], p); src = np.zeros(len(H2.r)); j = np.argmin(abs(H2.r - g.Re)); src[j] = 1; ph = FG * np.linalg.solve(H2.K(l, mu_l, mu_p), src); ph1 = FG * np.linalg.solve(H2.K(l, one, one[:-1]), src); p2 = H2.h(l, H2.r[j])[:, 0]; st = p2 @ np.linalg.solve(H2.mode[l]["U"], p2); e.append(st / (ph[j] - ph1[j]) - 1)
    T_("K3 static answer in the whole galaxy is the law's (l = 2, 3)", max(map(abs, e)) < 0.02, "off by " + ", ".join(f"{a:+.4f}" for a in e))
    per, spin, keep, orb = graded(H, 1.0); T_("K7 spin lost by the cluster is found in charge and stars", abs(spin[1] / spin[0] - 1) < 0.02, f"ratio {spin[1] / spin[0]:.4f}")
    # K6: the same equations stepped in time on the grid, no modes
    t, rc, ph, v2, k, Tc = orb; l, m = 3, 1; Md = H.mode[l]; p = H.h(l, g.Re)[:, 0]; Y = sph_harm(m, l, 0.0, np.pi / 2).real; n = len(p); z = np.zeros(n, complex); u = np.zeros(n, complex); sub = 4; dt = (t[1] - t[0]) / sub; tor = []; WU = Md["W"] @ Md["U"]; Wp = Md["W"] @ p; ramp = lambda s: (lambda a: a * a * (3 - 2 * a))(min(s / Tc, 1.0)); om = ph[1] / t[1]
    f = lambda z, s: -WU @ z + Wp * (1e6 * ramp(s) * np.exp(-1j * m * om * s) * Y); acc = f(z, 0.0); last = int(3 * Tc / dt)
    for i in range(last): u += 0.5 * dt * acc; z += dt * u; s = (i + 1) * dt; acc = f(z, s); u += 0.5 * dt * acc; tor.append(-2 * m * ((z @ p) * Y * np.exp(1j * m * om * s)).imag)
    tt = np.arange(1, last + 1) * dt; J2 = np.trapz(np.where(tt > Tc, tor, 0), tt); keepm = H.lmax; H.lmax = 3; T3, _, _, _ = H.run(t, rc, ph, 1e6, np.array([ramp(s) for s in t])); H.lmax = 2; T2, _, _, _ = H.run(t, rc, ph, 1e6, np.array([ramp(s) for s in t])); H.lmax = keepm
    Y3 = sph_harm(3, 3, 0.0, np.pi / 2).real; z = np.zeros(n, complex); u = z.copy(); m = 3; Y = Y3; f3 = lambda z, s: -WU @ z + Wp * (1e6 * ramp(s) * np.exp(-3j * om * s) * Y3); acc = f3(z, 0.0); tor3 = []
    for i in range(last): u += 0.5 * dt * acc; z += dt * u; s = (i + 1) * dt; acc = f3(z, s); u += 0.5 * dt * acc; tor3.append(-6 * ((z @ p) * Y3 * np.exp(3j * om * s)).imag)
    J2 += np.trapz(np.where(tt > Tc, tor3, 0), tt); kk = (t > Tc) & (t <= 3 * Tc); J1 = np.trapz(np.where(kk, T3[3], 0), t); T_("K6 stepping in time against modes, spin lost in orbits 1 to 3 (l = 3)", abs(J2 / J1 - 1) < 0.05, f"ratio {J2 / J1:.4f}")
    if "--checks" in sys.argv: P(f"{sum(ok)} of {len(ok)} checks pass"); open(os.path.join(HERE, "frb1_global_PLANTED.out" if PL else "frb1_global_checks.out"), "w").write("\n".join(out) + "\n"); sys.exit(sum(ok) != len(ok))
