"""HSF1B known answers (PLAN.md section 5). python3 -B hsf1b_check.py 1|2|3|4|6 ; part 5 is in hsf1b_run.py. Each part writes its own .out"""
from hsf1b_lib import *
part = sys.argv[1]; L = []; ok = True
def P(t, good=None):
    global ok; t = ("" if good is None else "PASS " if good else "FAILED ") + t; L.append(t); print(t, flush=True); ok &= good is not False
def rest(M, foot, mu, share, a, n=240, nout=160, push=1.0, start=1.0, **kw):
    """the law's halo as shells at rest, out to share of the largest edge; empty fixed cells outside"""
    Re, Qe = edge(M, foot, mu); rr = np.geomspace(1e-3, share * Re, 20000); gb = G * M * (rr / (rr + a)) ** 2 / rr ** 2; qq = (law(gb / A0[foot]) * A0[foot] - gb) * rr ** 2 / G; Q = qq[-1]; m = np.full(n, Q / n); R = np.interp(np.arange(1, n + 1) / n * Q, qq, rr) * start; out = np.geomspace(R[-1] * 1.02, 30e3 / mu, nout)
    return Run(foot, M, np.append(R, out), np.append(m, np.zeros(nout)), lambda t: mu, lambda t: 1.0, nmob=n, box=1.0, push=push, a=a, tab=(0.0, 1.05), **kw), R.copy(), Q
if part in ("1", "6"):
    for foot, M in [(f, M) for f in (A0 if part == "1" else ("canonical",)) for M in MS]:
        for lbl, share, a in (("small body, whole halo", 0.99, 0.02 * RH[M]), ("Hernquist body, to 0.9 of the edge", 0.9, ah(M))):
            s, R0, Q = rest(M, foot, 6.3, share, a, push=1.0 if part == "1" else 0.9); s.go(0.0, 5 / TU); i = R0 > 2; vc = np.sqrt(G * (s.q[:240] + s.mb(0)[:240]) / R0); dr = np.max(np.abs(s.R[:240] / R0 - 1)[i]); vm = np.max((np.abs(s.v[:240]) / vc)[i]); de = abs(s.R[239] / R0[-1] - 1); good = de <= 0.02 and vm <= 0.02
            P(f"{part} {foot} {M:.0e} {lbl}: after 5 Gyr edge moved by {de:.4f}, worst shell beyond 2 kpc {dr:.4f}, fastest {vm:.4f} of circular; steps {s.steps}, Newton {s.nit/s.steps:.1f}, failed solves {s.bad}", good if part == "1" else not good)
if part == "2":
    M = 1e10; t0 = 0.2 / TU; H = 2 / (3 * t0); rho = 1 / (6 * math.pi * G * t0 ** 2)                       # flat universe without a constant
    for de in (1.3, 2.0):
        n = 300; m = np.full(n, 6.41 * M / 200); q = np.cumsum(m); Mt = 6.41 * M; vol = np.where(q <= Mt * (1 + 1e-9), q / de, Mt / de + q - Mt) / rho; R = (3 * vol / 4 / math.pi) ** (1 / 3); s = Run("canonical", 1.0, R, m, lambda t: 1e5, lambda t: 0.0, theta=1e-6, v=H * R, a=1.0, dtmax=1.0, tab=(0.0, 3.0)); r = R[199]; E = 0.5 * (H * r) ** 2 - G * Mt / r; A = -G * Mt / 2 / E; B = math.sqrt(A ** 3 / G / Mt); th = math.acos(1 - r / A); want = t0 + B * (math.pi - (th - math.sin(th))); t = t0; prev = None
        while s.v[199] > 0: prev = (t, s.v[199]); s.go(t, t + 0.003 * want); t += 0.003 * want
        got = prev[0] + 0.003 * want * prev[1] / (prev[1] - s.v[199]); P(f"2 ball 1+delta {de}: edge turns round at {got*TU:.4f} Gyr, textbook {want*TU:.4f}; radius {s.R[199]:.2f} against {2*A:.2f} kpc", abs(got / want - 1) < 0.005)
    n = 500; g = 1.022; m = 2e8 * g ** np.arange(n); q = np.cumsum(m); R = (3 * q / rho / 4 / math.pi) ** (1 / 3); s = Run("canonical", 1e11, R, m, lambda t: 1e5, lambda t: 1.0, theta=1e-6, v=H * R, a=1.0, dtmax=2.0, tab=(0.0, 3.0)); s.p.rmin = 5.0; t = t0; T, X = [], []
    for tt in np.geomspace(0.3, 13, 60) / TU:
        s.go(t, tt); t = tt; k = np.where(s.v <= 0)[0]
        if not len(k): continue
        k = k.max(); w = s.v[k] / (s.v[k] - s.v[k + 1]); T.append(t); X.append(s.R[k] + w * (s.R[k + 1] - s.R[k]))
    T, X = np.log(T), np.log(X); i = T > np.log(3 / TU); sl = np.polyfit(T[i], X[i], 1)[0]; P(f"2 seed: turnaround radius grows as t^{sl:.4f} from 3 to 13 Gyr, textbook 0.8889; steps {s.steps}, failed solves {s.bad}", abs(sl - 8 / 9) < 0.02)
if part == "3":
    from math import pi
    for mu, foot in ((6.3, "canonical"), (10.0, "alt")):
        for kk in (0.3, 1.0, 3.0, 10.0):
            k = kk * mu / 1e3; nn = max(3, int(6 / kk)); z = (nn + 0.5) * pi
            for _ in range(50): z = nn * pi + math.atan(z)
            Rm = z / k; n = 2400; R = np.linspace(Rm / n, Rm, n); rho = RHO0 * 8 * RAT / (1 + RAT); I3 = lambda r: (np.sin(k * r) - k * r * np.cos(k * r)) / k ** 3; e = 1e-3; q = 4 * pi * rho * (R ** 3 / 3 + e * I3(R)); m = np.diff(np.append(0, q)); L_.init(0.8, 0.003); ng = 2400; x = np.full(ng, 4 * pi * G * rho / A0[foot] / (mu / 1e3) ** 2); x0 = x[0]; u = np.zeros(n); nit = L_.solve(ng, 0.2, n, R, m, np.cumsum(m), mu / 1e3, G / A0[foot], x, u); c = np.zeros(3000); L_.nodes(c); c = c[:ng]; gf = np.append(2 * c[0], np.zeros(ng - 1))
            for i_ in range(1, ng): gf[i_] = 2 * c[i_] - gf[i_ - 1]
            f = np.sin(k * c) / (k * c); V = np.diff(np.append(0, gf ** 3)); amp = np.sum(V * f * (x - x0)) / np.sum(V * f * f); want = 4 * pi * G * rho * e / A0[foot] / (0.2 * k * k + (mu / 1e3) ** 2); P(f"3 ripple {foot} mu {mu:g}, k/mu {kk:g}: field {amp:.4e}, formula {want:.4e} (ratio {amp/want:.4f}), Newton {nit}", abs(amp / want - 1) < 0.02)
if part == "4":
    for M in (1e10, 1e11):
        s, R0, Q = rest(M, "canonical", 6.3, 0.9, ah(M), start=2.0); s.R[240:] = np.geomspace(s.R[239] * 1.5, 30e3 / 6.3, 160); s.go(0.0, 1e-9); e0 = s.energy(0, 6.3); E0 = sum(e0); t = 0; kmax = 0; dE = []
        for tt in np.arange(0.05, 5.01, 0.05) / TU: s.go(t, tt); t = tt; e = s.energy(t, 6.3); lost = s.lost.sum(); kmax = max(kmax, e[0] + lost); dE.append(sum(e) + lost - E0)
        dE = np.array(dE); worst = np.max(np.abs(np.convolve(dE, np.ones(5) / 5, 'valid'))); single = np.max(np.abs(dE)); R0 = R0 / 2
        P(f"4 fall from twice the resting radii, {M:.0e}: energy off by at most {worst/kmax:.4f} of the energy exchanged over 0.25 Gyr, {single/kmax:.4f} at a single moment; steps {s.steps}, failed solves {s.bad}; lost to sticking {lost/kmax:.3f} of it; today's radii over the resting ones, 5th to 95th per cent: {np.round(np.percentile((s.R[:240]/R0)[R0>2],[5,25,50,75,95]),2)}", worst / kmax < 0.02)
P("ALL PASS" if ok else "SOMETHING FAILED"); open(os.path.join(HERE, f"hsf1b_check_{part}.out"), "w").write("\n".join(L) + "\n"); sys.exit(not ok)
