"""KWH1 step 2: known answers (a), (b), (d) of section 6. python3 -B kwh1_checks.py -> kwh1_checks.out. No galaxy data."""
from kwh1_table import *; from scipy.optimize import brentq
LG = []; BAD = 0; GMS = 6.6743e-11 * 1.98892e30; KPC = 3.0856776e19; A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); rM = lambda M, f: np.sqrt(GMS * M / A0[f]) / KPC
def P(s): print(s, flush=True); LG.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
# (a) one stiffness: extra pull of 10 per cent at R_3, charge ending there (CLF2)
def extra(m, R, h):
    """pull over the law's at R for theta 0 with all charge ending at R"""
    W = 1 / 3e-2 + np.geomspace(.3, 60, 60); e = [ends(w, m, 0., 1., h, int(10 / h)) for w in W]; a = np.array([(w, x[-1, 1], x[-1, 0]) for w, x in zip(W, e) if len(x)]); k = np.flatnonzero(np.diff(np.sign(a[:, 1] - R)))[0]; lo, hi = a[k, 0], a[k + 1, 0]
    for _ in range(30):
        c = (lo + hi) / 2; x = ends(c, m, 0., 1., h, int(10 / h))[-1]
        if x[1] < R: lo = c
        else: hi = c
    return (1 + x[0]) / lawM(x[1])
for M, f, want in ((1e10, "canonical", 3.52), (1e10, "alt", 3.35), (1e11, "canonical", 1.98), (1e11, "alt", 1.89)):
    R3 = 52.7 * (M / 1e10) ** (1 / 3); r = rM(M, f); g = lambda mu, h=.01: extra(mu / 1e3 * r, R3 / r, h) - 1.1; mu = brentq(g, want * .8, want * 1.2, xtol=2e-3); ck(abs(mu / want - 1) < .02, f"(a) one stiffness, {M:.0e} Msun {f}: 10 per cent extra pull at R_3 for mu {mu:.3f} per Mpc; CLF2 has {want}")
# (b) where the soft part ends, core alone (CLF3): the largest core of any halo without a shell
def coreedge(m, th):
    """largest radius at which all charge can end with the law's pull everywhere inside"""
    lo, hi = 34., 40.
    for _ in range(40):
        c = (lo + hi) / 2; e = ends(c, m, th); ok = len(e) and e[-1, 3] < 0 and e[-1, 1] <= (halo(c, m, th)[1][0] if halo(c, m, th)[1][0] > 0 else 1e9)
        if ok: lo = c; best = e[-1, 1]
        else: hi = c
    return best
for M, mu, want in ((1e10, 6.3, 53.1), (1e11, 6.3, 80.5), (1e11, 10., 60.0)):
    r = rM(M, "canonical"); R = coreedge(mu / 1e3 * r, .8) * r; ck(abs(R / want - 1) < .02, f"(b) theta 0.8, mu {mu:g}, {M:.0e} Msun canonical: the soft part ends at {R:.1f} kpc; CLF3 has {want}")
# (d) the static equations on finished halos, by finite differences, with H_u and eta_S written again here from CLF3's formulas
_u = {}
def u1tab(th):
    """ln u1 on a grid of ln S, by quadrature and root search only"""
    if th not in _u:
        g = np.linspace(np.log(1e-4), np.log(300), 700); J = lambda x: x * x / (1 + x); v = []; hi = 1e-4
        for l in g:
            def F(u1): t = np.linspace(0, u1, 4001); return np.trapz(th * np.minimum(t / (1 + t), J(u1) - J(t)), t) - np.exp(2 * l) / 2
            while F(hi) < 0: hi *= 1.3
            v.append(brentq(F, hi / 1e3, hi, rtol=1e-10))
        from scipy.interpolate import CubicSpline; _u[th] = CubicSpline(g, np.log(v))
    return _u[th]
def forces(u, S, th):
    """H_u and eta_S for arrays; u1 from S^2/2 = integral_0^u1 th min[u/(1+u), J'(u1) - J'(u)] du by quadrature"""
    J = lambda x: x * x / (1 + x); u1 = np.exp(u1tab(th)(np.log(S))); v = J(u1); H_ = J(u) + np.where(u < u1, th * np.minimum(u / (1 + u), v - J(u)), 0); return H_, np.where(u >= u1, 0, np.where(u / (1 + u) < v - J(u), S, S * (u1 - u) * (1 + u1) / u1))
worst = []; neg = 0
for th in (.5, .8, .95):
    for m, x in ((.02, 30.), (.0787, 6.), (.0787, 20.), (.0787, 60.), (.25, 40.)):
        t, _ = family(m, th, X=np.array([x])); W0, R, rs = t[0, 4], t[0, 1], t[0, 3]; o, f = halo(W0, m, th, h=.0003, n=34000); r, M, W, u, ph = o[:, 0], o[:, 1], o[:, 2], o[:, 3], o[:, 4]; k = r <= R * 1.0001; r, M, W, u, ph = r[k], M[k], W[k], u[k], ph[k]; H_, E_ = forces(u, m * W, th); lr = np.log(r); e = [np.abs((W[:-1] - W[1:]) / np.diff(lr) / (.5 * (r[:-1] * u[:-1] + r[1:] * u[1:])) - 1).max()]
        for p_ in (0, 2):                                          # with charge: r^2 H_u = 1 + integral r^2 m eta_S (core), the same from the shell's start
            j = np.flatnonzero(ph == p_)
            if len(j) > 40: q = r[j] ** 2 * H_[j]; I = np.r_[0, np.cumsum(.5 * (r[j][1:] ** 3 * m * E_[j][1:] + r[j][:-1] ** 3 * m * E_[j][:-1]) * np.diff(lr[j]))]; e.append(np.abs((q - q[0] - I) / q)[2:].max()); neg += (np.diff(M[j]) < -1e-6 * M[j][1:]).sum()
        j = np.flatnonzero(ph == 1)
        if len(j) > 40: Z = r[j] ** 2 * (u[j] - H_[j]); I = np.r_[0, np.cumsum(.5 * (r[j][1:] ** 3 * m * E_[j][1:] + r[j][:-1] ** 3 * m * E_[j][:-1]) * np.diff(lr[j]))]; e.append(np.abs((Z - Z[0] + I) / Z[0])[2:].max())
        worst.append(max(e)); P(f"    theta {th:g}, m {m:g}, X {x:g}: core {t[0, 2]:.2f}, shell {rs:.2f} to {R:.2f}; largest misfit of the equations {max(e):.4f}")
ck(max(worst) < .01, f"(d) the static equations hold in core, gap and shell to {max(worst):.4f}"); ck(neg == 0, "(d) no negative charge in core or shell")
# halves of the step
for m, x in ((.0787, 20.), (.0787, 60.), (.25, 40.)): a, b = (family(m, .8, h=h, n=int(10 / h), X=np.array([x]))[0][0] for h in (.01, .005)); ck(np.abs(a[1:3] / b[1:3] - 1).max() < .01, f"half the step: m {m:g}, X {x:g}: end {a[1]:.2f} / {b[1]:.2f}, core {a[2]:.2f} / {b[2]:.2f}, dip {a[5]:.3f} / {b[5]:.3f}")
P("ALL PASS" if not BAD else f"{BAD} FAIL"); P("Termination line: KWH1; " + END); open(HERE + "/kwh1_checks.out", "w").write("\n".join(LG) + "\n"); sys.exit(BAD > 0)
