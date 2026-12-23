"""OPR8 step 1: the far amplitude A of a halo that is soft where held, over its charge, and the momentum check (criteria section 3 and check b). python3 -B opr8_amp.py -> opr8_amp.out; tables in OPR8_SCRATCH/amp.npz.
CLF3's own term and outside solution (clf3_term.py, clf3_push.py), unedited. Lengths 1/mu, pulls a0, charge Q = G M mu^2/a0. Force on everything inside a sphere, first order in an outside push e: (x^2/3)[psi u - 2 F w/x - (eta_S) w], S = background, w cos(theta) = the change; it must not depend on x and must be -A e, whatever happens inside."""
import os, sys; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); C22 = os.path.dirname(HERE); sys.path.insert(0, C22 + "/CLF3_soft_where_held")
from clf3_term import *; from scipy.integrate import solve_ivp
SC = os.environ["OPR8_SCRATCH"]; os.makedirs(SC, exist_ok=True); KM = 4.30091727e-6; A0K = dict(canonical=9.3603e-11, alt=1.1312e-10); A0K = {f: a * 3.0856775814913673e19 / 1e6 for f, a in A0K.items()}   # G in kpc km^2/s^2/Msun, a0 in km^2/s^2/kpc (MGP1's units)
TH = (.5, .8, .95); L = []
def P(s): L.append(s); print(s, flush=True)
def coef(u, S, th):                                                                          # clf3_push.py, line 9 to 14
    a = float(u1of(S, th)); X = a * a / (1 + a); Jpp = lambda v: 1 - 1 / (1 + v) ** 2
    if u >= a: return 1 / (1 + u) ** 2, 0., 1 / (1 + u), 0.
    if u <= X: return (1 - th) / (1 + u) ** 2, 0., (1 - th) / (1 + u), 1.
    g = (1 + a) / a; return 1 / (1 + u) ** 2 + th * Jpp(u), -S * g, float(flux(u, S, th)) / u, (a - u) * g + S * (1 + u / a ** 2) * S * g / (th * Jpp(a))
i1 = lambda x: (x * np.cosh(x) - np.sinh(x)) / x ** 2
if __name__ == "__main__":
    fam = {t: family(t) for t in TH}; out = {}; bad = 0
    for t in TH:
        lnA, x, S, u, Ph, xc, Q, Sc = fam[t]; ok = np.isfinite(xc); lq, la = np.log(Q[ok]), lnA[ok] - np.log(Q[ok]); assert np.all(np.diff(lq) > 0); out[f"lq{t:g}"], out[f"la{t:g}"], out[f"lx{t:g}"] = lq, la, np.log(xc[ok])
        g = np.array([1e-5, 1e-4, 1e-3, .01, .03, .1, .3, 1, 3]); P(f"theta {t:g}: Q " + " ".join(f"{q:g}" for q in g)); P("   A/M_tau      " + " ".join(f"{np.exp(np.interp(np.log(q), lq, la)):.3f}" for q in g)); P("   soft out to x " + " ".join(f"{np.exp(np.interp(np.log(q), lq, np.log(xc[ok]))):.3f}" for q in g) + f"   (table ends at Q {np.exp(lq[-1]):.3g})")
    k0 = np.exp(np.linspace(np.log(1e-6), np.log(3), 60)); X, (s, v, p) = outside(np.log(k0), .5, key=False)
    for r in (.3, .6, 1.): i = int(np.argmin(abs(X - r))); P(f"one stiffness everywhere, charge in a shell at x = {r:g}: A/M_tau for M_tau with A = 1e-6, .01, .1: " + " ".join(f"{a/p[i, int(np.argmin(abs(k0-a)))]*(k0[int(np.argmin(abs(k0-a)))]/a):.3f}" for a in (1e-6, .01, .1)) + f"; linear exp(x)/(1+x) = {np.exp(r)/(1+r):.3f}")
    for t in TH:
        lnA, x, S, u, Ph, xc, Q, Sc = fam[t]
        for q0 in (3e-3, .03, .2):
            j = int(np.nanargmin(np.abs(np.log(Q) - np.log(q0)))); A = np.exp(lnA[j]); q = Q[j]; g = x < 16; lx = np.log(x[g][::-1]); lu, lS = np.log(u[g, j][::-1]), np.log(S[g, j][::-1]); G = lambda y: (np.exp(np.interp(np.log(y), lx, lu)), np.exp(np.interp(np.log(y), lx, lS)))
            def rhs(y, s): U, SS = G(y); Fu, FS, B, ess = coef(U, SS, t); d = (FS * s[0] - s[1] / y ** 2) / Fu; return [d, -2 * B * s[0] - y * y * (-FS * d + ess * s[0])]
            R = .7 * xc[j]; res = []
            for w0, dw in ((1., 1.), (1., 3.)):
                U, SS = G(R); Fu, FS, B, _ = coef(U, SS, t); o = solve_ivp(rhs, (R, 10.), [R * w0, R * R * (-Fu * dw + FS * R * w0)], rtol=1e-9, atol=1e-30, max_step=.02, dense_output=True); e = o.sol(9.)[0] / (3 * i1(9.)); F = []
                for y in np.array([1.02 * R, .97 * xc[j], 1.05 * xc[j], 2 * xc[j], 3.]):
                    U, SS = G(y); w, psi = o.sol(y)[0], o.sol(y)[1] / y ** 2; a = float(u1of(SS, t)); X_ = a * a / (1 + a); W = np.clip((a - max(U, X_)) / (a - X_), 0, 1); F.append(y * y / 3 * (psi * U - 2 * float(flux(U, SS, t)) * w / y - SS * W * w))
                F = np.array(F); res.append((np.ptp(F) / abs(F.mean()), F.mean() / (-A * e)))
            good = max(r[0] for r in res) < .01 and max(abs(r[1] - 1) for r in res) < .02; bad += not good; P(f"{'PASS' if good else 'FAIL'} (b) theta {t:g} Q {q:.3g}: force on the whole over -A e, two different insides: {res[0][1]:.4f}, {res[1][1]:.4f}; spread over five spheres {res[0][0]:.1e}, {res[1][0]:.1e}; A/M_tau {A/q:.3f}")
    # the term's largest halo, charge over baryons, for the grading
    lb = np.linspace(8.5, 12.9, 45)
    for t in TH:
        for f, a0 in A0K.items():
            for mu in (2, 3.5, 6.3, 10, 16):
                H = np.array([halo(KM * 10 ** l * (mu / 1e3) ** 2 / a0, t, fam[t]) [:5] for l in lb], float); out[f"halo{t:g}_{f}_{mu:g}"] = np.c_[H[:, 0] * 1e3 / mu, np.where(H[:, 1] > 0, 1 / np.maximum(H[:, 1], 1e-9), 0)]; z = out[f"halo{t:g}_{f}_{mu:g}"]; c = lambda l: int(np.argmin(abs(lb - l))); P(f"theta {t:g} {f:9s} mu {mu:4g}: largest halo kpc (charge/baryons) at 1e9, 1e10, 1e11, 1e12: " + ", ".join(f"{z[c(l),0]:.0f} ({z[c(l),1]:.1f})" for l in (9, 10, 11, 12)))
    np.savez(SC + "/amp.npz", lb=lb, **out); P("ALL PASS" if not bad else f"{bad} FAIL"); open(HERE + "/opr8_amp.out", "w").write("\n".join(L) + "\n")
