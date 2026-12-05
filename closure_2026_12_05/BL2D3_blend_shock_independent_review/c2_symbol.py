#!/usr/bin/env python3
"""BL2D3 C2: own Eulerian first-order frozen-coefficient symbol (FROZEN_CRITERIA.md section 4). Derived here with
sympy from d_t Pi + div(Pi v) = 0, d_t v + v.grad v = -grad h(Pi), axisymmetric spherical (r, alpha), linearised about
a spherical state (Pi(r), V(r), v_alpha = 0) at alpha = pi/2; perturbation exp(sigma t + i k r + i K r alpha).
Not BL2D2's Lagrangian form, not its code. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import sys, os, json
sys.dont_write_bytecode = True
import numpy as np
import sympy as sp
from scipy.linalg import expm
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import eos

out = {}
r, al, t = sp.symbols("r alpha t", positive=True)
eps = sp.Symbol("epsilon")
Pi = sp.Function("Pi")(r); V = sp.Function("V")(r)
p = sp.Function("p")(t, r, al); u = sp.Function("u")(t, r, al); w = sp.Function("w")(t, r, al)
hf = sp.Function("h")
PT, VR, VA = Pi + eps * p, V + eps * u, eps * w
# equations (spherical, axisymmetric, no phi dependence)
divv = sp.diff(r ** 2 * VR, r) / r ** 2 + sp.diff(sp.sin(al) * VA, al) / (r * sp.sin(al))
E1 = sp.diff(PT, t) + VR * sp.diff(PT, r) + VA / r * sp.diff(PT, al) + PT * divv
E2 = sp.diff(VR, t) + VR * sp.diff(VR, r) + VA / r * sp.diff(VR, al) - VA ** 2 / r + sp.diff(hf(PT), r)
E3 = sp.diff(VA, t) + VR * sp.diff(VA, r) + VA / r * sp.diff(VA, al) + VR * VA / r + sp.diff(hf(PT), al) / r
lin = [sp.expand(sp.diff(E, eps).subs(eps, 0)) for E in (E1, E2, E3)]
# frozen coefficients: replace perturbation derivatives by symbols
sig, k, K = sp.symbols("sigma k K")
P0, V0, P1, V1, H1, H2 = sp.symbols("Pi0 V0 Pi1 V1 h1 h2")  # Pi, V, Pi', V', h'(Pi), h''(Pi)
pp, uu, ww = sp.symbols("p_ u_ w_")
rep = {}
for f, s in ((p, pp), (u, uu), (w, ww)):
    rep[sp.Derivative(f, t)] = sig * s
    rep[sp.Derivative(f, r)] = sp.I * k * s
    rep[sp.Derivative(f, al)] = sp.I * K * r * s
    rep[f] = s
# robust route: build from the known linearised form and check it against the sympy linearisation numerically
Msym = sp.Matrix([
    [-(sp.I * k * V0 + V1 + 2 * V0 / r), -(sp.I * k * P0 + P1 + 2 * P0 / r), -(sp.I * K * P0 + sp.cot(al) * P0 / r)],
    [-(sp.I * k * H1 + H2 * P1), -(sp.I * k * V0 + V1), 0],
    [-(sp.I * K * H1), 0, -(sp.I * k * V0 + V0 / r)]])
# check: substitute a concrete background and mode into the sympy linearisation and compare with Msym
bg = {Pi: sp.Rational(7, 10) + sp.Rational(1, 5) * (r - 1) ** 2, V: sp.Rational(1, 10) + sp.Rational(3, 10) * (r - 1)}
hlaw = lambda x: x ** 3 + x / 2
chk = []
for (s_, vec) in ((pp, (1, 0, 0)), (uu, (0, 1, 0)), (ww, (0, 0, 1))):
    mode = sp.exp(sp.I * (k * r + K * sp.Rational(13, 10) * al))  # angular wavenumber per length at r = 1.3
    fields = {p: vec[0] * mode, u: vec[1] * mode, w: vec[2] * mode}
    res = []
    for E in (E1, E2, E3):
        Ee = E.replace(hf, sp.Lambda(sp.Symbol("x"), hlaw(sp.Symbol("x"))))
        Ee = Ee.subs(bg).subs(fields).doit()
        res.append(sp.diff(Ee, eps).subs(eps, 0))
    # time derivative part of the operator is sigma * field; here fields are time-independent, so res = -M * field
    pt = {r: sp.Rational(13, 10), al: sp.pi / 2 - sp.Rational(1, 10), k: 7, K: 3}
    P0v = bg[Pi].subs(r, pt[r]); V0v = bg[V].subs(r, pt[r])
    sub = {P0: P0v, V0: V0v, P1: sp.diff(bg[Pi], r).subs(r, pt[r]), V1: sp.diff(bg[V], r).subs(r, pt[r]),
           H1: sp.diff(hlaw(sp.Symbol("x")), sp.Symbol("x")).subs(sp.Symbol("x"), P0v),
           H2: sp.diff(hlaw(sp.Symbol("x")), sp.Symbol("x"), 2).subs(sp.Symbol("x"), P0v), r: pt[r], al: pt[al],
           k: pt[k], K: pt[K]}
    modev = mode.subs(pt)
    for i in range(3):
        lhs = complex(sp.N((res[i] / modev).subs(pt)))
        rhs = complex(sp.N(-Msym[i, [pp, uu, ww].index(s_)].subs(sub)))
        chk.append(abs(lhs - rhs))
print(f"sympy linearisation vs the coded 3 x 3 symbol (9 entries, a concrete background and mode): max |diff| = {max(chk):.2e}")
out["derivation_check"] = max(chk)
Mf = sp.lambdify((k, K, P0, V0, P1, V1, H1, H2, r, al), Msym, "numpy")


def M(kk, KK, P, Vv, Pp, Vp, h1, h2, rr):
    return np.array(Mf(kk, KK, P, Vv, Pp, Vp, h1, h2, rr, np.pi / 2), complex)


def maxre(P, Vv, Pp, Vp, h1, h2, rr, kmag, nang=36):
    best = -np.inf
    for th in np.linspace(0, np.pi, nang, endpoint=False):
        ev = np.linalg.eigvals(M(kmag * np.cos(th), kmag * np.sin(th), P, Vv, Pp, Vp, h1, h2, rr))
        best = max(best, ev.real.max())
    return best


def beta(P, Vv, Pp, Vp, h1, h2, rr):
    c2 = P * h1
    T = np.diag([np.sqrt(c2 / P), np.sqrt(P), np.sqrt(P)])
    B = M(0.0, 0.0, P, Vv, Pp, Vp, h1, h2, rr)
    Bt = T @ B @ np.linalg.inv(T)
    return float(np.linalg.eigvalsh(0.5 * (Bt + Bt.conj().T)).max())


# K1: uniform gas at rest and planar moving gas
c0 = 1.3
ev = np.linalg.eigvals(M(50.0, 0.0, 1.0, 0.0, 0.0, 0.0, c0 ** 2, 0.0, 1e12))
print("K1 uniform gas at rest, k = 50, c = 1.3: sigma =", np.round(np.sort_complex(ev), 6), "(expect 0, +-i 65)")
ev2 = np.linalg.eigvals(M(50.0, 0.0, 1.0, 0.4, 0.0, 0.0, c0 ** 2, 0.0, 1e12))
expect = sorted([-1j * 50 * 0.4, -1j * 50 * (0.4 + c0), -1j * 50 * (0.4 - c0)], key=lambda z: z.imag)
k1 = (np.allclose(sorted(ev, key=lambda z: z.imag), [-65j, 0, 65j], atol=1e-8)
      and np.allclose(sorted(ev2, key=lambda z: z.imag), expect, atol=1e-8))
print("K1 moving gas V = 0.4: sigma =", np.round(sorted(ev2, key=lambda z: z.imag), 6), "expect", np.round(expect, 6),
      "->", "PASS" if k1 else "FAIL")
# K2: planted c^2 < 0
g2 = [maxre(1.0, 0.0, 0.0, 0.0, -1.0, 0.0, 1e12, km) for km in (1e1, 1e3, 1e5)]
k2 = g2[2] / g2[0] > 1e3
print("K2 planted h' = -1 (c^2 < 0): max Re sigma at |k| 1e1, 1e3, 1e5 =", [f"{x:.4g}" for x in g2],
      "->", "UNBOUNDED (bites)" if k2 else "FAIL")
out["K1"] = bool(k1); out["K2"] = bool(k2)

# graded: t = 0 data, three rows
Pi0f = lambda a: np.tanh(2.5 * (a - 1)) + 0.1 * np.sin(2 * (a - 1))
dPi0 = lambda a: 2.5 / np.cosh(2.5 * (a - 1)) ** 2 + 0.2 * np.cos(2 * (a - 1))
v0f = lambda a: 0.1 * np.cos(1.3 * (a - 1)) + 0.05
dv0 = lambda a: -0.13 * np.sin(1.3 * (a - 1))
ROWS = {"form_b0.8": ("form", 0.8), "form_b0.4": ("form", 0.4), "m6": ("m6", 0.0)}
xs = np.geomspace(5e-5, 0.5, 200)
kl = [10.0 ** e for e in range(1, 9)]
allok = True
for name, (kind, b) in ROWS.items():
    E = eos.EOS(kind, b)
    worst_ratio, worst_excess, betas, cmin = 0.0, -np.inf, [], np.inf
    for x in xs:
        a = 1 + x; P = Pi0f(a)
        if kind == "m6": h1, h2 = 5 * P ** 4, 20 * P ** 3
        else: h1, h2 = float(eos.fpp(P / b)), float(eos.fppp(P / b)) / b
        args = (P, v0f(a), dPi0(a), dv0(a), h1, h2, a)
        g = [maxre(*args, km) for km in kl]
        bt = beta(*args); betas.append(bt); cmin = min(cmin, np.sqrt(P * h1))
        worst_ratio = max(worst_ratio, (g[7] - g[4]) / max(abs(g[4]), 1e-12) if g[7] > g[4] else 0.0)
        worst_excess = max(worst_excess, (g[7] - bt) / max(abs(bt), 1e-12))
    ok = worst_ratio <= 0.05 and worst_excess <= 1e-6
    allok &= ok
    out[name] = dict(worst_rel_rise_1e5_to_1e8=worst_ratio, worst_excess_over_beta=worst_excess,
                     beta_min=min(betas), beta_max=max(betas), beta_near_switch=betas[0], c_min=cmin, ok=bool(ok))
    print(f"{name}: c from {cmin:.2e}; max Re sigma rise from |k| 1e5 to 1e8 (relative, worst point) {worst_ratio:.2e}; "
          f"worst (max Re sigma(1e8) - beta)/|beta| {worst_excess:.2e}; beta range [{min(betas):.3g}, {max(betas):.3g}], "
          f"beta at x = 5e-5: {betas[0]:.3g} -> {'BOUNDED' if ok else 'NOT BOUNDED'}")
# soft side: c = 0, Jordan block
P, Vv = -0.3, 0.08
gr = []
for km in (1e2, 1e3, 1e4, 1e5):
    Mm = M(km, 0.0, P, Vv, 2.0, 0.1, 0.0, 0.0, 0.9)
    ev = np.linalg.eigvals(Mm)
    nrm = np.linalg.norm(expm(Mm * 0.01), 2)
    gr.append((km, float(ev.real.max()), float(nrm)))
print("soft side (h = 0): |k|, max Re sigma, ||exp(0.01 M)||:", [(f"{a:.0e}", f"{b_:.3g}", f"{c_:.3g}") for a, b_, c_ in gr],
      "(eigenvalues bounded; norm grows like |k|: Jordan block, weakly hyperbolic in Eulerian density)")
out["soft"] = gr
lim_soft = gr[-1][2] / gr[0][2] > 10
out["words_input"] = dict(K1=bool(k1), K2=bool(k2), stiff_bounded=bool(allok), soft_jordan=bool(lim_soft))
json.dump(out, open(os.path.join(HERE, "c2_symbol.json"), "w"), indent=1, default=float)
