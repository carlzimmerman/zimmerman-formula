#!/usr/bin/env python3
"""GLR1 derivation (FROZEN_CRITERIA.md section 2, sha256 in FROZEN_SHA256.txt): the response of ACT2's held charge to
baryon loss after it stands. sympy for D1-D7, numbers for D5 (Plummer) and D8.
    nice -n 19 python3 -I -B glr1_derive.py          -> glr1_derive.out / .json
    nice -n 19 python3 -I -B glr1_derive.py MUTATE   -> glr1_derive_MUTATE.out / .json  (M1: ratchet flipped)
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
TAG = "glr1_derive_MUTATE" if MUT else "glr1_derive"
T0 = time.time(); OUT = []; RES = dict(lane="GLR1", part="derive", mode="MUTATE M1" if MUT else "main", checks={})
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def chk(name, ok, msg, **kw):
    RES["checks"][name] = dict(ok=bool(ok), msg=msg, **kw); P(f"{name} {'PASS' if ok else 'FAIL'}  {msg}")

P(f"GLR1 derive, mode {'MUTATE M1 (ratchet flipped)' if MUT else 'main'}. kappa = 1/2 FITTED; not theory closed.")
# ---------------------------------------------------------------- D1 Euler from the Bernoulli definition (3D)
t, x, y, z = sp.symbols("t x y z", real=True)
phi = sp.Function("phi")(t, x, y, z); Phi = sp.Function("Phi")(t, x, y, z)
X3 = (x, y, z); v = [sp.diff(phi, q) for q in X3]
h = -(sp.diff(phi, t) + sum(vi ** 2 for vi in v) / 2 + Phi)
res1 = [sp.simplify(sp.diff(v[i], t) + sum(v[j] * sp.diff(v[i], X3[j]) for j in range(3)) + sp.diff(h + Phi, X3[i])) for i in range(3)]
chk("D1", all(r == 0 for r in res1), f"Euler d_t v + (v.grad) v + grad(h + Phi) from h = -(phi_t + |v|^2/2 + Phi): residuals {res1}")
# ---------------------------------------------------------------- D2 the push
a0, K, G, A, p, s, Q, r, M = sp.symbols("a0 K G A p s Q r M", positive=True)
W = -a0 * p - (a0 ** 2 / K) * sp.log(1 - K * p / a0)
pA = a0 * A / (K * (a0 + A))                                        # K P = a0 A / (a0 + A)
r2a = sp.simplify(sp.diff(W, p).subs(p, pA) - A)
Asol = sp.solve(sp.Eq(K * pA / a0, s), A)                            # s = K P / a0 = G Q(<r)/(r^2 a0)
gauss = sp.simplify(K * (Q / (4 * sp.pi * r ** 2)) - G * Q / r ** 2).subs(K, 4 * sp.pi * G)
r2b = sp.simplify(Asol[0] - a0 * s / (1 - s)) if len(Asol) == 1 else None
chk("D2", r2a == 0 and r2b == 0 and sp.simplify(gauss) == 0,
    f"W'(p) inverts K P = a0 A/(a0 + A): residual {r2a}; Gauss K P_r = G Q(<r)/r^2 (K = 4 pi G): residual {sp.simplify(gauss)}; A = a0 s/(1 - s): residual {r2b}")
# ---------------------------------------------------------------- D3 conservative push: E_W = Int r^2 w(s) dr, w = -s - ln(1 - s)
w = lambda S: -S - sp.log(1 - S)
r3a = sp.simplify(sp.diff(w(s), s) - s / (1 - s))
Wdens = sp.simplify(W.subs(p, s * a0 / K) - (a0 ** 2 / K) * w(s))
Q1, dQ, ri, rc, RR = sp.symbols("Q1 dQ r_i r_c R", positive=True)
EW = sp.Integral(r ** 2 * w(Q1 / r ** 2), (r, rc, ri)) + sp.Integral(r ** 2 * w((Q1 + dQ) / r ** 2), (r, ri, RR))
force = -sp.diff(EW, ri).doit()                                       # = r_i^2 [w(s_out) - w(s_in)]
lim = sp.limit(sp.simplify(force / dQ), dQ, 0)
r3b = sp.simplify(lim - (Q1 / ri ** 2) / (1 - Q1 / ri ** 2))
if MUT:   # M1: un-held charge carries no polarization (f_P ~ 1e-10): the push on it is zero
    r3b_mut = sp.simplify(0 - (Q1 / ri ** 2) / (1 - Q1 / ri ** 2))
chk("D3", r3a == 0 and Wdens == 0 and r3b == 0,
    f"dw/ds = s/(1 - s): residual {r3a}; W(P) = (a0^2/K) w(s): residual {Wdens}; -dE_W/dr_i / dQ -> s/(1 - s) (units G = a0 = 1) as dQ -> 0: residual {r3b}")
# ---------------------------------------------------------------- D4 static balance = the law; uniqueness; point mass r_eq
yv, g = sp.symbols("y g", positive=True)
bal = sp.expand((s / (1 - s) - (yv + s)) * (1 - s))                  # A = g with g = y + s (units a0 = 1)
r4a = sp.simplify(bal - (s ** 2 + s * yv - yv))
su = sp.symbols("s_u"); roots = [rt.subs(su, s) for rt in sp.solve(sp.Eq(su ** 2 + su * yv - yv, 0), su)]
pos = [rt for rt in roots if sp.simplify(rt.subs(yv, sp.Rational(7, 3))) > 0]
lawres = sp.simplify(((yv + pos[0]) ** 2 - yv * ((yv + pos[0]) + 1)))
prod = sp.simplify(roots[0] * roots[1])
Xs, xs = sp.symbols("X x", positive=True)
# point mass, G = a0 = M = 1: s = X / x^2, y = 1 / x^2
req = sp.solve(sp.Eq(Xs ** 2 + Xs - xs ** 2, 0), xs)   # (s^2 + s y - y) x^4 with s = X/x^2, y = 1/x^2
reqp = [e for e in req if sp.simplify(e.subs(Xs, 2)) > 0]
r4c = sp.simplify(reqp[0] - sp.sqrt(Xs * (1 + Xs))) if reqp else None
Xlaw = lambda xx: (math.sqrt(1 + 4 * xx * xx) - 1) / 2
if MUT:   # M1: the held charge that moved out is un-held; balance with A = 0: 0 = (M + Q)/r^2 has no root for M + Q > 0
    nosol = sp.solve(sp.Eq(0, (M + Q) / r ** 2), r)
    chk("D4", False, f"M1: static balance with no push for the un-held charge: solutions {nosol} (none): no held equilibrium exists for charge that moved out")
    RES["M1_static_equilibrium"] = "NONE"
else:
    chk("D4", r4a == 0 and len(pos) == 1 and lawres == 0 and sp.simplify(prod + yv) == 0 and r4c == 0 and f"{Xlaw(60.0):.2f}" == "59.50",
        f"A = g <=> s^2 + s y - y = 0 (residual {r4a}); one positive root s = {sp.simplify(pos[0])} (product of roots {prod}); "
        f"g = y + s solves g^2 = y (g + 1) (row 4.1): residual {lawres}; point mass r_eq = sqrt(X (1 + X)) r_M: residual {r4c}; X(60) = {Xlaw(60.0):.4f}")
# ---------------------------------------------------------------- D5 stability (point mass, sympy) and ordering
F = (Xs / xs ** 2) / (1 - Xs / xs ** 2) - (1 + Xs) / xs ** 2
dF = sp.simplify(sp.diff(F, xs).subs(xs, sp.sqrt(Xs * (1 + Xs))))
dF_s = sp.factor(dF)
samp = [float(dF.subs(Xs, v_)) for v_ in (1e-4, 1e-2, 1, 10, 1e3, 1e5)]
dreq = sp.simplify(sp.diff(sp.sqrt(Xs * (1 + Xs)), Xs))
# Plummer baryons (a = 1, G = a0 = 1): M(<r) = m r^3/(1 + r^2)^1.5; Q_law(r) = r^2 s(y(r)); F_Q(r) with Q fixed
rg = np.geomspace(1e-3, 1e3, 4001); PL = rg ** 3 / (1 + rg ** 2) ** 1.5
mono_ok = True; stab_ok = True; worst = []
for lm in np.arange(-6.0, 6.01, 0.5):
    m = 10 ** lm; yl = m * PL / rg ** 2; sl = (-yl + np.sqrt(yl * yl + 4 * yl)) / 2; Ql = sl * rg ** 2
    mono_ok &= bool(np.all(np.diff(Ql) > 0))
    # stability: at fixed Q_i, F(r) = s/(1-s) - (M(r)+Q)/r^2 around r_i; derivative by central difference
    # analytic dF/dr at fixed Q (ds/dr = -2 s/r): (1/(1-s)^2)(-2 s/r) - M'(r)/r^2 + 2 (M + Q)/r^3 (a central difference loses it to rounding)
    dMr = m * 3 * rg ** 2 / (1 + rg ** 2) ** 2.5
    d = (1 / (1 - sl) ** 2) * (-2 * sl / rg) - dMr / rg ** 2 + 2 * (m * PL + Ql) / rg ** 3
    stab_ok &= bool(np.all(d < 0)); worst.append(float(np.max(d)))
if not MUT:
    chk("D5", all(v_ < 0 for v_ in samp) and mono_ok and stab_ok and sp.simplify(dreq) != 0,
        f"point mass dF/dr at r_eq = {dF_s} (< 0 at X = 1e-4..1e5: {['%.3g' % v_ for v_ in samp]}); dr_eq/dX = {dreq} > 0 (ordered); "
        f"Plummer, log10 m in [-6, 6]: Q_law(r) strictly increasing {mono_ok}, dF/dr < 0 at every sampled equilibrium {stab_ok}")
else:
    chk("D5", False, "M1: no held equilibrium to be stable (D4)")
# ---------------------------------------------------------------- D6 direction and size of the move
f_ = sp.symbols("f", positive=True)
# point mass M -> f M, charge Q fixed: r_eq^2 = G Q (Q + f M)/(a0 f M); in r_M(M) units with X = Q/M: x'^2 = X (X + f)/f
ratio = sp.sqrt((Xs * (Xs + f_) / f_) / (Xs * (1 + Xs)))
r6a = sp.simplify(ratio - sp.sqrt((Xs + f_) / (f_ * (1 + Xs))))
l0 = sp.limit(ratio, Xs, 0); linf = sp.limit(ratio, Xs, sp.oo)
dM = sp.simplify(sp.diff(sp.sqrt(G * Q * (Q + M) / (a0 * M)), M))
sgn = [float(dM.subs({G: 1, a0: 1, Q: qv, M: 1})) for qv in (1e-3, 1, 1e3)]
ratio_tab = {f"f {fv}": {f"X {Xv}": float(ratio.subs({Xs: Xv, f_: fv})) for Xv in (0.01, 1, 10, 59.5)} for fv in (0.5, 0.1, 0.01)}
if not MUT:
    chk("D6", r6a == 0 and l0 == 1 and sp.simplify(linf - 1 / sp.sqrt(f_)) == 0 and all(v_ < 0 for v_ in sgn),
        f"r_eq'/r_eq = sqrt((X + f)/(f (1 + X))) (residual {r6a}); X -> 0: {l0}; X -> oo: {linf}; dr_eq/dM = {dM} < 0")
    P("   r_eq'/r_eq table: " + "; ".join(f"{k}: " + ", ".join(f"{kk} {vv:.3f}" for kk, vv in d_.items()) for k, d_ in ratio_tab.items()))
else:
    chk("D6", False, "M1: shells that move out lose the push and fall back as cold dust (no outward equilibrium)")
RES["ratio_table"] = ratio_tab
# ---------------------------------------------------------------- D7 the ratchet
n, kk = sp.symbols("n k", integer=True, nonnegative=True); mo, mi = sp.symbols("mu_out mu_in", positive=True)
muK = sp.Piecewise((mo, n < kk), (mi, True))
vals = [muK.subs({kk: 2, n: nv}) for nv in range(0, 8)]
step_up = all(vals[j] == mi for j in range(2, 8))
fP = lambda kw, mu: kw ** 2 / (kw ** 2 + mu ** 2)
if not MUT:
    chk("D7", step_up, f"mu_K(n) at k = 2 for n = 0..7: {vals}; D_t n = sum delta >= 0 (Morse index only rises), so every re-crossing, inward or outward, keeps mu_in: the held state cannot be undone by moving out")
else:
    chk("D7", False, f"M1: an outward re-crossing sets n -> k - 1, mu_K -> mu_out; polarization share f_P drops to {fP(2 * math.pi / 0.05, 8.89e6):.1e} (k = 2 pi / 50 kpc, mu_out 8.89e6 / Mpc): the charge returns to the dust part")
# ---------------------------------------------------------------- D8 timescale
om2 = sp.simplify(-dF)                                                 # point mass, units G = a0 = M = 1 (r in r_M)
xeq = sp.sqrt(Xs * (1 + Xs)); gq = (1 + Xs) / xeq ** 2
Tratio = sp.simplify((2 * sp.pi / sp.sqrt(om2)) / (2 * sp.pi * sp.sqrt(xeq / gq)))
tr = {f"X {Xv}": float(Tratio.subs(Xs, Xv)) for Xv in (1e-3, 0.1, 1, 10, 59.5, 1e3)}
P(f"D8 T_osc / t_circ (point mass) = {Tratio}: " + ", ".join(f"{k} {v_:.3f}" for k, v_ in tr.items()))
# Plummer at R12 = 4/3 for y in a grid
R12 = 4 / 3; trp = {}
for ly in (-4, -3, -2, -1, 0, 1, 2):
    m = 10 ** ly; PL12 = R12 ** 3 / (1 + R12 ** 2) ** 1.5; yl = m * PL12 / R12 ** 2; sl = (-yl + math.sqrt(yl * yl + 4 * yl)) / 2; Qi = sl * R12 ** 2
    def Fq(rr): ss = Qi / rr ** 2; return ss / (1 - ss) - (m * rr ** 3 / (1 + rr * rr) ** 1.5 + Qi) / rr ** 2
    d = (Fq(R12 * (1 + 1e-6)) - Fq(R12 * (1 - 1e-6))) / (2e-6 * R12); gt = (m * PL12 + Qi) / R12 ** 2
    trp[f"log y {ly}"] = float((2 * math.pi / math.sqrt(-d)) / (2 * math.pi * math.sqrt(R12 / gt)))
P("D8 Plummer at r_1/2: T_osc / t_circ " + ", ".join(f"{k} {v_:.3f}" for k, v_ in trp.items()))
# illustrative dwarfs (labelled illustrative; not DG1 rows): today's stars only, equilibrium after the loss
GC = 4.30091e-3  # pc (km/s)^2 / Msun
ill = {}
for ft, a0v in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    a0pc = a0v * 3.0857e16 / 1e6
    for lab, Ms, Rh in (("ultra-faint-like M* 1e4, R_h 50 pc", 1e4, 50.0), ("classical-like M* 3e5, R_h 220 pc", 3e5, 220.0), ("Fornax-like M* 2e7, R_h 700 pc", 2e7, 700.0)):
        m = GC * Ms / (Rh ** 2 * a0pc); PL12 = R12 ** 3 / (1 + R12 ** 2) ** 1.5; yl = m * PL12 / R12 ** 2; sl = (-yl + math.sqrt(yl * yl + 4 * yl)) / 2; Qi = sl * R12 ** 2
        def Fq(rr): ss = Qi / rr ** 2; return ss / (1 - ss) - (m * rr ** 3 / (1 + rr * rr) ** 1.5 + Qi) / rr ** 2
        d = (Fq(R12 * (1 + 1e-6)) - Fq(R12 * (1 - 1e-6))) / (2e-6 * R12)           # units: a = 1, a0 = 1 -> time unit sqrt(a / a0)
        tu = math.sqrt(Rh * 3.0857e16 / a0v) / 3.156e13                              # Myr
        ill[f"{ft} | {lab}"] = dict(y=m, T_osc_Myr=2 * math.pi / math.sqrt(-d) * tu, v_c_kms=math.sqrt((m * PL12 + Qi) / R12 * Rh * a0pc))
for k, v_ in ill.items(): P(f"D8 {k}: y {v_['y']:.3g}, T_osc at r_1/2 {v_['T_osc_Myr']:.0f} Myr, v_c {v_['v_c_kms']:.1f} km/s")
RES.update(T_ratio_point_mass=tr, T_ratio_plummer=trp, illustrative=ill)
# ---------------------------------------------------------------- A3 (POST HOC, reported): single-shell unbinding under instantaneous loss
if not MUT:
    rr_, QQ, MM, ff = sp.symbols("r Q M f", positive=True)
    U = sp.sqrt(QQ) * sp.atanh(sp.sqrt(QQ) / rr_) - (ff * MM + QQ) / rr_          # U = Int_r^oo F dr, U(oo) = 0, dU/dr = -F
    Fsh = (QQ / rr_ ** 2) / (1 - QQ / rr_ ** 2) - (ff * MM + QQ) / rr_ ** 2
    resU = sp.simplify(sp.diff(U, rr_) + Fsh)
    fcrit = sp.sqrt(Xs * (1 + Xs)) * sp.sqrt(Xs) * sp.atanh(1 / sp.sqrt(1 + Xs)) - Xs    # U(r_eq) = 0 at M = 1
    resf = sp.simplify(U.subs({MM: 1, QQ: Xs, rr_: sp.sqrt(Xs * (1 + Xs)), ff: fcrit}))
    li0 = sp.limit(fcrit, Xs, 0, "+"); lioo = sp.limit(fcrit, Xs, sp.oo)
    fc_tab = {f"X {v_}": float(fcrit.subs(Xs, v_)) for v_ in (0.01, 0.1, 1, 10, 100, 1e4)}
    P(f"A3 (post hoc) U(r) = {U}: dU/dr + F residual {resU}; U(r_eq) = 0 at f_crit residual {resf}; f_crit limits X -> 0: {li0}, X -> oo: {lioo}")
    P("A3 f_crit(X): " + ", ".join(f"{k} {v_:.4f}" for k, v_ in fc_tab.items()) + "  (a shell at rest at r_eq is unbound after instantaneous loss to f < f_crit)")
    RES["A3_unbinding"] = dict(residual_U=str(resU), residual_fcrit=str(resf), lim0=str(li0), limoo=str(lioo), f_crit=fc_tab)
# ---------------------------------------------------------------- dust share (printed, not carried)
P("dust share of N on the held side (ACT2 B2, quoted): 5e-5 to 2.3e-3; dropped (mu_in -> 0) in D2-D6")
ok = all(c["ok"] for c in RES["checks"].values())
RES["all_pass"] = ok
if MUT:
    word = "NOT PUFF: no held equilibrium for charge that moves out (M1 bites in the derivation)"
else:
    word = "D1-D7 PASS (dynamical equation exists; push conservative; static balance = the law, unique; shells move out, ordered, stable)" if ok else "A DERIVATION CHECK FAILED"
RES["word"] = word
P(f"derivation: {word}  [{time.time() - T0:.1f} s]")
P("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v_) for k, v_ in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v_) for v_ in o]
    if isinstance(o, (np.floating, float)): return float(o)
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, (np.bool_,)): return bool(o)
    if isinstance(o, (str, int, bool)) or o is None: return o
    return str(o)
json.dump(clean(RES), open(os.path.join(HERE, TAG + ".json"), "w"), indent=1)
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
