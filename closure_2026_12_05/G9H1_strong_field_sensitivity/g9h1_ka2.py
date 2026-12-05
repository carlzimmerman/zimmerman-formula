#!/usr/bin/env python3
"""G9H1 part III, known answer KA2: weak-field sensitivity of a star in the khronometric theory, first order in the
couplings, by the stationary-Lagrangian read-off sigma = 2 C2 / m (FROZEN_CRITERIA.md ff06e7db24, part III).

Star rest frame, c = 1, K = 4 pi G. Static weak-field GR metric g00 = -(1 + 2 eps Phi), gij = (1 - 2 eps Phi) delta_ij.
Khronon tau = t + w z + eps (psi0 + w chi): the clock frame moves at -w z-hat relative to the star.
L_khr = sqrt(-g) (1/4K) [-lam theta^2 + alp a.a], expanded to O(eps^2), O(w^2), one Fourier mode k = (kx, 0, kz),
extremised over psi0, chi; the w^2 coefficient C2, averaged over directions (spherical star), gives sigma.
Twin TK: alp, lam -> 0 must give 0 exactly; alp != 0 must give sigma != 0.
Run: caffeinate -i nice -n 17 python3 -I -B g9h1_ka2.py.  kappa = 1/2 and 5.41 FITTED; adopts nothing.
"""
import os, sys, json, time
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT, RES = [], {"lane": "G9H1", "criteria": "ff06e7db24", "part": "III KA2", "checks": {}}


def say(s=""):
    print(s, flush=True); OUT.append(str(s))


def check(name, ok, detail):
    RES["checks"][name] = dict(ok=bool(ok), detail=str(detail))
    say(f"{name} {'PASS' if ok else 'FAIL'}  {detail}")


t, x, y, z = sp.symbols("t x y z", real=True)
X = (t, x, y, z)
eps, w = sp.symbols("epsilon w", real=True)
G = sp.Symbol("G", positive=True)
K = 4 * sp.pi * G
alp, lam = sp.symbols("alpha lambda", positive=True)
Phi = sp.Function("Phi")(x, y, z)
psi0 = sp.Function("psi0")(x, y, z)
chi = sp.Function("chi")(x, y, z)


def tr(e, ne=2, nw=2):
    e = sp.expand(e)
    out = 0
    for i in range(ne + 1):
        ei = e.coeff(eps, i)
        for j in range(nw + 1):
            out += ei.coeff(w, j) * eps ** i * w ** j
    return out


t0 = time.time()
g = sp.diag(-(1 + 2 * eps * Phi), 1 - 2 * eps * Phi, 1 - 2 * eps * Phi, 1 - 2 * eps * Phi)
gi = sp.diag(*[tr(sp.series(1 / g[i, i], eps, 0, 3).removeO()) for i in range(4)])
sqrtg = tr(sp.series(sp.sqrt(-g.det()), eps, 0, 3).removeO())
tau = t + w * z + eps * (psi0 + w * chi)
dtau = [sp.diff(tau, c) for c in X]
Q2 = tr(-sum(gi[i, i] * dtau[i] ** 2 for i in range(4)))
# 1/Q = (Q2)^(-1/2), Q2 = 1 + d with d = O(eps, w^2)
d = sp.expand(Q2 - 1)
invQ = tr(1 - d / 2 + 3 * d ** 2 / 8 - 5 * d ** 3 / 16 + 35 * d ** 4 / 128)
ul = [tr(-dtau[m] * invQ) for m in range(4)]
uu = [tr(gi[m, m] * ul[m]) for m in range(4)]
Gam = [[[tr(sum(gi[a, dd] * (sp.diff(g[dd, b], X[c]) + sp.diff(g[dd, c], X[b]) - sp.diff(g[b, c], X[dd]))
                for dd in range(4)) / 2) for c in range(4)] for b in range(4)] for a in range(4)]
Du = [[tr(sp.diff(ul[m], X[n]) - sum(Gam[l][n][m] * ul[l] for l in range(4))) for m in range(4)] for n in range(4)]
acc = [tr(sum(uu[n] * Du[n][m] for n in range(4))) for m in range(4)]
theta = tr(sum(gi[n, n] * Du[n][n] for n in range(4)))
aa = tr(sum(gi[m, m] * acc[m] ** 2 for m in range(4)))
L = tr(sqrtg * (-lam * theta ** 2 + alp * aa) / (4 * K))
L2 = sp.expand(L).coeff(eps, 2)
say(f"Lagrangian expanded ({time.time() - t0:.0f} s); O(eps^2) part has {len(sp.Add.make_args(L2))} terms")
# check u.u = -1 to the order kept
uu_norm = tr(sum(gi[m, m] * ul[m] ** 2 for m in range(4)) + 1)
check("norm_u", sp.simplify(uu_norm) == 0, f"u.u + 1 = {sp.simplify(uu_norm)} to O(eps^2 w^2)")

# ---- one Fourier mode, real fields, x-average
kx, kz = sp.symbols("k_x k_z", real=True)
E = sp.Symbol("E")
amps = {Phi: sp.symbols("f fb"), psi0: sp.symbols("p pb"), chi: sp.symbols("c cb")}


def mode(fn, nx, ny, nz):
    a1, a2 = amps[fn]
    if ny:
        return 0
    return a1 * (sp.I * kx) ** nx * (sp.I * kz) ** nz * E + a2 * (-sp.I * kx) ** nx * (-sp.I * kz) ** nz / E


rep = {}
for fn in amps:
    for der in L2.atoms(sp.Derivative):
        if der.expr == fn:
            cnt = {v_: 0 for v_ in (x, y, z)}
            for v_, n_ in der.variable_count:
                cnt[v_] += n_
            rep[der] = mode(fn, cnt[x], cnt[y], cnt[z])
L2m = L2.subs(rep)
L2m = L2m.subs({fn: mode(fn, 0, 0, 0) for fn in amps})
L2m = sp.expand(L2m)
Lavg = sp.expand(L2m.coeff(E, 0))
say(f"mode-averaged quadratic form: {len(sp.Add.make_args(Lavg))} terms")
f, fb = amps[Phi]; p, pb = amps[psi0]; c, cb = amps[chi]
eqs = [sp.diff(Lavg, v_) for v_ in (pb, p, cb, c)]
sol = sp.solve(eqs, [p, pb, c, cb], dict=True)
say(f"extremum: {len(sol)} solution(s)")
S0 = sol[0]
Lext = sp.simplify(Lavg.subs(S0))
k2 = kx ** 2 + kz ** 2
grad2 = 2 * k2 * f * fb               # <(grad Phi)^2> for this mode
cdir = sp.simplify(Lext / grad2)       # L = cdir * <(grad Phi)^2>
cw = sp.series(cdir, w, 0, 3).removeO()
c0 = sp.simplify(cw.coeff(w, 0)); c1 = sp.simplify(cw.coeff(w, 1)); c2 = sp.simplify(cw.coeff(w, 2))
say(f"c(w^0) = {c0}")
say(f"c(w^1) = {c1}")
say(f"c(w^2) = {c2}")
RES["psi0"] = str(sp.simplify(S0[p])); RES["chi"] = str(sp.simplify(S0[c]))
say(f"psi0 amplitude = {RES['psi0']};  chi amplitude = {RES['chi']}")
# direction average for an isotropic (spherical) spectrum: kx = k sin th, kz = k cos th, average over cos th
k, mu_ = sp.symbols("k mu", positive=True)
c2dir = sp.simplify(c2.subs({kx: k * sp.sqrt(1 - mu_ ** 2), kz: k * mu_}))
c2bar = sp.simplify(sp.integrate(c2dir, (mu_, -1, 1)) / 2)
say(f"c2 by direction (mu = cos angle to the clock flow) = {c2dir};  direction average = {c2bar}")
# Int (grad Phi)^2 d^3x = -8 pi G Omega (Omega = (1/2) Int rho Phi), so L_w2 = c2bar * (-8 pi G Omega) * w^2
# L = -m(gamma) = -m + m sigma w^2 / 2  =>  sigma = 2 C2 / m = -16 pi G c2bar Omega / m
Om_m = sp.Symbol("Omega_over_m")
sigma = sp.simplify(-16 * sp.pi * G * c2bar * Om_m)
a1 = -4 * alp
a2 = alp * (alp * (1 + 2 * lam) - lam) / (lam * (2 - alp))
a2_lin = sp.expand(sp.series(a2.subs({alp: sp.Symbol("e") * alp, lam: sp.Symbol("e") * lam}), sp.Symbol("e"), 0, 2)
                   .removeO().subs(sp.Symbol("e"), 1))
quoted = sp.simplify((a1 - sp.Rational(2, 3) * a2_lin) * Om_m)
say(f"sigma (this code) = {sigma}")
say(f"quoted (alpha1 - 2 alpha2/3) Omega/m, first order in couplings = {sp.expand(quoted)}  [GENERAL KNOWLEDGE, UNVERIFIED HERE]")
RES.update(sigma=str(sigma), quoted=str(quoted), c2bar=str(c2bar), c2dir=str(c2dir))

# graded scaling tests
r_ = sp.Symbol("r", positive=True)       # alp = r lam
s_lin = sp.simplify(sigma.subs(alp, r_ * lam))
sc = sp.Symbol("sc", positive=True)
lin_ok = sp.simplify(sigma.subs({alp: sc * alp, lam: sc * lam}) - sc * sigma) == 0
prop_ok = sp.simplify(sp.diff(sigma, Om_m, 2)) == 0 and sp.simplify(sigma.subs(Om_m, 0)) == 0
# (iii) functional form in r = alp/lam: sigma / (lam Omega/m) = A r + B r^2 ; quoted gives (-11/3) r - (1/3) r^2 ... ratio B/A
sl = sp.expand(sp.simplify(s_lin / (lam * Om_m)))
ql = sp.expand(sp.simplify(quoted.subs(alp, r_ * lam) / (lam * Om_m)))
A_m, B_m = sl.coeff(r_, 1), sl.coeff(r_, 2)
A_q, B_q = ql.coeff(r_, 1), ql.coeff(r_, 2)
other_m = sp.simplify(sl - A_m * r_ - B_m * r_ ** 2)
form_ok = other_m == 0 and A_m != 0 and sp.simplify(B_m / A_m - B_q / A_q) == 0
check("KA2_i_prop_Omega", prop_ok, f"sigma linear and homogeneous in Omega/m: {sigma}")
check("KA2_ii_linear_coupling", lin_ok, "sigma(s alp, s lam) = s sigma(alp, lam)")
check("KA2_iii_form", form_ok,
      f"sigma/(lam Omega/m) = {sl} (A={A_m}, B={B_m}, rest={other_m}); quoted {ql} (A={A_q}, B={B_q}); "
      f"B/A this code {sp.simplify(B_m / A_m) if A_m != 0 else 'undefined'} vs quoted {sp.simplify(B_q / A_q)}")
cc = sp.simplify(A_m / A_q) if A_q != 0 else None
say(f"information: overall constant c = sigma / quoted = {cc} (c = 1 matches the quoted prefactor)")
RES["c_overall"] = str(cc)
# twin TK
zero_gr = sp.simplify(sigma.subs({alp: 0})) if True else None
check("TK_GR_zero", sp.simplify(sigma.subs(alp, 0)) == 0 or sp.limit(s_lin.subs(r_, 0), lam, 0) == 0,
      f"alp = 0 (alpha1 = alpha2 = 0): sigma = {sp.simplify(sigma.subs(alp, 0))}")
val = sigma.subs({alp: sp.Rational(1, 100), lam: sp.Rational(1, 10), Om_m: -sp.Rational(3, 50)})
check("TK_planted_alpha1_bites", sp.simplify(val) != 0,
      f"alp = 0.01 (alpha1 = -0.04), lam = 0.1, Omega/m = -0.06 (C = 0.1 uniform sphere): sigma = {sp.N(val, 6)}")

n_ok = sum(1 for cc_ in RES["checks"].values() if cc_["ok"])
say(f"{n_ok}/{len(RES['checks'])} checks pass  ({time.time() - t0:.0f} s)")
with open(os.path.join(HERE, "g9h1_ka2.json"), "w") as fh:
    json.dump(RES, fh, indent=1, default=str)
with open(os.path.join(HERE, "g9h1_ka2.out"), "w") as fh:
    fh.write("\n".join(OUT) + "\n")
sys.exit(0 if n_ok == len(RES["checks"]) else 1)
