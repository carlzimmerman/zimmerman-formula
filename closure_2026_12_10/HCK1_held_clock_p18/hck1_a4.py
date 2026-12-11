"""HCK1 A4: P18M H3 (criteria FROZEN_CRITERIA_A4.md). Linear frozen-coefficient symbol outside the screen,
the Q >= 1 question, the junction Lopatinskii determinant, the W_g reader layer.
Run: python3 hck1_a4.py [MUTATE]. MUTATE flips the record relation's sign (b Pi = +mu Q (Q - 1))."""
import sys, json, itertools, time
import numpy as np
import sympy as sp
from scipy.optimize import minimize

MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
TAG = "_MUTATE" if MUT else ""
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
out = {"mutate": MUT}
T0 = time.time()

# ------------------------------------------------------------------ quadratic Lagrangian (derived, not typed)
t, x, y = sp.symbols("t x y", real=True)
eps = sp.symbols("eps")
a, Hl, Ht, gam, K, Q0 = sp.symbols("a H_l H_t gamma K Q0", positive=True)
P0, A0, th, sE, mL = sp.symbols("P0 A0 theta sigma_E m_L", real=True)
phi, ux, uy, h = [sp.Function(n)(t, x, y) for n in ("phi", "ux", "uy", "h")]
Qsq = (Q0 + eps*phi.diff(t))**2*(1 + eps*h) - eps**2*(phi.diff(x)**2 + phi.diff(y)**2)
Qf = sp.sqrt(Qsq)
LK2 = sp.expand(sp.series(a*(Qf - 1)**2, eps, 0, 3).removeO().coeff(eps, 2))
psi = sp.simplify(sp.series(sp.log(Qf), eps, 0, 2).removeO().coeff(eps, 1))
say("psi = delta ln Q =", psi)
say("K(Q) quadratic part:", sp.factor(sp.simplify(LK2)))
dAx, dAy = -psi.diff(x), -psi.diff(y)
dPi = ux.diff(x) + uy.diff(y) + P0*psi.diff(x) - A0*ux
L2 = (LK2 + ux*dAx + uy*dAy - (Hl*ux**2 + Ht*uy**2)/2 - gam*th*dPi**2/2
      + sE/(16*K)*(h.diff(t)**2 - h.diff(x)**2 - h.diff(y)**2))
Lint = sE/(16*K)*(h.diff(t)**2 - h.diff(x)**2 - h.diff(y)**2)
ell = -mL*psi**2/2          # generic surface (layer) term at Sigma, lower order
say("dropped as lower order: P0 * (second variation of A), -u.A0 cross terms inside dA, lambda n.P (constraint)")

fields = [phi, ux, uy, h]
s, lam, eta = sp.symbols("s lambda eta")
E = sp.exp(s*t + lam*x + sp.I*eta*y)
C = sp.symbols("C_phi C_ux C_uy C_h")
sub = {f: c*E for f, c in zip(fields, C)}

def symb(expr):
    return sp.expand(sp.simplify((expr.subs(sub).doit())/E))

from sympy.calculus.euler import euler_equations
EL = [eq.lhs for eq in euler_equations(L2, fields, [t, x, y])]
Mrows = [symb(e) for e in EL]
M = sp.Matrix([[sp.expand(r).coeff(c) for c in C] for r in Mrows])
detM = sp.expand(M.det(method="berkowitz"))
say("det M degree in lambda:", sp.Poly(detM, lam).degree(), "; in s:", sp.Poly(detM, s).degree())

# ------------------------------------------------------------------ S1 bulk symbol
say("== S1 bulk symbol outside the screen")
# symbolic: eliminate dP in 1+1 (eta = 0, lambda = i k), P0 = A0 = 0, decoupled metric (h = 0 block)
k = sp.symbols("k", positive=True)
Mc = M.subs({eta: 0, lam: sp.I*k, P0: 0, A0: 0})
clock = sp.Matrix([[Mc[0, 0], Mc[0, 1]], [Mc[1, 0], Mc[1, 1]]])
dc = sp.factor(clock.det())
say("clock + longitudinal P block det (1+1, P0 = A0 = 0):", dc)
for thv in (0, 1):
    w = sorted(set(sp.factor(sp.simplify(r**2)) for r in sp.solve(dc.subs(th, thv), s)), key=str)
    lim = [sp.limit(wi, k, sp.oo) for wi in w]
    lim2 = [sp.limit(wi/k**2, k, sp.oo) for wi in w]
    say(f"  theta = {thv}: s^2 =", w, "; k -> oo: s^2 ->", lim, "; s^2/k^2 ->", lim2)
    out[f"S1_symbolic_theta{thv}"] = {"s2": [str(v) for v in w], "lim": [str(v) for v in lim], "lim_over_k2": [str(v) for v in lim2]}
# Sherman-Morrison in 1+2
k1, k2, h1, h2, g_ = sp.symbols("k1 k2 h1 h2 g", positive=True)
Hm = sp.diag(h1, h2); kv = sp.Matrix([k1, k2])
lhs = sp.simplify((kv.T*(Hm + g_*kv*kv.T).inv()*kv)[0])
q = sp.simplify((kv.T*Hm.inv()*kv)[0])
sm_ok = sp.simplify(lhs - q/(1 + g_*q)) == 0
say("  Sherman-Morrison k.(H + g k k)^-1 k = q/(1 + g q):", sm_ok, "; capped below 1/g:", sp.simplify(1/g_ - q/(1 + g_*q)))
# principal factorisation with the metric: J-mixing cancels (P0 = A0 = 0, theta = 0, leading order in k)
R = sp.symbols("R", positive=True)
dfull = sp.expand(detM.subs({th: 0, P0: 0, A0: 0}).subs({lam: sp.I*k*R, eta: 0, s: s*R}))
lead = sp.Poly(dfull, R)
top = sp.factor(lead.coeffs()[0])
say("  leading-in-R term of det M (theta = 0, s and k scaled by R):", top)

pnames = [a, Hl, Ht, gam, P0, A0, Q0, th, sE, K, mL]
detS = sp.Poly(detM.subs(lam, sp.I*sp.Symbol("kx")), s)
kx = sp.Symbol("kx")
coefS = sp.lambdify([kx, eta] + pnames, detS.all_coeffs(), "numpy")
GRID = dict(a=[0.5, 2.0], Hl=[0.5, 2.0], gam=[0.5, 2.0], P0=[0.0, 0.7], A0=[0.0, 0.3], Q0=[0.8, 1.25])
def theta_rec(q0):
    # record relation b Pi = -mu Q (Q - 1), b > 0: Pi > 0 iff Q < 1 (MUTATE flips it)
    return (0 if q0 < 1 else 1) if MUT else (1 if q0 < 1 else 0)
def growth(par, kk, ang):
    c = np.array(coefS(kk*np.cos(ang), kk*np.sin(ang), *par), dtype=complex)
    c = c[np.argmax(np.abs(c) > 0):]
    return max(np.roots(c).real)
S1rows = []
for av, hl, gv, p0, a0v, q0 in itertools.product(*GRID.values()):
    for thv in (0, 1):
        par = [av, hl, 1.0, gv, p0, a0v, q0, thv, 1.0, 1.0, 0.0]
        G3 = max(growth(par, 1e3, ang) for ang in (0, np.pi/4, np.pi/2))
        G4 = max(growth(par, 1e4, ang) for ang in (0, np.pi/4, np.pi/2))
        if G4 > 1e-3*1e4 and abs(G4/1e4 - G3/1e3) <= 0.05*G4/1e4:
            cls = "UNBOUNDED"
        elif G4 <= 1.1*max(G3, 0) + 1e-9:
            cls = "BOUNDED"
        else:
            cls = "UNCLEAR"
        S1rows.append(dict(a=av, Hl=hl, gamma=gv, P0=p0, A0=a0v, Q0=q0, theta=thv, G1e3=G3, G1e4=G4, cls=cls,
                           on_record_branch=(thv == theta_rec(q0))))
for q0 in GRID["Q0"]:
    for thv in (0, 1):
        sel = [r for r in S1rows if r["Q0"] == q0 and r["theta"] == thv]
        cl = sorted(set(r["cls"] for r in sel))
        g3 = [r["G1e3"] for r in sel]; g4 = [r["G1e4"] for r in sel]
        say(f"  Q0 = {q0}, theta = {thv} ({'record branch' if thv == theta_rec(q0) else 'off the record branch'}): "
            f"classes {cl}; growth at k = 1e3: {min(g3):.4g} to {max(g3):.4g}; at k = 1e4: {min(g4):.4g} to {max(g4):.4g}")
out["S1"] = S1rows

# ------------------------------------------------------------------ S2 does Q >= 1 hold?
say("== S2 Q >= 1 where K(Q) is active?")
H0c = 67.4/299792.458   # per Mpc
QB = {}
for fn, mus in [("canonical", dict(constant=8.890e6, CTS1=1.00)), ("alt", dict(constant=8.889e6, CTS1=0.765))]:
    for br, mu in mus.items():
        QB[f"{fn}_{br}"] = 1.5*0.26*H0c**2/mu**2
        say(f"  (a) FRW today {fn} {br}: Qbar - 1 = (3/2) Omega_c (H0/c)^2/mu_K^2 = {QB[f'{fn}_{br}']:.3e} > 0")
say("  (b) record: the conserved comoving charge is D + Pi (mixed_dbi_evolution), not D; continuity keeps sign(D + Pi),"
    " not sign(Q - 1); no record bound gives Q >= 1 outside FRW")
qq, bb, mu_, Pi_ = sp.symbols("Q b mu Pi", positive=True)
relsign = sp.simplify(-mu_*qq*(qq - 1)/bb)
say("  (c) record relation Pi = -mu Q (Q - 1)/b:", relsign, "; Q = 0.8:", relsign.subs({qq: sp.Rational(4, 5)}),
    " (> 0 for b, mu > 0); Q = 1.25:", relsign.subs({qq: sp.Rational(5, 4)}))
for kk_, v in QB.items():
    say(f"  (d) beside, void Phi/c^2 = +1e-5: Q - 1 = {v - 1e-5:.3e} ({kk_})")
out["S2"] = {"Qbar_minus_1": QB, "void_Q_minus_1": {kk_: v - 1e-5 for kk_, v in QB.items()},
             "Q_ge_1": "NOT SHOWN"}
# (e) beside: physical size of the theta = 1 rate, c_eff^2 = 2 Q a g (1 - Q)/(1 + 2 Q^2 a g), a g = (mu_K L*)^2/4
pcMpc = 1/1.0e6
cms = 2.99792458e8
beside = {}
for fn, Ls_pc, mus in [("canonical", 21.7, dict(constant=8.890e6, CTS1=1.00)), ("alt", 22.9, dict(constant=8.889e6, CTS1=0.765))]:
    for br, mu in mus.items():
        ag = (mu*Ls_pc*pcMpc)**2/4
        qv = 1 - 1e-5
        ce = np.sqrt(2*qv*ag*(1 - qv)/(1 + 2*qv**2*ag))
        tk = 1e3/(2*np.pi*ce*cms)
        tL = Ls_pc*3.0857e16/(2*np.pi*ce*cms)/3.156e7
        beside[f"{fn}_{br}"] = dict(a_gamma=ag, c_eff=ce, efold_s_at_1km=tk, efold_yr_at_Lstar=tL)
        say(f"  (e) beside, void 1 - Q = 1e-5, {fn} {br}: a gamma_L = {ag:.3e}, c_eff/c = {ce:.3e}; e-fold time"
            f" {tk:.3e} s at wavelength 1 km, {tL:.3e} yr at wavelength L*")
out["S2"]["beside_rate"] = beside
recQlt1 = [r for r in S1rows if r["Q0"] < 1 and r["on_record_branch"]]
absorbs = all(r["cls"] == "BOUNDED" for r in recQlt1)
say("  J ABSORBS" if absorbs else "  J DOES NOT ABSORB on the record branch Q < 1 (theta = 1: gamma_L caps J at 1/gamma)")
out["S2"]["J"] = "ABSORBS" if absorbs else "DOES NOT ABSORB (Q < 1, Pi > 0)"

# ------------------------------------------------------------------ S3 junction Lopatinskii
say("== S3 junction (Sigma at x = 0; interior x < 0 GR proxy, exterior the S1 system)")
def flux(L, f):
    fx = f.diff(x)
    e = sp.diff(L, fx)
    e -= sp.diff(sp.diff(L, f.diff(t).diff(x)), t) if L.has(f.diff(t).diff(x)) else 0
    e -= sp.diff(sp.diff(L, f.diff(x).diff(y)), y) if L.has(f.diff(x).diff(y)) else 0
    return e
Fphi, Fux, Fh = flux(L2, phi), flux(L2, ux), flux(L2, h)
Fh_int = flux(Lint, h)
pt = phi.diff(t)
dell_h = sp.diff(ell, h)
dell_pt = sp.diff(ell.subs(pt, sp.Symbol("PT")), sp.Symbol("PT")).subs(sp.Symbol("PT"), pt)
B2 = -Fh + dell_h      # + Fh_int (interior, separate amplitude)
B3 = -Fphi - sp.diff(dell_pt, t)
B4 = -Fux
li, Chi = sp.symbols("lambda_i C_hi")
Ei = sp.exp(s*t + li*x + sp.I*eta*y)
def bsym(expr):
    return sp.expand(sp.simplify((expr.subs(sub).doit()/E).subs(x, 0)))
rows_ext = [[sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(1)]]     # B1: h_ext
for Bx in (B2, B3, B4):
    bx = bsym(Bx)
    rows_ext.append([bx.coeff(c) for c in C])
rows_int = [sp.Integer(-1),
            sp.expand(sp.simplify((Fh_int.subs(h, Chi*Ei).doit()/Ei)).coeff(Chi)), sp.Integer(0), sp.Integer(0)]
say("  B1 h continuous; B2 -F_h^ext + F_h^int + d ell/dh = 0 (variational Israel with layer); B3 clock natural condition;"
    " B4 -F_ux = gamma theta dPi = 0 (theta = 1 only)")
say("  F_ux =", sp.simplify(Fux))
# stable subspace E^s (Kreiss) from the linearised pencil, ordered QZ: robust where decaying roots coalesce
from scipy.linalg import ordqz
M0s, M1s, M2s = [M.applyfunc(lambda e: sp.expand(e).coeff(lam, j)) for j in range(3)]
assert sp.simplify(M0s + lam*M1s + lam**2*M2s - M) == sp.zeros(4, 4)
fM012 = sp.lambdify([s, eta] + pnames, [M0s, M1s, M2s], "numpy")
Rext = sp.Matrix(rows_ext)
assert all(sp.Poly(e, lam).degree() <= 1 for e in Rext if e != 0)
fB01 = sp.lambdify([s, eta] + pnames, [Rext.applyfunc(lambda e: sp.expand(e).coeff(lam, 0)),
                                        Rext.applyfunc(lambda e: sp.expand(e).coeff(lam, 1))], "numpy")
fRi = sp.lambdify([s, li, eta] + pnames, sp.Matrix(rows_int), "numpy")

def lop(sv, ev, par):
    thv = par[7]
    nb = 3 if thv == 0 else 4
    nd = nb - 1
    m0, m1, m2 = [np.array(m, dtype=complex) for m in fM012(sv, ev, *par)]
    I4, Z4 = np.eye(4), np.zeros((4, 4))
    A = np.block([[Z4, I4], [-m0, -m1]]); Bm = np.block([[I4, Z4], [Z4, m2]])
    def stable(al, be):
        al, be = np.asarray(al), np.asarray(be)
        fin = np.abs(be) > 1e-12*np.maximum(np.abs(al), 1)
        return np.logical_and(fin, (al/np.where(fin, be, 1)).real < 0)
    try:
        AA, BB, al, be, Qz, Zz = ordqz(A, Bm, sort=stable, output="complex")
    except ValueError:
        return None, -1, nd
    sdim = int(sum(1 for x_, y_ in zip(al, be) if stable(x_, y_)))
    if sdim != nd:
        return None, sdim, nd
    Zs = Zz[:, :sdim]
    b0, b1 = [np.array(m, dtype=complex)[:nb] for m in fB01(sv, ev, *par)]
    cols = (np.hstack([b0, b1]) @ Zs)
    lin = np.sqrt(sv**2 + ev**2 + 0j)
    if lin.real < 0: lin = -lin
    ci = np.array(fRi(sv, lin, ev, *par), dtype=complex).ravel()[:nb]
    B = np.hstack([cols, ci[:, None]/max(np.linalg.norm(ci), 1e-300)])
    rs = np.linalg.norm(B, axis=1, keepdims=True); rs[rs == 0] = 1
    return abs(np.linalg.det(B/rs)), sdim, nd

S3rows = []
for av, hl, gv, p0, a0v, q0, mlv in itertools.product(GRID["a"], GRID["Hl"], GRID["gam"], GRID["P0"], GRID["A0"],
                                                       GRID["Q0"], [0.0, 1.0]):
    for thv in (0, 1):
        bulk = [r for r in S1rows if r["a"] == av and r["Hl"] == hl and r["gamma"] == gv and r["P0"] == p0
                and r["A0"] == a0v and r["Q0"] == q0 and r["theta"] == thv][0]
        if bulk["cls"] != "BOUNDED" and not (q0 > 1 and thv == 1):
            continue
        par = [av, hl, 1.0, gv, p0, a0v, q0, thv, 1.0, 1.0, mlv]
        res = {}
        for ev in (10.0, 100.0, 1000.0):
            vals, bad = [], 0
            for re_ in np.linspace(0.05, 1.0, 8):
                for im_ in np.linspace(-1.5, 1.5, 13):
                    d, nd_, need = lop((re_ + 1j*im_)*ev, ev, par)
                    if d is None: bad += 1; continue
                    vals.append((d, re_, im_))
            vals.sort()
            best = vals[0]
            f = lambda z: (lop((z[0] + 1j*z[1])*ev, ev, par)[0] or 1e9) if (0.05 <= z[0] <= 1.0 and -1.5 <= z[1] <= 1.5) else 1e9
            m = minimize(f, [best[1], best[2]], method="Nelder-Mead", options=dict(xatol=1e-7, fatol=1e-14, maxiter=400))
            med = float(np.median([v[0] for v in vals]))
            res[ev] = dict(min=float(m.fun), at=[float(m.x[0]), float(m.x[1])], median=med, count_mismatch=bad)
        zero = all(res[ev]["min"] < 1e-6*res[ev]["median"] for ev in res)
        S3rows.append(dict(a=av, Hl=hl, gamma=gv, P0=p0, A0=a0v, Q0=q0, mL=mlv, theta=thv, res=res,
                           zero_all_eta=zero, record_branch=(thv == theta_rec(q0))))
nz = [r for r in S3rows if r["zero_all_eta"]]
minrat = min(min(r["res"][ev]["min"]/r["res"][ev]["median"] for ev in r["res"]) for r in S3rows)
mism = sum(r["res"][ev]["count_mismatch"] for r in S3rows for ev in r["res"])
say(f"  states scanned: {len(S3rows)}; with a zero at Re s/eta >= 0.05 for every eta: {len(nz)}; smallest min|Delta|/median:"
    f" {minrat:.3e}; decaying-root count mismatches: {mism}")
for r in S3rows[:4]:
    say("   ", {kk_: (r[kk_]) for kk_ in ("a", "Hl", "gamma", "P0", "A0", "Q0", "mL", "theta")},
        {ev: (round(r["res"][ev]["min"], 4), r["res"][ev]["at"]) for ev in r["res"]})
KL = "HOLDS" if not nz else "FAILS"
say("  KL", KL, "(no interface mode with Re s growing in proportion to the tangential frequency)" if KL == "HOLDS" else "")
say("  glancing beside: pure-GR transparent interface Delta_GR = -2 mu, zero at mu = 0 (Re s = 0) only")
out["S3"] = {"rows": S3rows, "KL": KL, "min_ratio": minrat}

# ------------------------------------------------------------------ S4 reader layer
say("== S4 reader layer")
r_ = sp.symbols("r", positive=True); Ms = sp.symbols("M", positive=True)
f0, f1, f2, f3 = sp.symbols("f0 f1 f2 f3")
Kr = f2**2 + 4*f1**2/r_**2 + 4*(1 - f0)**2/r_**4
Krp = sp.diff(Kr, f0)*f1 + sp.diff(Kr, f1)*f2 + sp.diff(Kr, f2)*f3 + sp.diff(Kr, r_)
J = f0*(Krp/Kr)**2
rg = 6/sp.sqrt(J + 72*sp.sqrt(Kr/48))
fs = 1 - 2*Ms/r_
schw = {f0: fs, f1: sp.diff(fs, r_), f2: sp.diff(fs, r_, 2), f3: sp.diff(fs, r_, 3)}
say("  Kr on Schwarzschild:", sp.simplify(Kr.subs(schw)), "; r_g:", sp.simplify(rg.subs(schw)))
drg = sp.simplify(sp.diff(rg, f3).subs(schw))
say("  d r_g / d f''' at Schwarzschild:", drg, "(nonzero)")
say("  so (1 - sigma(Psi[g])) f(Q) depends on third metric derivatives where sigma' f != 0: its metric variation has order"
    " up to six there; second order only if f = L_K = 0 on Sigma (Q = 1). Isolated mass at L*: Q - 1 = GM/(c^2 L*) != 0.")
say("  -> the reader is a BACKGROUND (non-dynamical) switch. Costs: prior geometry (Sigma not varied: A2's J0 diffeomorphism"
    " argument no longer applies); the Bianchi identity then needs [T_nn] = 0 across Sigma with no surface stress; the clock's"
    " normal stress is its pressure p_K = f = a(Q - 1)^2 = L_K (inside, K(Q) + mirror = 0), so Q = 1 on Sigma; the switch does not follow a moving or growing source by itself.")
Qs_ = sp.symbols("Q", positive=True)
pK = a*(Qs_ - 1)**2
rK = sp.factor(Qs_*sp.diff(pK, Qs_) - pK)
say("  k-essence L = f(Q): pressure p_K = f =", pK, "(= L_K, A2's layer); energy density Q f' - f =", rK,
    "; isolated mass at L*: Q - 1 = GM/(c^2 L*) != 0, so p_K != 0 on Sigma")
out["S4"] = {"drg_df3": str(drg), "pK": str(pK), "rhoK": str(rK), "second_order": False, "background_switch": True}

# ------------------------------------------------------------------ word
recUnb = [r for r in S1rows if r["on_record_branch"] and r["cls"] == "UNBOUNDED"]
if recUnb or KL == "FAILS":
    word = "ILL-POSED (clock gradient mode on Q < 1 states, where the record relation gives Pi > 0 and gamma_L caps J)" \
        if recUnb else "ILL-POSED (junction interface mode)"
elif all(r["cls"] == "BOUNDED" or (r["Q0"] > 1) for r in S1rows if r["on_record_branch"]) and KL == "HOLDS":
    word = "WELL-POSED (linear, frozen coefficients, background switch)"
else:
    word = "NOT DECIDED"
say("H3 WORD:", word)
out["word"] = word
out["seconds"] = time.time() - T0
json.dump(out, open(f"hck1_a4{TAG}.json", "w"), indent=1, default=str)
open(f"hck1_a4{TAG}.out", "w").write("\n".join(LOG) + "\n")
say("done", round(time.time() - T0, 1), "s")
