"""HCK1 A5: P18M H3 after A4 (criteria FROZEN_CRITERIA_A5.md). B: a Q >= 1 bound outside the screens, Q < 1 stationary
states (aligned branch profiles E1/E1g/E2, tilted annulus E3). R: repair classes F and J, graded on rows F, L, S, G.
Run: python3 hck1_a5.py [MUTATE]. MUTATE: repair uncompensated (Row L must FAIL) and eps = 0 (R-S1 must be UNBOUNDED).
The repair is a NEW ASSUMPTION; nothing here adopts it."""
import sys, json, itertools, time
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import minimize, brentq
from scipy.linalg import ordqz

MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
TAG = "_MUTATE" if MUT else ""
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
out = {"mutate": MUT}
T0 = time.time()

# ------------------------------------------------------------------ constants
c_ = 2.99792458e8; G_ = 6.674e-11; Msun = 1.98892e30; pc = 3.0857e16; Mpc = 1e6*pc; kpc = 1e3*pc
H0c = 67.4/299792.458   # per Mpc
FOOT = {"canonical": dict(a0=9.3603e-11, Ls=21.7, mu=dict(constant=8.890e6, CTS1=1.00)),
        "alt": dict(a0=1.1312e-10, Ls=22.9, mu=dict(constant=8.889e6, CTS1=0.765))}
QB = {(fn, br): 1.5*0.26*H0c**2/mu**2 for fn, d in FOOT.items() for br, mu in d["mu"].items()}

# ================================================================== B: Q >= 1 ?
say("== B0 aligned static branch: khronon equation and multiplier (sympy, static aligned ansatz tau = q t)")
tt, rr, th_, ph_ = sp.symbols("t r theta phi", real=True)
N = sp.Function("N")(rr); B = sp.Function("B")(rr); rhoQ = sp.Function("rhoQ")(rr); Pr = sp.Function("Pr")(rr)
qv, gam_s = sp.symbols("q gamma", positive=True)
Pip = sp.Function("Pip")(rr)
coords = [tt, rr, th_, ph_]
gdiag = [-N**2, B**2, rr**2, rr**2*sp.sin(th_)**2]
sqrtg = N*B*rr**2*sp.sin(th_)
n_up = [1/N, 0, 0, 0]                        # unit normal of tau = q t leaves (aligned)
ndlnN = sum(n_up[i]*sp.diff(sp.log(N), coords[i]) for i in range(4))
ndPi = sum(n_up[i]*sp.diff(Pip, coords[i]) for i in range(4))
lam_al = sp.simplify((1 + gam_s*Pip)*ndlnN + gam_s*ndPi)
P_up = [0, Pr/B**2, 0, 0]                    # radial leaf vector P^r
Qal = qv/N
cur = [n_up[i]*rhoQ - lam_al*P_up[i]/Qal for i in range(4)]
divJ = sp.simplify(sum(sp.diff(sqrtg*cur[i], coords[i]) for i in range(4))/sqrtg)
say("  lambda on the aligned static branch:", lam_al, "; radial current:", sp.simplify(cur[1]),
    "; divergence of the khronon current:", divJ)
B0_ok = (lam_al == 0) and (sp.simplify(cur[1]) == 0) and (divJ == 0)
say("  khronon equation holds identically:", B0_ok, "-> Q = q/N is a stationary state of (A) for every static lapse")
out["B0"] = dict(lambda_=str(lam_al), radial_current=str(cur[1]), div=str(divJ), identically=B0_ok)
void_word = "REAL STATIONARY (aligned branch)" if B0_ok else "ARTEFACT"
say("  A4 void estimate Q - 1 = (Qbar - 1) - Phi/c^2:", void_word)

say("== B1 tilted branch: does the relation or the charge d/Q fix sign(Q - 1)?")
Qs, mus, gs, cs, xs = sp.symbols("Q mu gamma c x", positive=True)
Pi_root = 2*cs/(1 + sp.sqrt(1 + 4*gs*cs))
chk = sp.simplify((1 + gs*Pi_root)*Pi_root - cs)
say("  root Pi = 2c/(1 + sqrt(1 + 4 gamma c)), c = mu Q (1 - Q): (1 + gamma Pi) Pi - c =", chk, "; Pi > 0 for c > 0")
dch = xs**2/(1 - xs)
say("  tilted charge d/Q with d = (a0^2/K) x^2/(1 - x) >= 0 on 0 <= x < 1, for Q = 0.9 and Q = 1.1 alike: sign carries"
    " no information on Q - 1")
out["B1"] = dict(root_check=str(chk))

say("== B3 the barrier from FRW inward: lengths pi/mu_K (Helmholtz zeroth-order term)")
B3 = {}
for fn, d in FOOT.items():
    for br, mu in d["mu"].items():
        Lpi = np.pi/mu      # Mpc
        B3[f"{fn}_{br}"] = dict(pi_over_muK_Mpc=Lpi, pi_over_muK_pc=Lpi*1e6, over_Lstar=Lpi*1e6/d["Ls"])
        say(f"  {fn} {br}: pi/mu_K = {Lpi:.4g} Mpc = {Lpi*1e6:.4g} pc = {Lpi*1e6/d['Ls']:.4g} L*")
out["B3"] = B3

say("== B4 record static profiles, aligned branch, gamma_L = 0 reduction, law mu(x) = x/(1 + x)")
def s_t(g, a0):  # law flux function mu(|g|/a0) g
    return g*abs(g)/(a0 + abs(g))
def s_p(g, a0):  # K P = (1 - mu) g
    return a0*g/(a0 + abs(g))
def g_of(y, a0):  # invert s_t(g) = y
    gy = (abs(y) + np.sqrt(y*y + 4*abs(y)*a0))/2
    return np.sign(y)*gy
def profile(fn, br, kind):
    d = FOOT[fn]; a0 = d["a0"]; mu = d["mu"][br]/Mpc; Ls = d["Ls"]*pc; qm1 = QB[(fn, br)]
    if kind == "E2":
        u0 = -1e-5; ph0 = qm1 - u0
        rs = 1e-6/mu
        F0 = mu**2*c_**2*u0*rs**3/3
        y0 = [ph0, F0]; r0 = rs; r1 = 50/mu
    else:
        M = (1.0 if kind == "E1" else 6e10)*Msun
        r0 = Ls if kind == "E1" else 30*kpc
        y0 = [-G_*M/r0/c_**2, G_*M]; r1 = r0 + 4*np.pi/mu
    def rhs(r, y):
        ph, F = y
        u = qm1 - ph
        g = g_of(F/r**2, a0)
        return [g/c_**2, r**2*mu**2*c_**2*u]
    ev = lambda r, y: (qm1 - y[0])
    ev.terminal = (kind == "E2"); ev.direction = 1
    sol = solve_ivp(rhs, (r0, r1), y0, method="DOP853", rtol=1e-10, atol=[1e-30, abs(y0[1])*1e-14 + 1e-30],
                    dense_output=True, events=ev if kind == "E2" else None, max_step=(r1 - r0)/4000)
    rg = np.linspace(r0, sol.t[-1], 20001)[1:-1]
    ph, F = sol.sol(rg)
    u = qm1 - ph
    g = np.array([g_of(Fi/ri**2, a0) for Fi, ri in zip(F, rg)])
    Fp = rg**2*mu**2*c_**2*u
    st = g*np.abs(g)/(a0 + np.abs(g)); stp = np.abs(g)*(2*a0 + np.abs(g))/(a0 + np.abs(g))**2
    gp = (Fp - 2*rg*st)/np.where(stp > 0, rg**2*stp, np.inf)
    sp_ = s_p(g, a0); spp = a0**2/(a0 + np.abs(g))**2
    KPi_r2 = 2*rg*sp_ + rg**2*spp*gp                    # d/dr [r^2 K P]
    p = np.abs(g)/(a0 + np.abs(g))
    pprime = a0*gp/(a0 + np.abs(g))**2                  # P-hat.grad p, P-hat = sgn(g) r-hat
    rP = -2*p*(1 - p)/((2 - p)*np.where(pprime != 0, pprime, np.nan))
    neg = u < 0
    ill = neg & (KPi_r2 > 0)
    unscr = rP >= Ls
    gsize = (mu*Ls)**2/2
    res = dict(r_end_pc=sol.t[-1]/pc, gamma_size=gsize, evaluated=(gsize <= 1e-2) or kind == "E2",
               first_u_neg_pc=(float(rg[neg][0]/pc) if neg.any() else None),
               frac_u_neg=float(neg.mean()), u_min=float(u.min()), u_max=float(u.max()),
               ill_shell=bool(ill.any()), ill_unscreened=bool((ill & unscr).any()),
               ill_first_pc=(float(rg[ill][0]/pc) if ill.any() else None),
               frac_neg_unscreened=(float((neg & unscr).sum()/max(neg.sum(), 1))))
    if kind == "E2":
        res["Pi_max_on_u_neg"] = float(KPi_r2[neg].max()) if neg.any() else None
        res["Pi_le_0_on_u_neg"] = bool((KPi_r2[neg] <= 1e-12*np.abs(KPi_r2[neg]).max()).all()) if neg.any() else None
        chargeQ = KPi_r2/rg**2 + mu**2*c_**2*u        # K rho_Q to leading order
        res["charge_negative"] = bool((chargeQ[neg] < 0).all())
        res["void_radius_pc"] = sol.t[-1]/pc
    return res
B4 = {}
for fn in FOOT:
    for br in ("CTS1", "constant"):
        for kind in ("E1", "E1g", "E2"):
            rres = profile(fn, br, kind)
            B4[f"{fn}_{br}_{kind}"] = rres
            say(f"  {kind} {fn} {br}:", {k_: (round(v, 6) if isinstance(v, float) else v) for k_, v in rres.items()})
out["B4"] = B4

say("== B6 tilted annulus E3 (record's mixed_stationary system, gamma_L kept exactly; G = c = 1, kpc)")
def tilted(fn, br, u1, r1=50.0, r2=60.0):
    d = FOOT[fn]
    a0 = d["a0"]/c_**2*kpc; muK = d["mu"][br]/1000.0; Ls = d["Ls"]/1000.0
    K = 4*np.pi; gam = K*Ls**2/2; mu = muK**2/K; Msg = G_*Msun/c_**2/kpc
    m1 = 6e10*Msg; N1 = np.sqrt(1 - 2*m1/r1); Ps1 = 0.1*a0/K; Q1 = 1 + u1; q = 1.2*N1*Q1
    def parts(r, y):
        Ps, u, dN, dm_ = y; Nl = N1 + dN; m = m1 + dm_
        Q = 1 + u
        if u < 0:
            cc = -mu*Q*u; Pi = 2*cc/(1 + np.sqrt(1 + 4*gam*cc)); Piu = -mu*(1 + 2*u)/(1 + 2*gam*Pi)
        else:
            Pi = -mu*Q*u; Piu = -mu*(1 + 2*u)
        b = 1 + gam*max(Pi, 0.0)
        f = 1 - 2*m/r; Bm = 1/np.sqrt(f); Gam = q/(Nl*Q)
        x = K*abs(Ps)/a0; UP = a0*x/(1 - x)*np.sign(Ps)
        W = (a0**2/K)*(-x - np.log1p(-x)); pd = mu*u**2/2
        e = W - pd - gam*max(Pi, 0.0)**2/2
        dsig = ((gam*Piu*Q if Pi > 0 else 0.0) - b)/Q**2
        return dict(Q=Q, Pi=Pi, b=b, f=f, B=Bm, Gam=Gam, x=x, UP=UP, e=e, dsig=dsig, W=W)
    def rhs(r, y):
        Ps, u, dN, dm_ = y; Nl = N1 + dN; m = m1 + dm_; P = parts(r, y)
        dPs = (P["B"]/P["Gam"])*P["Pi"] - 2*Ps/r
        du = (Nl*P["B"]/q)*P["UP"]/P["dsig"]
        dN = Nl*(m + 4*np.pi*r**3*(0 - P["e"]))/(r**2*P["f"])
        dm = 4*np.pi*r**2*P["e"]
        return [dPs, du, dN, dm]
    y0 = [Ps1, u1, 0.0, 0.0]
    sol = solve_ivp(rhs, (r1, r2), y0, method="DOP853", rtol=1e-12,
                    atol=[abs(Ps1)*1e-14, abs(u1)*1e-14, 1e-22, abs(m1)*1e-20], dense_output=True)
    ok_int = sol.status == 0
    rg = np.linspace(r1, sol.t[-1], 2001)[1:-1]
    Y = sol.sol(rg)
    Ps_, u_, dN_, dm__ = Y
    PP = [parts(ri, Y[:, i]) for i, ri in enumerate(rg)]
    checks = dict(u_neg=bool((u_ < 0).all()), Pi_pos=all(p_["Pi"] > 0 for p_ in PP),
                  x_ok=all(0 < p_["x"] < 1 for p_ in PP), e_pos=all(p_["e"] > 0 for p_ in PP),
                  f_pos=all(p_["f"] > 0 for p_ in PP), Gam_gt1=all(p_["Gam"] > 1 for p_ in PP), reached_r2=ok_int)
    # residuals by central differences of the dense solution
    h = 1e-3*(rg[-1] - rg[0]); worst = 0.0
    for ri in rg[5:-5:50]:
        fd = (sol.sol(ri + h) - sol.sol(ri - h))/(2*h)
        rh = np.array(rhs(ri, sol.sol(ri)))
        sc = np.maximum(np.abs(rh), np.abs(np.array(rhs(rg[0], sol.sol(rg[0])))))
        worst = max(worst, float(np.max(np.abs(fd - rh)/np.where(sc > 0, sc, 1))))
    checks["residual_le_1e-6"] = worst <= 1e-6
    # reader: p = x, p' = sgn(P_s) dp/dl, dl = B dr
    xs_ = np.array([p_["x"] for p_ in PP]); Bs = np.array([p_["B"] for p_ in PP])
    dx = np.gradient(xs_, rg)/Bs*np.sign(Ps_)
    rP = -2*xs_*(1 - xs_)/((2 - xs_)*dx)
    checks["reader_unscreened"] = bool((rP >= Ls).all())
    passes = all(checks.values())
    return dict(checks=checks, passes=passes, residual=worst, r_end=float(sol.t[-1]), msg=sol.message,
                u_range=[float(u_.min()), float(u_.max())], Pi_range=[min(p_["Pi"] for p_ in PP), max(p_["Pi"] for p_ in PP)],
                x_range=[float(xs_.min()), float(xs_.max())], e_min=min(p_["e"] for p_ in PP),
                rP_min_kpc=float(np.nanmin(rP)), gammaPi_max=max(gam*p_["Pi"] for p_ in PP),
                width_cap_1mQ_at_w10=float(a0/(muK**2*10.0)))
E3 = {}
for fn in FOOT:
    for br, u1 in (("CTS1", -1e-5), ("constant", -1e-16)):
        res = tilted(fn, br, u1)
        E3[f"{fn}_{br}"] = res
        say(f"  E3 {fn} {br} (u1 = {u1}): passes = {res['passes']}; checks {res['checks']}; residual {res['residual']:.2e};"
            f" r_end {res['r_end']:.4g} kpc; u {res['u_range'][0]:.4e}..{res['u_range'][1]:.4e}; Pi {res['Pi_range'][0]:.3e}..{res['Pi_range'][1]:.3e};"
            f" x {res['x_range'][0]:.4f}..{res['x_range'][1]:.4f}; e_min {res['e_min']:.3e}; r_P min {res['rP_min_kpc']:.4g} kpc;"
            f" gamma Pi max {res['gammaPi_max']:.3e}; width cap 1 - Q <= a0/(mu_K^2 w) at w = 10 kpc: {res['width_cap_1mQ_at_w10']:.3e}")
# beside, not graded (A5-D1): CTS1 at u1 = -1e-6, where p_d = mu u^2/2 < W at x = 0.1
for fn in FOOT:
    res = tilted(fn, "CTS1", -1e-6)
    E3[f"{fn}_CTS1_u1e-6_beside"] = res
    say(f"  beside (A5-D1, not graded) E3 {fn} CTS1 u1 = -1e-6: passes = {res['passes']}; checks {res['checks']};"
        f" residual {res['residual']:.2e}; e_min {res['e_min']:.3e}; u {res['u_range'][0]:.4e}..{res['u_range'][1]:.4e}")
# beside, not graded: constant branch on a short annulus
for fn in FOOT:
    res = tilted(fn, "constant", -1e-16, r1=50.0, r2=50.0 + 1e-5)
    E3[f"{fn}_constant_short_beside"] = res
    say(f"  beside (not graded) E3 {fn} constant, annulus 1e-5 kpc: passes = {res['passes']}; checks {res['checks']}")
out["E3"] = E3

B_Q_ge_1 = "PROVED (scope: aligned static branch, weak field, spherical, rho_b + rho_Q >= 0, Lean B2)"
exist = []
for fn in FOOT:
    for br in ("CTS1", "constant"):
        if E3[f"{fn}_{br}"]["passes"]:
            exist.append(f"E3 tilted {fn} {br} (Pi > 0)")
        for kind in ("E1", "E1g"):
            r_ = B4[f"{fn}_{br}_{kind}"]
            if r_["evaluated"] and r_["ill_unscreened"]:
                exist.append(f"{kind} aligned {fn} {br} (Pi > 0)")
        r_ = B4[f"{fn}_{br}_E2"]
        if r_["frac_u_neg"] > 0 and r_["Pi_le_0_on_u_neg"] and r_["frac_neg_unscreened"] > 0:
            exist.append(f"E2 aligned void {fn} {br} (Pi <= 0)")
per_foot = {fn: any(e.startswith(f"E3 tilted {fn}") for e in exist) or
            any((f" {fn} " in e and "Pi > 0" in e) for e in exist) for fn in FOOT}
B_word = []
B_word.append("Q >= 1 " + B_Q_ge_1)
if all(per_foot.values()):
    B_word.append("Q < 1 STATIONARY STATES EXIST (examples: " + "; ".join(exist) + ")")
say("B WORDS:", " | ".join(B_word))
out["B_words"] = B_word; out["examples"] = exist; out["void"] = void_word

# ================================================================== R: repair
say("== R class F: cap 1/(gamma F'') for any F'' > 0; range of Pi0 reached on the tilted branch")
RF = {}
for fn, d in FOOT.items():
    for br, mu in d["mu"].items():
        a0 = d["a0"]/c_**2; muK = mu/Mpc; Ls = d["Ls"]*pc; Kk = 1.0   # Pi measured as K Pi (1/m^2)
        gam = Ls**2/2   # gamma_L K, with K Pi as variable
        cmax = muK**2/4
        Pimax = 2*cmax/(1 + np.sqrt(1 + 4*gam*cmax))
        Msol = G_*Msun/c_**2
        Pi_scr = np.sqrt(Msol*a0)/Ls**2          # K Pi at L* round 1 Msun, deep law exterior
        RF[f"{fn}_{br}"] = dict(KPi_max_tilted=Pimax, KPi_screen_Lstar_1Msun=Pi_scr, covers=Pimax > Pi_scr)
        say(f"  {fn} {br}: tilted Q < 1 states reach K Pi0 in (0, {Pimax:.3e}] m^-2; the solar screen's K Pi at L* is"
            f" {Pi_scr:.3e}: F linear on the reached range {'covers' if Pimax > Pi_scr else 'does not cover'} it")
RF_word = "NO REPAIR IN CLASS F (every reached Pi0 with F'' > 0 is capped; F linear on the reached range removes the gamma D Pi_+ screen term there)"
say(" ", RF_word)
out["RF"] = dict(rows=RF, word=RF_word)

say("== R class J: (1 - s)(eps/2) A.A with W compensated (NEW ASSUMPTION)")
t, x, y = sp.symbols("t x y", real=True)
eps = sp.symbols("eps")
a, Hl, Ht, gam, K, Q0 = sp.symbols("a H_l H_t gamma K Q0", positive=True)
P0, A0, th, sE, mL, er = sp.symbols("P0 A0 theta sigma_E m_L e_r", real=True)
phi, ux, uy, h = [sp.Function(n)(t, x, y) for n in ("phi", "ux", "uy", "h")]
Qsq = (Q0 + eps*phi.diff(t))**2*(1 + eps*h) - eps**2*(phi.diff(x)**2 + phi.diff(y)**2)
Qf = sp.sqrt(Qsq)
LK2 = sp.expand(sp.series(a*(Qf - 1)**2, eps, 0, 3).removeO().coeff(eps, 2))
psi = sp.simplify(sp.series(sp.log(Qf), eps, 0, 2).removeO().coeff(eps, 1))
dAx, dAy = -psi.diff(x), -psi.diff(y)
dPi = ux.diff(x) + uy.diff(y) + P0*psi.diff(x) - A0*ux
COMP = not MUT
epsJ = er/Hl                         # eps = e/H_l
Hle = Hl/(1 - epsJ*Hl) if COMP else Hl
Hte = Ht/(1 - epsJ*Ht) if COMP else Ht
L2 = (LK2 + ux*dAx + uy*dAy - (Hle*ux**2 + Hte*uy**2)/2 + epsJ*(dAx**2 + dAy**2)/2 - gam*th*dPi**2/2
      + sE/(16*K)*(h.diff(t)**2 - h.diff(x)**2 - h.diff(y)**2))
Lint = sE/(16*K)*(h.diff(t)**2 - h.diff(x)**2 - h.diff(y)**2)
ell = -mL*psi**2/2
say("  exterior quadratic Lagrangian: A4's with + (eps/2)|dA|^2 and H ->", "H/(1 - eps H) (compensated)" if COMP else "H (UNCOMPENSATED, MUTATE)")
fields = [phi, ux, uy, h]
s, lam, eta = sp.symbols("s lambda eta")
E = sp.exp(s*t + lam*x + sp.I*eta*y)
C = sp.symbols("C_phi C_ux C_uy C_h")
sub = {f: c*E for f, c in zip(fields, C)}
def symb(expr):
    return sp.expand(sp.simplify((expr.subs(sub).doit())/E))
from sympy.calculus.euler import euler_equations
EL = [eq.lhs for eq in euler_equations(L2, fields, [t, x, y])]
M = sp.Matrix([[sp.expand(symb(e)).coeff(c) for c in C] for e in EL])
detM = sp.expand(M.det(method="berkowitz"))
say("  det M degree in lambda:", sp.Poly(detM, lam).degree(), "; in s:", sp.Poly(detM, s).degree())
k = sp.symbols("k", positive=True)
Mc = M.subs({eta: 0, lam: sp.I*k, P0: 0, A0: 0})
clock = sp.Matrix([[Mc[0, 0], Mc[0, 1]], [Mc[1, 0], Mc[1, 1]]])
dc = sp.factor(clock.det())
RS1sym = {}; RS1obj = {}
for thv in (0, 1):
    w = sorted(set(sp.factor(sp.simplify(r**2)) for r in sp.solve(dc.subs(th, thv), s)), key=str)
    lim = [sp.simplify(sp.limit(wi, k, sp.oo)) for wi in w]
    say(f"  R-S1 symbolic theta = {thv}: s^2 =", w, "; k -> oo:", lim)
    RS1sym[thv] = dict(s2=[str(v) for v in w], lim=[str(v) for v in lim])
    RS1obj[thv] = lim
kin = sp.factor(sp.Poly(sp.expand(dc), s).coeffs()[0])
say("  R-ghost: coefficient of the highest power of s in the clock block:", kin)
out["RS1_symbolic"] = RS1sym; out["R_ghost_coeff"] = str(kin)

pnames = [a, Hl, Ht, gam, P0, A0, Q0, th, sE, K, mL, er]
kx = sp.Symbol("kx")
detS = sp.Poly(detM.subs(lam, sp.I*kx), s)
coefS = sp.lambdify([kx, eta] + pnames, detS.all_coeffs(), "numpy")
GRID = dict(a=[0.5, 2.0], Hl=[0.5, 2.0], gam=[0.5, 2.0], P0=[0.0, 0.7], A0=[0.0, 0.3], Q0=[0.8, 1.25])
EGRID = [0.0] if MUT else [0.05, 0.2]
def growth(par, kk, ang):
    cfs = np.array(coefS(kk*np.cos(ang), kk*np.sin(ang), *par), dtype=complex)
    cfs = cfs[np.argmax(np.abs(cfs) > 0):]
    return max(np.roots(cfs).real)
RS1 = []
for ev_ in EGRID:
    for av, hl, gv, p0, a0v, q0 in itertools.product(*GRID.values()):
        for thv in (0, 1):
            par = [av, hl, 1.0, gv, p0, a0v, q0, thv, 1.0, 1.0, 0.0, ev_]
            G3 = max(growth(par, 1e3, ang) for ang in (0, np.pi/4, np.pi/2))
            G4 = max(growth(par, 1e4, ang) for ang in (0, np.pi/4, np.pi/2))
            if G4 > 1e-3*1e4 and abs(G4/1e4 - G3/1e3) <= 0.05*G4/1e4:
                cls = "UNBOUNDED"
            elif G4 <= 1.1*max(G3, 0) + 1e-9:
                cls = "BOUNDED"
            else:
                cls = "UNCLEAR"
            kin_v = float(sp.N(kin.subs({a: av, Hl: hl, Ht: 1.0, gam: gv, Q0: q0, th: thv, K: 1.0, sE: 1.0, er: ev_, k: 10.0})))
            RS1.append(dict(e=ev_, a=av, Hl=hl, gamma=gv, P0=p0, A0=a0v, Q0=q0, theta=thv, G1e3=G3, G1e4=G4, cls=cls, kin=kin_v))
for ev_ in EGRID:
    for q0 in GRID["Q0"]:
        for thv in (0, 1):
            sel = [r for r in RS1 if r["e"] == ev_ and r["Q0"] == q0 and r["theta"] == thv]
            say(f"  R-S1 e = {ev_}, Q0 = {q0}, theta = {thv}: classes {sorted(set(r['cls'] for r in sel))};"
                f" growth at 1e4: {min(r['G1e4'] for r in sel):.4g} to {max(r['G1e4'] for r in sel):.4g}")
RS1_bounded = all(r["cls"] == "BOUNDED" for r in RS1)
ghost_ok = all(r["kin"] > 0 for r in RS1)
say("  R-S1 all BOUNDED:", RS1_bounded, "; R-ghost kinetic coefficient > 0 on the grid:", ghost_ok)
out["RS1"] = RS1

say("== R-S3 junction Lopatinskii with the repair (eta = 100, 1000)")
def flux(L, f):
    fx = f.diff(x)
    e_ = sp.diff(L, fx)
    e_ -= sp.diff(sp.diff(L, f.diff(t).diff(x)), t) if L.has(f.diff(t).diff(x)) else 0
    e_ -= sp.diff(sp.diff(L, f.diff(x).diff(y)), y) if L.has(f.diff(x).diff(y)) else 0
    return e_
Fphi, Fux, Fh = flux(L2, phi), flux(L2, ux), flux(L2, h)
Fh_int = flux(Lint, h)
pt = phi.diff(t)
dell_h = sp.diff(ell, h)
PT = sp.Symbol("PT")
dell_pt = sp.diff(ell.subs(pt, PT), PT).subs(PT, pt)
B2 = -Fh + dell_h; B3_ = -Fphi - sp.diff(dell_pt, t); B4_ = -Fux
li, Chi = sp.symbols("lambda_i C_hi")
Ei = sp.exp(s*t + li*x + sp.I*eta*y)
def bsym(expr):
    return sp.expand(sp.simplify((expr.subs(sub).doit()/E).subs(x, 0)))
rows_ext = [[sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(1)]]
for Bx in (B2, B3_, B4_):
    bx = bsym(Bx)
    rows_ext.append([bx.coeff(cc) for cc in C])
rows_int = [sp.Integer(-1), sp.expand(sp.simplify((Fh_int.subs(h, Chi*Ei).doit()/Ei)).coeff(Chi)), sp.Integer(0), sp.Integer(0)]
M0s, M1s, M2s = [M.applyfunc(lambda e_: sp.expand(e_).coeff(lam, j)) for j in range(3)]
assert sp.simplify(M0s + lam*M1s + lam**2*M2s - M) == sp.zeros(4, 4)
fM012 = sp.lambdify([s, eta] + pnames, [M0s, M1s, M2s], "numpy")
Rext = sp.Matrix(rows_ext)
assert all(sp.Poly(e_, lam).degree() <= 1 for e_ in Rext if e_ != 0)
fB01 = sp.lambdify([s, eta] + pnames, [Rext.applyfunc(lambda e_: sp.expand(e_).coeff(lam, 0)),
                                        Rext.applyfunc(lambda e_: sp.expand(e_).coeff(lam, 1))], "numpy")
fRi = sp.lambdify([s, li, eta] + pnames, sp.Matrix(rows_int), "numpy")
def lop(sv, ev, par):
    thv = par[7]; nb = 3 if thv == 0 else 4; nd = nb - 1
    m0, m1, m2 = [np.array(m_, dtype=complex) for m_ in fM012(sv, ev, *par)]
    I4, Z4 = np.eye(4), np.zeros((4, 4))
    A_ = np.block([[Z4, I4], [-m0, -m1]]); Bm = np.block([[I4, Z4], [Z4, m2]])
    def stable(al, be):
        al, be = np.asarray(al), np.asarray(be)
        fin = np.abs(be) > 1e-12*np.maximum(np.abs(al), 1)
        return np.logical_and(fin, (al/np.where(fin, be, 1)).real < 0)
    try:
        AA, BB, al, be, Qz, Zz = ordqz(A_, Bm, sort=stable, output="complex")
    except ValueError:
        return None, -1, nd
    sdim = int(sum(1 for x_, y_ in zip(al, be) if stable(x_, y_)))
    if sdim != nd:
        return None, sdim, nd
    Zs = Zz[:, :sdim]
    b0, b1 = [np.array(m_, dtype=complex)[:nb] for m_ in fB01(sv, ev, *par)]
    cols = (np.hstack([b0, b1]) @ Zs)
    lin = np.sqrt(sv**2 + ev**2 + 0j)
    if lin.real < 0: lin = -lin
    ci = np.array(fRi(sv, lin, ev, *par), dtype=complex).ravel()[:nb]
    Bq = np.hstack([cols, ci[:, None]/max(np.linalg.norm(ci), 1e-300)])
    rs = np.linalg.norm(Bq, axis=1, keepdims=True); rs[rs == 0] = 1
    return abs(np.linalg.det(Bq/rs)), sdim, nd
RS3 = []
if not MUT:
    for ev_ in EGRID:
        for av, hl, gv, p0, a0v, q0, mlv in itertools.product(GRID["a"], GRID["Hl"], GRID["gam"], GRID["P0"], GRID["A0"],
                                                               GRID["Q0"], [0.0, 1.0]):
            for thv in (0, 1):
                par = [av, hl, 1.0, gv, p0, a0v, q0, thv, 1.0, 1.0, mlv, ev_]
                res = {}
                for etav in (100.0, 1000.0):
                    vals, bad = [], 0
                    for re_ in np.linspace(0.05, 1.0, 8):
                        for im_ in np.linspace(-1.5, 1.5, 13):
                            dd, nd_, need = lop((re_ + 1j*im_)*etav, etav, par)
                            if dd is None: bad += 1; continue
                            vals.append((dd, re_, im_))
                    if not vals:
                        res[etav] = dict(min=None, median=None, count_mismatch=bad); continue
                    vals.sort(); best = vals[0]
                    fobj = lambda z: (lop((z[0] + 1j*z[1])*etav, etav, par)[0] or 1e9) if (0.05 <= z[0] <= 1.0 and -1.5 <= z[1] <= 1.5) else 1e9
                    mm = minimize(fobj, [best[1], best[2]], method="Nelder-Mead", options=dict(xatol=1e-7, fatol=1e-14, maxiter=300))
                    med = float(np.median([v[0] for v in vals]))
                    res[etav] = dict(min=float(mm.fun), median=med, count_mismatch=bad)
                okv = [r_ for r_ in res.values() if r_["min"] is not None]
                zero = bool(okv) and all(r_["min"] < 1e-6*r_["median"] for r_ in okv)
                RS3.append(dict(e=ev_, a=av, Hl=hl, gamma=gv, P0=p0, A0=a0v, Q0=q0, mL=mlv, theta=thv, res=res, zero=zero,
                                all_mismatch=not okv))
    nz = [r_ for r_ in RS3 if r_["zero"]]
    allm = [r_ for r_ in RS3 if r_["all_mismatch"]]
    mism = sum(r_["res"][e_]["count_mismatch"] for r_ in RS3 for e_ in r_["res"])
    minrat = min(r_["res"][e_]["min"]/r_["res"][e_]["median"] for r_ in RS3 for e_ in r_["res"] if r_["res"][e_]["min"] is not None)
    worst = min(((r_["res"][e_]["min"]/r_["res"][e_]["median"], e_, r_) for r_ in RS3 for e_ in r_["res"]
                 if r_["res"][e_]["min"] is not None), key=lambda z: z[0])
    say("  thinnest margin at eta =", worst[1], {k_: worst[2][k_] for k_ in ("e", "a", "Hl", "gamma", "P0", "A0", "Q0", "mL", "theta")},
        "ratios at both eta:", {e_: worst[2]["res"][e_]["min"]/worst[2]["res"][e_]["median"] for e_ in worst[2]["res"]})
    KLrep = "HOLDS" if not nz and not allm else "FAILS" if nz else "NOT EVALUABLE"
    say(f"  states {len(RS3)}; with a zero: {len(nz)}; with every point a root-count mismatch: {len(allm)};"
        f" smallest min|Delta|/median {minrat:.3e}; mismatched points {mism}; KL {KLrep}")
else:
    KLrep = "NOT RUN (MUTATE)"
out["RS3"] = dict(rows=RS3, KL=KLrep)

say("== Rows")
# Row F
at = sp.Function("af")(tt)
tauF = sp.Function("tauF")(tt)
QF = sp.Function("QF")(tt)
AF = [-(sp.diff(sp.log(QF), xx_)) for xx_ in sp.symbols("X1 X2 X3")]   # spatial gradients of a function of t only
rowF = all(sp.simplify(v) == 0 for v in AF)
say("  Row F (FRW): A = -h.grad ln Q with Q = Q(t): spatial components", AF, "-> term vanishes:", rowF)
# Row L
def K0p(A):  # K = a0 = 1
    return A/(1 + A)
def muL(epsv, comp):
    xs_ = np.logspace(-3, 2, 200); outv = []; convex = True
    for A in xs_:
        if comp:
            # W_eps(p) = sup_A [p A - K0 + eps A^2/2]; first-order condition p = K0'(A) - eps A, unique if K0'' > eps
            Ag = np.logspace(-4, np.log10(101), 4000)      # |A| <= a0 u_max, u_max = 100 (frozen), edge 101
            fg = K0p(Ag) - epsv*Ag
            if np.any(np.diff(fg) <= 0):
                convex = False
            def Astar(p):
                return brentq(lambda z: K0p(z) - epsv*z - p, 1e-12, 101.0, xtol=1e-16, rtol=1e-15)
            fz = lambda z: K0p(z) - epsv*z
            try:
                pr = brentq(lambda p: Astar(p) - A, fz(A/2), fz(min(2*A, 101.0)), xtol=1e-17, rtol=1e-15)
            except Exception:
                convex = False; pr = np.nan
            outv.append(1 - (epsv*A + pr)/A)
        else:
            outv.append(1 - (epsv*A + K0p(A))/A)
    mu0 = xs_/(1 + xs_)
    rel = np.nanmax(np.abs(np.array(outv)/mu0 - 1))
    return float(rel), convex
epsL = 1/(2*(1 + 100)**2)
relL, convL = muL(epsL, COMP)
relL1, _ = muL(epsL, False)
relL2, convL2 = muL(4/(1 + 100)**2, True)
rowL = (relL <= 1e-8) and convL
biteL1 = relL1 >= 1e-3
biteL2 = (relL2 >= 1e-3) or (not convL2)
say(f"  Row L (static law): repair{'(compensated)' if COMP else '(UNCOMPENSATED)'} max rel change {relL:.3e}, convex {convL} -> {'PASS' if rowL else 'FAIL'};"
    f" mutant L1 (uncompensated) {relL1:.3e} -> {'BITES' if biteL1 else 'NO BITE'}; mutant L2 (eps beyond convexity)"
    f" {relL2:.3e}, convex {convL2} -> {'BITES' if biteL2 else 'NO BITE'}")
# Row S
kL = np.logspace(-3, 1, 400)
def rowS_rel(e):
    kap = kL**2/2       # gamma k^2/H at x = 0 (largest)
    chi_e = e + (1 - e)/(1 + kap*(1 - e)); chi0 = 1/(1 + kap)
    return float(np.max(np.abs(chi_e - chi0)/chi0))
eS = brentq(lambda lg: np.log10(rowS_rel(10**lg)) + 6, -14, -0.5)
eS = 10**eS
say(f"  Row S (gamma > 0 static response outside the screen): largest e = eps H with rel change <= 1e-6: e = {eS:.3e}"
    f" (check {rowS_rel(eS):.3e}); inside the screen s = 1: term off, unchanged")
# Row G
th0 = [r_ for r_ in RS1 if r_["theta"] == 0]
rowG = all(r_["cls"] == "BOUNDED" for r_ in th0) and (KLrep == "HOLDS")
say("  Row G (A4 theta = 0 states BOUNDED, KL holds):", rowG)
# physical growth bound beside, at Row-S e: sympy limit with a = mu_K^2/2, H = 1, gamma = L*^2/2, eps = e (K = 1, c = 1, Mpc)
lims1 = list(RS1obj[1])
lim1 = lims1[0] if lims1 else None
beside = {}
if lim1 is not None and not MUT:
    for fn, d in FOOT.items():
        for br, mu in d["mu"].items():
            Lsm = d["Ls"]*1e-6
            vals_ = [complex(sp.N(l_.subs({a: mu**2/2, Hl: 1.0, Ht: 1.0, gam: Lsm**2/2, Q0: 1 - 1e-5, K: 1.0, er: eS, sE: 1.0}))) for l_ in lims1]
            val = max(vals_, key=lambda z: z.real)
            rate = np.sqrt(abs(val.real))      # c per Mpc
            efold_yr = (Mpc/c_)/rate/3.156e7 if rate > 0 else np.inf
            beside[f"{fn}_{br}"] = dict(s2_sup=val.real, efold_yr=efold_yr)
            say(f"  beside: sup growth at e = {eS:.2e}, 1 - Q = 1e-5, {fn} {br}: s^2 -> {val.real:.3e} (c/Mpc)^2, e-fold {efold_yr:.3e} yr")
out["rows"] = dict(F=rowF, L=dict(rel=relL, convex=convL, PASS=rowL, L1=relL1, L1_bites=biteL1, L2=relL2, L2_convex=convL2,
                                  L2_bites=biteL2), S=dict(e_max=eS), G=rowG, beside=beside)
repair_found = RS1_bounded and (KLrep == "HOLDS") and ghost_ok and rowF and rowL and biteL1 and biteL2 and rowG
R_word = ("REPAIR TERM FOUND (new assumption: (1 - s)(eps/2) A.A with W compensated, 0 < e <= %.2e; rows F, L, S, G graded)" % eS
          if repair_found else "NO REPAIR IN CLASS J (failed: " + ", ".join(n_ for n_, v in
          [("R-S1", RS1_bounded), ("R-S3", KLrep == "HOLDS"), ("ghost", ghost_ok), ("Row F", rowF), ("Row L", rowL),
           ("L1 bite", biteL1), ("L2 bite", biteL2), ("Row G", rowG)] if not v) + ")")
say("R WORDS:", RF_word, "|", R_word)
out["R_word"] = R_word

h3 = ("H3 ILL-POSED without the repair (Q < 1, Pi > 0 stationary examples exist); WELL-POSED (scope) on B2's scope"
      if any("Pi > 0" in e_ for e_ in exist) else "H3 not changed by B")
if repair_found:
    h3 += "; with the repair (NEW ASSUMPTION) WELL-POSED (linear, frozen coefficients)"
say("H3 AFTER A5:", h3)
out["H3"] = h3
out["seconds"] = time.time() - T0
json.dump(out, open(f"hck1_a5{TAG}.json", "w"), indent=1, default=str)
open(f"hck1_a5{TAG}.out", "w").write("\n".join(LOG) + "\n")
say("done", round(time.time() - T0, 1), "s")
