#!/usr/bin/env python3
"""FMC4 numbers. POST HOC, information only.

Q4  eps window from the G-shift lines
Q1b linear FRW: the C1 clock's A / g_N and D_lin = A / A_stand at k = 0.03, 0.1, 0.3 h/Mpc, z = 1100 -> 0 (the D3 system)
Q5  |A|/a0 on the web and the growth change: (i) C1 at eps_max, (ii) the clock standing (law fully on)
Q6  a source moving at w through the C1 clock (D5): A / A_static at 1 AU, r_M(Sun), r_M(6e10 Msun)
D6  static spherical C1 solution at rest in the cosmic frame: the leaves' flow and the correction to the law
Q1c / Q2  spherical collapse with matter shells and leaf shells (section 4 of the criteria)
Twins: T1 (K(Q) with I0 = 0: no cuscuton term -> A stays 0) on the linear system; KA-lin (eps = 0 -> A = 0).
Usage: fmc4_numbers.py OUT.json [--quick]
"""
import json, sys, time, math
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

T0 = time.time()
QUICK = '--quick' in sys.argv
OUT = sys.argv[1]
res = {}
def say(*a):
    print(" ".join(str(x) for x in a), flush=True)

# ---------------------------------------------------------------- constants (SI) and background
c = 2.99792458e8; G = 6.67430e-11; Mpc = 3.0856775814913673e22; kpc = Mpc / 1e3; AU = 1.495978707e11
Msun = 1.98847e30; yr = 3.15576e7
h = 0.674; H0 = 100 * h * 1e3 / Mpc
Om, Orad = 0.315, 9.15e-5
OL = 1 - Om - Orad
X = 5.41
FOOT = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
aunit = c * H0                     # acceleration unit c H0
say(f"c H0 = {aunit:.4e} m/s^2; a0/(c H0): canonical {FOOT['canonical']/aunit:.5f}, alt {FOOT['alt']/aunit:.5f}")

def Hz(a):  # in H0 units
    return math.sqrt(Orad / a**4 + Om / a**3 + OL)
def Hdot_abs(a):  # |dH/dt| in H0^2 units
    return 0.5 * (4 * Orad / a**4 + 3 * Om / a**3)
def law_g(gN, a0):  # g^2/(a0+g) = gN
    return 0.5 * (gN + math.sqrt(gN * gN + 4 * a0 * gN))

# ---------------------------------------------------------------- Q4
line_primary = 0.067
eps_max = line_primary / (1 + line_primary)
eps_aek = 1 - 1 / (1 + 1 / 8)      # G_cos/G - 1 = eps/(1-eps) <= 1/8
eps_l171 = 0.06 / 1.06
res['Q4'] = dict(eps_max_STF1=eps_max, eps_max_AEK1_B3=eps_aek, eps_max_L171=eps_l171,
                 note='(rho_c + p_c) = eps/(1 - eps) (rho + p)_matter+radiation (D1); G_cos/G = 1/(1 - eps)')
say(f"Q4: eps_max = {eps_max:.4f} (STF1 0.067); AEK1 1/8 -> {eps_aek:.4f}; L171 6% -> {eps_l171:.4f}")
say(f"    cuscuton stiffness (rho+p)_c / (rho+p)_m = eps/(1-eps) <= {eps_max/(1-eps_max):.4f}")

# ---------------------------------------------------------------- linear spectrum (Eisenstein-Hu no-wiggle), sigma8 0.81
ob = 0.0224 / h**2; fb = ob / Om; om_h2 = Om * h * h; th = 2.7255 / 2.7
s_snd = 44.5 * math.log(9.83 / om_h2) / math.sqrt(1 + 10 * (ob * h * h)**0.75)
aG = 1 - 0.328 * math.log(431 * om_h2) * fb + 0.38 * math.log(22.3 * om_h2) * fb**2
def T_eh(k):  # k in h/Mpc
    kM = k * h
    Ge = Om * h * (aG + (1 - aG) / (1 + (0.43 * kM * s_snd)**4))
    q = k * th**2 / Ge
    L0 = math.log(2 * math.e + 1.8 * q); C0 = 14.2 + 731 / (1 + 62.5 * q)
    return L0 / (L0 + C0 * q * q)
ns = 0.965
def P_un(k):
    return k**ns * T_eh(k)**2
def W_th(x):
    return 3 * (math.sin(x) - x * math.cos(x)) / x**3
s8 = quad(lambda lk: math.exp(lk)**3 * P_un(math.exp(lk)) * W_th(8 * math.exp(lk))**2 / (2 * math.pi**2),
          math.log(1e-5), math.log(50), limit=400)[0]
Anorm = 0.81**2 / s8
def Delta(k):  # dimensionless amplitude per ln k at z = 0 (GR growth)
    return math.sqrt(Anorm * k**3 * P_un(k) / (2 * math.pi**2))
KUNIT = c / H0 / Mpc * h          # k[h/Mpc] -> k[H0/c]: multiply by (c/H0 in Mpc/h)
def kH(k):
    return k * (c / H0 / Mpc) / h

# ---------------------------------------------------------------- growth ODE (GR / force factor)
def growth(force, a_i=1 / 1101.0, a_f=1.0, n=400):
    """delta'' + (2 + dlnH/dlna) delta' = 1.5 Om a^-3 / H^2 * force(a, delta) * delta, in ln a"""
    def rhs(lna, y):
        a = math.exp(lna); Hh = Hz(a)
        dlnH = -0.5 * (4 * Orad / a**4 + 3 * Om / a**3) / Hh**2
        F = force(a, y[0])
        return [y[1], -(2 + dlnH) * y[1] + 1.5 * Om / a**3 / Hh**2 * F * y[0]]
    sol = solve_ivp(rhs, [math.log(a_i), math.log(a_f)], [a_i, a_i], rtol=1e-9, atol=1e-14,
                    dense_output=True, method='DOP853')
    return sol
gr = growth(lambda a, d: 1.0)
D_GR0 = gr.sol(0.0)[0]
def D_GR(a):
    return gr.sol(math.log(a))[0] / D_GR0          # normalised to 1 today

def gN_mode(k, a, D=None):   # single-mode Newtonian acceleration amplitude, units c H0
    d = Delta(k) * (D_GR(a) if D is None else D)
    return 1.5 * Om * d / (a * a * kH(k))
klist = [0.03, 0.1, 0.3]
lk_grid = np.linspace(math.log(1e-4), math.log(0.3), 300)
def gN_rms(a, Dfac=1.0):
    vals = np.array([(1.5 * Om * Delta(math.exp(l)) * D_GR(a) * Dfac / (a * a * kH(math.exp(l))))**2 for l in lk_grid])
    return math.sqrt(np.trapz(vals, lk_grid))

# ---------------------------------------------------------------- Q1b: the linear C1 clock about FRW (D3 system, chi = 1)
def clock_linear(k, eps, cusc=True, a_i=1 / 1101.0, Y_seed=0.0, matter_only=False):
    """state: delta, delta', pi, Y (H0 = c = K-normalised units: K rho = 1.5 Om (1-eps) a^-3, K M = eps |Hdot|).
    Phi_N = -K rho delta a^2 / k^2; pi-dot = Phi_N (Phi eq at chi = 1); Phi = Phi_N + K Y /(a k^2);
    dY/dt = a M [k^2 pi - a^2 (3 H Phi + 3 Hdot pi)]  (Psi-dot term dropped; bound printed)"""
    kk = kH(k)
    Or_, Om_, OL_ = (0.0, 1.0, 0.0) if matter_only else (Orad, Om, OL)
    Hz_ = lambda a: math.sqrt(Or_ / a**4 + Om_ / a**3 + OL_)
    Hd_ = lambda a: 0.5 * (4 * Or_ / a**4 + 3 * Om_ / a**3)
    def parts(a, y):
        d, dp, p_, Y = y
        Krho = 1.5 * Om_ * (1 - eps) / a**3
        PhiN = -Krho * d * a * a / kk**2
        Phi = PhiN + Y / (a * kk**2)
        return Krho, PhiN, Phi
    def rhs(lna, y):
        a = math.exp(lna); Hh = Hz_(a)
        Krho, PhiN, Phi = parts(a, y)
        dlnH = -0.5 * (4 * Or_ / a**4 + 3 * Om_ / a**3) / Hh**2
        d, dp, p_, Y = y
        dd = dp
        ddp = -(2 + dlnH) * dp - (kk / a)**2 * Phi / Hh**2
        dpi = PhiN / Hh
        KM = eps * Hd_(a) if cusc else 0.0
        dY = a * KM * (kk**2 * p_ - a * a * (3 * Hh * Phi - 3 * Hd_(a) * p_)) / Hh
        return [dd, ddp, dpi, dY]
    # initial: growing mode, pi = Phi_N t, Y = seed (fraction of the matter-era value eps a k^2 Phi_N)
    a = a_i
    t_i = quad(lambda aa: 1 / (aa * Hz_(aa)), 1e-12, a)[0]
    Krho = 1.5 * Om_ * (1 - eps) / a**3
    PhiN = -Krho * a * a * a / kk**2
    y0 = [a, a, PhiN * t_i, Y_seed * eps * a * kk**2 * PhiN]
    sol = solve_ivp(rhs, [math.log(a_i), 0.0], y0, rtol=1e-10, atol=1e-30, method='DOP853', dense_output=True)
    return sol, parts
res['Q1b'] = {}
zs = [1100, 100, 10, 1, 0]
for eps in [0.0, eps_max, 0.5, 0.9]:
    for k in klist:
        sol, parts = clock_linear(k, eps)
        row = {}
        for z in zs:
            a = 1 / (1 + z); y = sol.sol(math.log(a))
            Krho, PhiN, Phi = parts(a, y)
            ratio = (Phi - PhiN) / PhiN          # A / g_N  (A = grad(Phi - pi_t), pi_t = Phi_N)
            row[z] = ratio
        res['Q1b'][f"eps={eps:.4f},k={k}"] = row
        say(f"Q1b eps {eps:.4f} k {k}: A/g_N at z " + ", ".join(f"{z}: {row[z]:.5g}" for z in zs))
# second route: matter-era analytic A/g_N = eps (D3 integrated by hand: pi = Phi_N t, K M = eps 2/(3 t^2))
sol, parts = clock_linear(0.1, eps_max, a_i=1 / 1101.0, Y_seed=1.0)
a = 1 / 31.0; y = sol.sol(math.log(a)); _, PhiN, Phi = parts(a, y)
sr = (Phi - PhiN) / PhiN
# DEPARTURES D1: the analytic result holds in a pure matter era; compare there (unseeded, after the transient)
solm, partsm = clock_linear(0.1, eps_max, a_i=1e-4, Y_seed=0.0, matter_only=True)
ym = solm.sol(0.0); _, PhiNm, Phim = partsm(1.0, ym)
srm = (Phim - PhiNm) / PhiNm
res['second_route'] = dict(analytic_matter_era=eps_max, ode_seeded_z30_real_background=sr,
                           rel_diff_real_background=abs(sr / eps_max - 1),
                           ode_pure_matter_unseeded_a1e4_to_1=srm, rel_diff_pure_matter=abs(srm / eps_max - 1))
say(f"second route: analytic A/g_N = eps = {eps_max:.6f}; ODE real background (seeded) z = 30: {sr:.6f} "
    f"(rel {abs(sr/eps_max-1):.2e}); ODE pure matter era, unseeded, a 1e-4 -> 1: {srm:.6f} (rel {abs(srm/eps_max-1):.2e})")
# KA-lin and T1: eps = 0 / no cuscuton term -> A = 0
solk, partsk = clock_linear(0.1, eps_max, cusc=False)
y = solk.sol(0.0); _, PhiN, Phi = partsk(1.0, y)
res['KA_lin_T1'] = dict(A_over_gN_no_cuscuton=(Phi - PhiN) / PhiN)
say(f"KA-lin / T1 (no cuscuton term, zero start): A/g_N at z = 0 = {(Phi-PhiN)/PhiN:.3e}")
# Psi-dot term bound: 3 a^2 Phi-dot vs k^2 pi -> order (aH/k)^2
res['Psi_dot_bound'] = {str(k): (Hz(1.0) / kH(k))**2 for k in klist}
# D_lin = A / A_stand at z = 0, k = 0.1, per footing
res['D_lin'] = {}
for fn, a0 in FOOT.items():
    a0u = a0 / aunit
    for eps in [eps_max, 0.5, 0.9]:
        r = res['Q1b'][f"eps={eps:.4f},k=0.1"][0]
        gN = gN_mode(0.1, 1.0)
        D = abs(r) * gN / law_g(gN, a0u)
        res['D_lin'][f"{fn},eps={eps:.4f}"] = D
        say(f"D_lin [{fn}] eps {eps:.4f}: A/g_N {r:.4g}, g_N/a0 {gN/a0u:.4g}, D_lin = {D:.4g} (log10 {math.log10(D):+.2f})")

# ---------------------------------------------------------------- Q5: web
res['Q5'] = {}
for fn, a0 in FOOT.items():
    a0u = a0 / aunit
    rows = {}
    for z in [1100, 300, 100, 30, 10, 3, 1, 0]:
        a = 1 / (1 + z)
        rows[z] = dict(single={str(k): gN_mode(k, a) / a0u for k in klist}, rms=gN_rms(a) / a0u)
    # (i) C1 at eps_max: force factor 1 + A/g_N(a) (from Q1b at k = 0.1; scale-free in the sub-horizon limit)
    s_i, p_i = clock_linear(0.1, eps_max)
    def F_i(a, d):
        y = s_i.sol(math.log(a)); _, PhiN, Phi = p_i(a, y)
        return (1 - eps_max) * Phi / PhiN       # local matter density is (1 - eps) of the H-inferred one
    gi = growth(F_i)
    Dratio_i = gi.sol(0.0)[0] / D_GR0
    # (ii) law fully on: force factor nu(g_rms / a0), self-consistent amplitude
    def F_ii(a, d):
        Dfac = d / (gr.sol(math.log(a))[0])
        gN = gN_rms(a, Dfac) / a0u
        return law_g(gN, 1.0) / gN
    gii = growth(F_ii)
    Dratio_ii = gii.sol(0.0)[0] / D_GR0
    # A/a0 for (i): |A| = (A/g_N) g_N, single mode at k
    Ai = {}
    for z in [1100, 100, 10, 0]:
        a = 1 / (1 + z)
        Ai[z] = {str(k): abs(res['Q1b'][f"eps={eps_max:.4f},k={k}"][z]) * gN_mode(k, a) / a0u for k in klist}
    # (ii) |A| = g of the law at the mode's g_N
    Aii = {z: {str(k): law_g(gN_mode(k, 1 / (1 + z)), a0u) / a0u for k in klist} for z in [1100, 100, 10, 0]}
    res['Q5'][fn] = dict(gN_over_a0=rows, A_over_a0_C1=Ai, A_over_a0_standing=Aii,
                         D_ratio_C1_eps_max=Dratio_i, D_ratio_standing=Dratio_ii)
    say(f"Q5 [{fn}]: g_N,rms/a0 at z 1100 / 100 / 10 / 0: {rows[1100]['rms']:.3g} / {rows[100]['rms']:.3g} / "
        f"{rows[10]['rms']:.3g} / {rows[0]['rms']:.3g}; single k 0.03/0.1/0.3 at z 0: "
        + "/".join(f"{rows[0]['single'][str(k)]:.3g}" for k in klist))
    say(f"    (i) C1 eps_max: |A|/a0 at z 0 (k 0.03/0.1/0.3): " + "/".join(f"{Ai[0][str(k)]:.3g}" for k in klist)
        + f"; D/D_GR = {Dratio_i:.4f}")
    say(f"    (ii) standing clock, law on: |A|/a0 at z 0: " + "/".join(f"{Aii[0][str(k)]:.3g}" for k in klist)
        + f"; D/D_GR = {Dratio_ii:.4g}")

# ---------------------------------------------------------------- Q6: moving source (D5: A/A_static = 1/(1 - chi (w k)^2/((1-chi) K Mc)))
res['Q6'] = {}
KMc0 = eps_max * Hdot_abs(1.0) * H0**2          # s^-2
for fn, a0 in FOOT.items():
    rows = {}
    for w_kms in [370.0, 600.0]:
        w = w_kms * 1e3
        for label, M, r in [('1 AU', Msun, AU), ('r_M(Sun)', Msun, math.sqrt(G * Msun / a0)),
                            ('r_M(6e10)', 6e10 * Msun, math.sqrt(G * 6e10 * Msun / a0))]:
            gN = G * M / r**2; g = law_g(gN, a0); u = g / a0; chi = (a0 / (a0 + g))**2
            kk = 1 / r
            ratio = 1 / (1 - chi * (w * kk)**2 / ((1 - chi) * KMc0))
            rows[f"w={w_kms:.0f},{label}"] = dict(r_m=r, u=u, chi=chi, A_over_Astatic=ratio,
                                                 delta_Phi_over_PhiN=chi * abs(ratio) / (1 - chi))
    omc = math.sqrt(KMc0 * 3.0)    # chi = 1/4
    res['Q6'][fn] = dict(rows=rows, omega_c_galaxy_over_H0=omc / H0,
                         keep_speed_kms_at_rM6e10=omc * math.sqrt(G * 6e10 * Msun / a0) / 1e3)
    for kk_, v in rows.items():
        say(f"Q6 [{fn}] {kk_}: u = {v['u']:.3g}, chi = {v['chi']:.3g}, A/A_static = {v['A_over_Astatic']:.3g}")
    say(f"Q6 [{fn}]: omega_c (galaxy, chi 1/4) = {omc/H0:.3f} H0; speed below which a 6e10 Msun galaxy stands at r_M: "
        f"{res['Q6'][fn]['keep_speed_kms_at_rM6e10']:.3g} km/s")

# ---------------------------------------------------------------- D6: static C1 solution at rest in the cosmic frame
res['D6'] = {}
Mc_mass0 = eps_max * Hdot_abs(1.0) * H0**2 / (4 * math.pi * G)     # (rho+p)_c / c^2 today, kg/m^3
for fn, a0 in FOOT.items():
    rows = {}
    for Mb_sun in [1e9, 6e10]:
        Mb = Mb_sun * Msun; rM = math.sqrt(G * Mb / a0)
        for prof in ['point', 'hernquist']:
            for x in [1.0, 10.0]:
                r = x * rM
                Menc = Mb if prof == 'point' else Mb * r**2 / (r + rM)**2
                gN = G * Menc / r**2; g = law_g(gN, a0)
                Mph = r * r * (g - gN) / G
                rho_ph_avg = 3 * Mph / (4 * math.pi * r**3)
                f = Mc_mass0 / (Mc_mass0 + rho_ph_avg)
                v = H0 * r * f
                dA = v * v / r * 2       # v dv/dr with v ~ r f (f slowly varying): ~ 2 v^2 / r upper estimate... uses v^2/r x 2
                rows[f"Mb={Mb_sun:.0e},{prof},x={x}"] = dict(f=f, v_kms=v / 1e3, dA_over_g=dA / g)
        res['D6'][fn] = rows
    for kk_, v in rows.items():
        say(f"D6 [{fn}] {kk_}: leaf flow f = {v['f']:.3g}, v = {v['v_kms']:.3g} km/s, |dA|/g <= {v['dA_over_g']:.3g}")

# ---------------------------------------------------------------- Q1c / Q2: spherical collapse (kpc, Gyr, Msun)
Gk = 4.498502151469554e-06
H0g = H0 * 3.15576e16
rho_m0 = Om * 3 * H0g**2 / (8 * math.pi * Gk)          # Msun / kpc^3, comoving
def a_of_t_table():
    ts = []; As = np.logspace(math.log10(1 / 101.0), 0, 4000)
    t = quad(lambda aa: 1 / (aa * H0g * math.sqrt(Om / aa**3 + OL)), 1e-8, As[0])[0]
    ts.append(t)
    for i in range(1, len(As)):
        t += quad(lambda aa: 1 / (aa * H0g * math.sqrt(Om / aa**3 + OL)), As[i - 1], As[i])[0]
        ts.append(t)
    return np.array(ts), As
TT, AA = a_of_t_table()
def a_of_t(t):
    return np.interp(t, TT, AA)
def Hg(a):
    return H0g * math.sqrt(Om / a**3 + OL)
def Hdotg(a):
    return 1.5 * Om * H0g**2 / a**3

def collapse(Mb_sun, eps, a0_si, N=240, z_c=2.0, out_n=1500, t_stop=None):
    a0k = a0_si * (3.15576e16)**2 / kpc
    Mtot = (1 + X) * Mb_sun
    qs = (3 * Mtot / (4 * math.pi * rho_m0))**(1 / 3)
    qe = np.linspace(0, 3 * qs, N + 1); q = 0.5 * (qe[1:] + qe[:-1])
    m = rho_m0 * 4 * math.pi / 3 * (qe[1:]**3 - qe[:-1]**3)
    a_i = 1 / 101.0
    # linear growth (matter era) delta ~ a; centre reaches 1.686 at z_c
    dc = 1.686 * a_i * (1 + z_c) / 1.0
    delta = dc * np.exp(-(q / qs)**2)
    Dmean = np.cumsum(delta * m) / np.cumsum(m)
    r0 = a_i * q * (1 - Dmean / 3)
    Hi = Hg(a_i)
    v0 = Hi * r0 - Hi * a_i * q * Dmean / 3
    soft = 0.01 * qs * 0.1
    t_i = np.interp(a_i, AA, TT)
    t_f = TT[-1] if t_stop is None else t_stop
    def rhs(t, y):
        rm, vm, rl, vl, Mph = y[:N], y[N:2*N], y[2*N:3*N], y[3*N:4*N], y[4*N:]
        a = a_of_t(t)
        order = np.argsort(rm); Menc = np.empty(N)
        cs = np.cumsum(m[order]) - 0.5 * m[order]; Menc[order] = cs
        lo = np.argsort(rl); rls = rl[lo]; Mps = np.maximum.accumulate(Mph[lo])
        def Mph_in(r):
            return np.interp(r, rls, Mps, left=0.0)
        def gNm(r, Me):
            return Gk * Me * r / (r * r + soft * soft)**1.5
        def Menc_at(r):
            # the same half-own-mass convention as the matter shells, so that eps = 0 leaves = matter shells exactly
            return np.interp(r, rm[order], cs, left=0.0)
        pm = Gk * Mph_in(rm) / (rm * rm + soft * soft)
        pl = Gk * Mph_in(rl) / (rl * rl + soft * soft)
        accm = -gNm(rm, Menc) + OL * H0g**2 * rm - pm
        pl_c = np.minimum(pl, 0.999 * a0k)
        Al = a0k * pl_c / (a0k - pl_c)
        accl = -gNm(rl, Menc_at(rl)) + OL * H0g**2 * rl - pl + Al
        Mc = eps * Hdotg(a) / (4 * math.pi * Gk)
        V = 4 * math.pi / 3 * rl**3; Vd = 4 * math.pi * rl * rl * vl
        dM = Mc * (3 * Hg(a) * V - Vd)
        return np.concatenate([vm, accm, vl, Al * 0 + accl, dM])
    y0 = np.concatenate([r0, v0, r0.copy(), v0.copy(), np.zeros(N)])
    ts = np.linspace(t_i, t_f, out_n)
    sol = solve_ivp(rhs, [t_i, t_f], y0, t_eval=ts, rtol=1e-7, atol=1e-6, method='DOP853', max_step=(t_f - t_i) / 2000)
    Y = sol.y
    rm, rl, Mph = Y[:N], Y[2*N:3*N], Y[4*N:]
    inner = q < 2 * qs
    def first_cross(R):
        bad = np.any(np.diff(R[inner], axis=0) < 0, axis=0)
        idx = np.argmax(bad) if bad.any() else None
        return (sol.t[idx] if idx is not None else None), idx
    t_sc, i_sc = first_cross(rm)
    t_fold, i_fold = first_cross(rl)
    rM = math.sqrt(Gk * Mb_sun / a0k); R = 10 * rM
    gN = Gk * Mb_sun / R**2; g = 0.5 * (gN + math.sqrt(gN * gN + 4 * a0k * gN))
    Mdem = R * R * (g - gN) / Gk
    def deliv(i):
        rli, Mi = rl[:, i], Mph[:, i]
        sel = rli < R
        return float(Mi[sel].max()) if sel.any() else 0.0
    i_eval = i_fold if i_fold is not None else len(sol.t) - 1
    D_at_fold = deliv(i_eval) / Mdem
    D_end = deliv(len(sol.t) - 1) / Mdem
    return dict(qs_kpc=qs, t_sc_Gyr=t_sc, t_fold_Gyr=t_fold,
                fold_over_sc=(t_fold / t_sc) if (t_fold and t_sc) else None,
                z_sc=(1 / float(a_of_t(t_sc)) - 1) if t_sc else None,
                D_gal_at_fold=D_at_fold, D_gal_end=D_end, M_demand=Mdem, nfev=int(sol.nfev), status=int(sol.status))
res['Q1c_Q2'] = {}
bins = [9.0, 10.0, 10.5, 11.0, 11.5] if not QUICK else [10.5]
for fn, a0 in FOOT.items():
    for lm in bins:
        for eps in ([0.0, eps_max, 0.5] if fn == 'canonical' else [eps_max]):
            t1 = time.time()
            r = collapse(10**lm, eps, a0, N=160 if QUICK else 240, out_n=800 if QUICK else 1500)
            res['Q1c_Q2'][f"{fn},logMb={lm},eps={eps:.4f}"] = r
            say(f"collapse [{fn}] logMb {lm} eps {eps:.4f}: t_sc {r['t_sc_Gyr']}, t_fold {r['t_fold_Gyr']}, "
                f"fold/sc {r['fold_over_sc']}, z_sc {r['z_sc']}, D_gal(fold) {r['D_gal_at_fold']:.3g}, "
                f"D_gal(end) {r['D_gal_end']:.3g} ({time.time()-t1:.0f} s)")
res['runtime_s'] = round(time.time() - T0, 1)
with open(OUT, 'w') as fh:
    json.dump(res, fh, indent=1, default=str)
say("runtime", res['runtime_s'], "s")
