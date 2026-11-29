"""CKC1: a covariant carrier of the crossing count (H10 door). Scratch lane, untracked.

Run:  OMP_NUM_THREADS=1 nice -n 19 python3 -I -B ckc1.py            -> ckc1.out / ckc1.json
      OMP_NUM_THREADS=1 nice -n 19 python3 -I -B ckc1.py --mutate   -> ckc1_MUTATE.out / ckc1_MUTATE.json
Cold dark energy is a gravitating field component, never a particle. Footings never pooled.
Adopts nothing. kappa = 1/2 FITTED; not theory closed.
"""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.integrate import quad

T0 = time.time()
MUTATE = '--mutate' in sys.argv
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
LINES = []


def out(s=''):
    LINES.append(s)
    print(s, flush=True)


G = 6.67430e-11
MSUN = 1.98847e30
KPC = 3.0856775814913673e19
MPC = 1e3 * KPC
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
FOOT = ['canonical', 'alt']
KIDS = ['9.4', '10.45', '10.7', '10.9']
CEIL = {'canonical': 1.00, 'alt': 0.765}
MU_BBN, MU_3400 = 8.89e6, 198.0
T2_LINE = 10 ** 0.054 - 1
KCOEF = (G if MUTATE else 4 * math.pi * G)  # M1: drop 4 pi (must break KA1)
MU_IN = {f: (MU_BBN if MUTATE else CEIL[f]) for f in FOOT}  # M2: no switch
res = {'lane': 'CKC1', 'mutate': MUTATE, 'note': 'Adopts nothing. kappa = 1/2 FITTED; not theory closed.'}
out('CKC1 count-key carrier. Adopts nothing. kappa = 1/2 FITTED; not theory closed.' + ('  [MUTATE M1+M2+M3]' if MUTATE else ''))

CPF1 = json.loads((REPO / 'closure_2026_11_21/CPF1_clock_past_the_fold/cpf1_screen.json').read_text())['b2']

# ---------------------------------------------------------------- sympy lemmas
out('')
out('== sympy lemmas')
sym = {}
n, s, K, mu_o, mu_i = sp.symbols('n s K mu_out mu_in', positive=True)
mu = sp.Function('mu')
uK = K * n / (2 * mu(s) ** 2)
TK = sp.diff(uK, s)
pK = sp.simplify(n ** 2 * sp.diff(uK, n))
sym['U1_T_K'] = str(sp.simplify(TK))
sym['U1_p_K_minus_epsK'] = str(sp.simplify(pK - n * uK))
# path independence: integral of T_K over any path from s0 to s1 equals the end-state difference
s0, s1 = sp.symbols('s0 s1')
cost = sp.integrate(TK, (s, s0, s1))
sym['U1_cost_minus_statefn'] = str(sp.simplify(cost - (uK.subs(s, s1) - uK.subs(s, s0))))
# explicit steep example: mu(s) = mu_o * exp(-a s), any a: cost depends only on end values
a = sp.symbols('a', positive=True)
ex = K * n / (2 * (mu_o * sp.exp(-a * s)) ** 2)
ex_cost = sp.integrate(sp.diff(ex, s), (s, 0, s1))
sym['U1_example_residual'] = str(sp.simplify(ex_cost - (ex.subs(s, s1) - ex.subs(s, 0))))
out(f"U1: T_K = {sym['U1_T_K']}; p_K - n u_K = {sym['U1_p_K_minus_epsK']}; cost - state fn = "
    f"{sym['U1_cost_minus_statefn']}; steep example residual = {sym['U1_example_residual']}")

# A1 Rankine-Hugoniot, shock frame, general EOS (no EOS used)
r1, r2, w1, w2, p1, p2, e1, e2, u = sp.symbols('rho1 rho2 w1 w2 p1 p2 e1 e2 u', real=True)
p1v = r1 * u ** 2 if MUTATE else 0  # M3: upstream pressure kept
e1v = 0
j = r1 * w1
sol = sp.solve([sp.Eq(r1 * w1, r2 * w2), sp.Eq(p1v + j * w1, p2 + j * w2),
                sp.Eq(e1v + p1v / r1 + w1 ** 2 / 2, e2 + p2 / r2 + w2 ** 2 / 2), sp.Eq(w1 - w2, u)],
               [w1, w2, p2, e2], dict=True)
sol = [x for x in sol if x[w2] != 0][0]
e2s = sp.simplify(sol[e2])
ratio = sp.simplify(sol[p2] / (r2 * sol[e2]))
rr = sp.symbols('r', positive=True)
sym['A1_e2_minus_u2half'] = str(sp.simplify(e2s - u ** 2 / 2))
sym['A1_Gamma_minus_2_over_rminus1'] = str(sp.simplify(ratio.subs(r2, rr * r1) - 2 / (rr - 1)))
A1_ok = (sym['A1_e2_minus_u2half'] == '0' and sym['A1_Gamma_minus_2_over_rminus1'] == '0')
out(f"A1 RH (cold upstream, any EOS): e2 - u^2/2 = {sym['A1_e2_minus_u2half']}; "
    f"p2/(rho2 e2) - 2/(r-1) = {sym['A1_Gamma_minus_2_over_rminus1']}  -> {'HOLDS' if A1_ok else 'FAILS'}")

# barotropic stiff clock enthalpy: p = 2 pi G rho^2 / mu^2 -> w = int dp/rho = 4 pi G rho / mu^2 = h
rho, Gs, m = sp.symbols('rho G mu', positive=True)
pb = 2 * sp.pi * Gs * rho ** 2 / m ** 2
wb = sp.integrate(sp.diff(pb, rho) / rho, (rho, 0, rho))
sym['C3_enthalpy_minus_h'] = str(sp.simplify(wb - 4 * sp.pi * Gs * rho / m ** 2))
out(f"C3 barotropic enthalpy - 4 pi G rho/mu^2 = {sym['C3_enthalpy_minus_h']}")

# analytic offset integral for the law's field
r, A, B = sp.symbols('r A B', positive=True)
anti = -sp.sqrt(A ** 2 + B * r ** 2) / r + sp.sqrt(B) * sp.asinh(sp.sqrt(B) * r / A)
sym['h_antiderivative_residual'] = str(sp.simplify(sp.diff(anti, r) - sp.sqrt(A ** 2 + B * r ** 2) / r ** 2))
out(f"antiderivative check (law field): {sym['h_antiderivative_residual']}")

# B1 Zel'dovich map
q, D, Dd = sp.symbols('q D Ddot', real=True)
xmap = q + D * (-sp.sin(q))
Jq = sp.diff(xmap, q)
dvdx = sp.diff(Dd * (-sp.sin(q)), q) / Jq
sym['B1_J'] = str(Jq)
sym['B1_dvdx_at_q0'] = str(sp.simplify(dvdx.subs(q, 0)))
lim = sp.limit(dvdx.subs({q: 0, Dd: 1}), D, 1, '-')
sym['B1_limit_D_to_1'] = str(lim)
out(f"B1: J = {sym['B1_J']}; dv/dx at q=0 = {sym['B1_dvdx_at_q0']}; limit D->1- (Ddot=1) = {sym['B1_limit_D_to_1']}")


def preimages(Dv, xs):
    qs = np.linspace(-math.pi, math.pi, 200001)
    xq = qs - Dv * np.sin(qs)
    cnt = []
    for x0 in xs:
        sgn = np.sign(xq - x0)
        cnt.append(int(np.sum(sgn[:-1] * sgn[1:] < 0)))
    return cnt


xs = np.linspace(-0.3, 0.3, 61)
pre = {str(Dv): (min(preimages(Dv, xs)), max(preimages(Dv, xs))) for Dv in [0.5, 0.9, 0.999, 1.2, 1.5]}
morse = {str(Dv): bool(np.all(1 - Dv * np.cos(np.linspace(-math.pi, math.pi, 10001)) > 0)) for Dv in [0.5, 0.9, 0.999]}
sym['B1_preimages_min_max'] = pre
sym['B1_J_positive_(Morse_index_0)'] = morse
B1_ok = all(pre[k] == (1, 1) for k in ['0.5', '0.9', '0.999']) and pre['1.2'][1] == 3 and pre['1.5'][1] == 3 \
    and all(morse.values()) and lim == -sp.oo
out(f"B1 preimage count (min,max) over |x|<=0.3: {pre}; J>0 everywhere for D<1: {morse} -> {'HOLDS' if B1_ok else 'FAILS'}")
# B2 labels: dphi/dx = 1/J
phi_x = 1 / Jq
sym['B2_dphidx_at_q0'] = str(phi_x.subs(q, 0))
B2_ok = sp.limit(phi_x.subs(q, 0), D, 1, '-') == sp.oo
out(f"B2: dphi/dx = 1/J = {sym['B2_dphidx_at_q0']} at q=0 -> +oo as D->1-: {B2_ok}; for D>1 phi is 3-valued (B1)")

# C1 algebraic two-branch free function
ph, y = sp.symbols('phi y', real=True)
F = ph ** 4 / 4 - ph ** 2 / 2 - y * ph
dF = sp.diff(F, ph)
ys = sp.solve([dF, sp.diff(dF, ph)], [ph, y], dict=True)
ysp = [x for x in ys if x[y] > 0][0]
phi_d = ysp[ph]
y_s = ysp[y]
other = [rt for rt in sp.solve(dF.subs(y, y_s), ph) if sp.simplify(rt - phi_d) != 0][0]
dFj = sp.nsimplify(sp.simplify(F.subs({y: y_s, ph: other}) - F.subs({y: y_s, ph: phi_d})))
sym['C1_spinodal_y'] = str(y_s)
sym['C1_double_root'] = str(phi_d)
sym['C1_landing_root'] = str(other)
sym['C1_DeltaF_at_spinodal'] = str(dFj)
sym['C1_EL_has_time_derivative'] = False  # dF/dphi = 0 is algebraic: no d/dt of phi appears
C1_ok = (sp.simplify(y_s - 2 / (3 * sp.sqrt(3))) == 0) and (dFj != 0)
out(f"C1: spinodal y_s = {y_s} (= 2/(3 sqrt3)); double root {phi_d}, lands on {other}; Delta F = {dFj} "
    f"({float(dFj):.4f}) != 0; EL algebraic -> root switch at any t is a solution -> {'HOLDS' if C1_ok else 'FAILS'}")
res['sympy'] = sym

# ---------------------------------------------------------------- per-cell numbers (SI, own code)
out('')
out('== U1 per cell (SI, own code). Units: v_f^2 = sqrt(G M_b a0)')


def gfun(r_m, Mb, a0):
    gN = G * Mb / r_m ** 2
    return 0.5 * (gN + math.sqrt(gN ** 2 + 4 * gN * a0))


def h_off(r_m, Mb, a0, Rref=MPC):  # int_r^Rref g dr, analytic
    Ab, Bb = G * Mb, 4 * G * Mb * a0

    def F_(x):
        return 0.5 * (-G * Mb / x) + 0.5 * (-math.sqrt(Ab ** 2 + Bb * x ** 2) / x + math.sqrt(Bb) * math.asinh(math.sqrt(Bb) * x / Ab))
    return F_(Rref) - F_(r_m) if r_m < Rref else 0.0


def Xlaw(x):
    return (math.sqrt(1 + 4 * x * x) - 1) / 2


def cells():
    for f in FOOT:
        for mlog in KIDS:
            for kk in [2, 3]:
                yield f, mlog, kk


ka1, ka2, u1 = [], [], {}
for f, mlog, kk in cells():
    a0 = A0[f]
    Mb = 10 ** float(mlog) * MSUN
    rM = math.sqrt(G * Mb / a0)
    vf2 = math.sqrt(G * Mb * a0)
    rec = CPF1[f][f'{mlog}|{kk}']
    Rk = rec['R_k'] * KPC
    C = Xlaw(Rk / rM)
    ka2.append(abs(C / rec['C_law'] - 1))
    # KA1: dust held statically with offset h (zero at 1 Mpc): M_d = (mu^2 / (KCOEF/(4 pi))) int r^2 h dr
    I = quad(lambda rr: rr ** 2 * h_off(rr, Mb, a0), 1e-3 * KPC, Rk, limit=400)[0]
    unit = (1.0 / MPC) ** 2 * (4 * math.pi / KCOEF) * I / Mb  # per (mu = 1 per Mpc)^2
    mu_star = math.sqrt(C / unit)
    frac_k = unit * CEIL[f] ** 2 / C
    ka1 += [abs(mu_star / rec['mu_star'] - 1), abs(frac_k / rec['held_frac_kids'] - 1)]
    # U1-PAY
    x = Rk / rM
    rho_law = Mb * (2 * x / math.sqrt(1 + 4 * x * x)) / rM / (4 * math.pi * Rk ** 2)
    mu_si = MU_IN[f] / MPC
    h_in = KCOEF * rho_law / mu_si ** 2
    c_in = h_in / 2
    KEmax = G * 60.5 * Mb / Rk
    # U1-TOL: pressure share of a mismatch delta = 1 at R_k (central difference)

    def p_of(rr):
        xx = rr / rM
        rl = Mb * (2 * xx / math.sqrt(1 + 4 * xx * xx)) / rM / (4 * math.pi * rr ** 2)
        return rl * (KCOEF * rl / mu_si ** 2) / 2
    dr = 1e-4 * Rk
    dpdr = (p_of(Rk + dr) - p_of(Rk - dr)) / (2 * dr)
    share1 = abs(dpdr) / (rho_law * gfun(Rk, Mb, a0))
    d_T2 = math.sqrt(T2_LINE / share1)
    d_pay = math.sqrt(KEmax / c_in)
    u1[f'{f}|{mlog}|{kk}'] = dict(R_k_kpc=rec['R_k'], C_law=C, vf_kms=math.sqrt(vf2) / 1e3,
                                  c_in_vf2=c_in / vf2, KEmax_vf2=KEmax / vf2, cost_over_KE=c_in / KEmax,
                                  payable=c_in <= KEmax, share_delta1=share1, delta_T2=d_T2, delta_pay=d_pay,
                                  c_in_kms2=c_in / 1e6)
    out(f"[{f}] {mlog} k{kk}: R_k {rec['R_k']:.1f} kpc, v_f {math.sqrt(vf2)/1e3:.1f} km/s, c_in {c_in/vf2:.4g} v_f^2 "
        f"({math.sqrt(c_in)/1e3:.0f} km/s)^2, KE_max {KEmax/vf2:.3f} v_f^2, cost/KE {c_in/KEmax:.4g} -> "
        f"{'PAYABLE' if c_in <= KEmax else 'NOT PAYABLE'}; delta_pay {d_pay:.4f}, delta_T2 {d_T2:.4f}; "
        f"CPF1 held_frac_kids {rec['held_frac_kids']:.4f}")
res['U1'] = u1
KA = {}
KA['KA1_maxrel'] = max(ka1)
KA['KA1'] = max(ka1) <= 1e-3
KA['KA2_maxrel'] = max(ka2)
KA['KA2'] = max(ka2) <= 1e-6
KA['KA3_X60'] = Xlaw(60.0)
KA['KA3'] = abs(Xlaw(60.0) - 59.5021) <= 1e-4
KA['KA4'] = [(2 / 3) * 0.39 / 0.5, (2 / 3) * 0.56 / 0.5]
KA['KA4_ok'] = abs(KA['KA4'][0] - 0.52) <= 0.01 and abs(KA['KA4'][1] - 0.74) <= 0.01
vfk = {f: [(G * 10 ** mm * MSUN * A0[f]) ** 0.25 / 1e3 for mm in [9.4, 10.45, 11.5]] for f in FOOT}
recv = {'canonical': [75, 137, 250], 'alt': [78, 143, 262]}
KA['KA5_vf_kms'] = vfk
KA['KA5'] = all(abs(vfk[f][i] - recv[f][i]) <= 1.0 for f in FOOT for i in range(3))
out('')
out(f"KA1 CPF1 b2 mu_star / held_frac_kids: max rel {KA['KA1_maxrel']:.2e} -> {'PASS' if KA['KA1'] else 'FAIL'}")
out(f"KA2 C_law(R_k): max rel {KA['KA2_maxrel']:.2e} -> {'PASS' if KA['KA2'] else 'FAIL'}")
out(f"KA3 X(60) = {KA['KA3_X60']:.4f} -> {'PASS' if KA['KA3'] else 'FAIL'}")
out(f"KA4 SHK1 proxy (gamma-1) e_res/(v_f^2/2) = {KA['KA4'][0]:.3f} / {KA['KA4'][1]:.3f} (record 0.52 / 0.74) -> "
    f"{'PASS' if KA['KA4_ok'] else 'FAIL'}")
out(f"KA5 v_f km/s canonical {[round(v, 1) for v in vfk['canonical']]} alt {[round(v, 1) for v in vfk['alt']]} -> "
    f"{'PASS' if KA['KA5'] else 'FAIL'}")
res['known_answers'] = KA
ka_all = KA['KA1'] and KA['KA2'] and KA['KA3'] and KA['KA4_ok'] and KA['KA5']

# ---------------------------------------------------------------- A3: heat left after S2 by rule
out('')
out('== A3 heat left with S2 imposed (SHK1 e_res 0.39 / 0.56 v_f^2)')
A3 = {}
for er in [0.39, 0.56]:
    Gmax = T2_LINE * 0.5 / er
    rmin = 1 + 2 / Gmax
    A3[str(er)] = dict(Gamma_max=Gmax, r_min=rmin, phi_at_gamma53=(2 / 3) * er / 0.5)
    out(f"e_res {er}: Gamma_max {Gmax:.4f}, r_min = 1 + 2/Gamma_max = {rmin:.2f} (line 4); share at gamma 5/3 "
        f"{(2/3)*er/0.5:.3f} (line {T2_LINE:.3f})")
res['A3'] = A3

# ---------------------------------------------------------------- C3 spike trigger ordering
out('')
out('== C3 spike-triggered hysteresis on own density')
rho_c0 = 5.41 * 0.0224 * 1.8785e-26
zB = 4.26e8
rho_BBN = rho_c0 * (1 + zB) ** 3
rho_3400 = rho_c0 * 3401 ** 3
KEs = 0.5 * (1.0e6) ** 2
mu_req = math.sqrt(4 * math.pi * G * rho_BBN / KEs) * MPC
mu_req3400 = math.sqrt(4 * math.pi * G * rho_3400 / KEs) * MPC
rho_max_bbn = (MU_BBN / MPC) ** 2 * KEs / (4 * math.pi * G)
C3 = dict(rho_c0=rho_c0, rho_bg_BBN=rho_BBN, rho_bg_3400=rho_3400, rho_max_at_8p89e6=rho_max_bbn,
          gap_dex_at_8p89e6=math.log10(rho_BBN / rho_max_bbn), mu_req_BBN_perMpc=mu_req,
          mu_req_3400_perMpc=mu_req3400, C3_pass=mu_req <= MU_BBN)
out(f"rho_bg: today {rho_c0:.3e}, z 3400 {rho_3400:.3e}, BBN (z {zB:.3g}) {rho_BBN:.3e} kg/m^3")
out(f"spike bound at mu_out 8.89e6/Mpc, KE (1000 km/s)^2/2: rho_max {rho_max_bbn:.3e} kg/m^3, "
    f"short of rho_bg(BBN) by {C3['gap_dex_at_8p89e6']:.2f} dex")
out(f"mu_req (spike reaches rho_bg(BBN)) = {mu_req:.3e} per Mpc (x{mu_req/MU_BBN:.3g} the BBN line); "
    f"to reach rho_bg(z 3400) only: {mu_req3400:.3e}  -> C3 {'PASS' if C3['C3_pass'] else 'FAIL'}")
res['C3'] = C3

# ---------------------------------------------------------------- G-micro (reported, PROVISIONAL inputs)
out('')
out('== G-micro (reported, PROVISIONAL): PS collapsed fraction above the stiff Jeans mass')
h = 0.674
Om = 0.0224 * 6.41 / h ** 2
OL = 1 - Om
As, ns, kp = 2.1e-9, 0.965, 0.05
H0 = h / 2997.92458  # 1/Mpc


def T_bbks(k):
    qq = k / (Om * h * h)
    return np.log(1 + 2.34 * qq) / (2.34 * qq) * (1 + 3.89 * qq + (16.1 * qq) ** 2 + (5.46 * qq) ** 3 + (6.71 * qq) ** 4) ** -0.25


def gfac(z):
    a_ = 1 / (1 + z)
    Omz = Om / (Om + OL * a_ ** 3)
    OLz = 1 - Omz
    return 2.5 * Omz / (Omz ** (4 / 7) - OLz + (1 + Omz / 2) * (1 + OLz / 70))


def Dz(z):
    return gfac(z) / (1 + z)


kk_ = np.logspace(-5, 11, 40000)
D2 = (4 / 25) * As * (kk_ / kp) ** (ns - 1) * (kk_ / H0) ** 4 * T_bbks(kk_) ** 2 / Om ** 2


def sigma(R, z):
    xk = kk_ * R
    W = 3 * (np.sin(xk) - xk * np.cos(xk)) / xk ** 3
    W = np.where(xk < 1e-3, 1 - xk ** 2 / 10, W)
    W = np.where(xk > 1e4, 0.0, W)
    return math.sqrt(np.trapz(D2 * W ** 2, np.log(kk_))) * Dz(z)


s8 = sigma(8 / h, 0)
rho_m0 = Om * 2.775e11 * h * h  # Msun / Mpc^3
GM = {}
for muo in [MU_3400, MU_BBN]:
    for z in [20, 6]:
        lam = 2 * math.pi / muo * (1 + z)  # comoving Mpc
        R = lam / 2
        MJ = 4 / 3 * math.pi * rho_m0 * R ** 3
        sg = sigma(R, z)
        fc = math.erfc(1.686 / (math.sqrt(2) * sg))
        GM[f'{muo:g}|{z}'] = dict(M_J_Msun=MJ, sigma=sg, f_coll=fc)
        out(f"mu_out {muo:g}/Mpc, z {z}: M_J {MJ:.3g} Msun, sigma {sg:.3f}, f_coll(PS) {fc:.3f} (reference line 0.01)")
out(f"sanity sigma8 (BBKS, no baryon wiggles) = {s8:.3f}")
res['G_micro'] = dict(rows=GM, sigma8=s8, Omega_m=Om, provisional=True)

# ---------------------------------------------------------------- words
out('')
out('== words')
words = {}
for f in FOOT:
    pay_any = any(u1[k]['payable'] for k in u1 if k.startswith(f))
    tol_ok = any(u1[k]['delta_T2'] >= 0.205 for k in u1 if k.startswith(f))
    r_ok = all(A3[e]['r_min'] <= 4 for e in A3)
    A4_holds = True  # written lemma (RESULT.md section 3): shock-or-cross dichotomy
    if not (ka_all and A1_ok):
        wa = 'NOT EVALUABLE'
    elif A1_ok and (pay_any or tol_ok) and r_ok and not A4_holds:
        wa = 'CARRIER CONSTRUCTED (CANDIDATE)'
    else:
        wa = 'NO CARRIER IN THE CLASS'
    wb = 'NO CARRIER IN THE CLASS' if (B1_ok and B2_ok) else 'NOT EVALUABLE'
    C2_holds = True  # one bit stores one bit
    if not C1_ok:
        wc = 'NOT EVALUABLE'
    elif (C1_ok or C2_holds) and not pay_any:
        wc = 'NO CARRIER IN THE CLASS'
    else:
        wc = 'NOT EVALUABLE'
    if not ka_all:
        wl = 'NOT EVALUABLE'
    elif 'CANDIDATE' in (wa + wb + wc):
        wl = 'CARRIER CONSTRUCTED (CANDIDATE)'
    elif all(w == 'NO CARRIER IN THE CLASS' for w in (wa, wb, wc)):
        wl = 'NO CARRIER IN THE CLASS'
    else:
        wl = 'NOT EVALUABLE'
    words[f] = dict(a=wa, b=wb, c=wc, lane=wl, pay_any=pay_any, tol_ok=tol_ok, r_ok=r_ok)
    out(f"[{f}] (a) {wa} | (b) {wb} | (c) {wc} | lane {wl}  (U1 payable in any cell: {pay_any}; "
        f"delta_T2 >= 0.205 in any cell: {tol_ok}; r_min <= 4: {r_ok})")
res['words'] = words
if MUTATE:
    bites = dict(M1_KA1_fails=not KA['KA1'], M2_all_payable=all(u1[k]['payable'] for k in u1),
                 M3_A1_fails=not A1_ok)
    res['mutate_bites'] = bites
    out(f"MUTATE: M1 (KA1 fails) {bites['M1_KA1_fails']}; M2 (every cell payable) {bites['M2_all_payable']}; "
        f"M3 (A1 identity fails) {bites['M3_A1_fails']}")
res['runtime_s'] = time.time() - T0
out(f"runtime {res['runtime_s']:.1f} s")
stem = 'ckc1_MUTATE' if MUTATE else 'ckc1'
(HERE / f'{stem}.json').write_text(json.dumps(res, indent=1, default=str))
(HERE / f'{stem}.out').write_text('\n'.join(LINES) + '\n')
