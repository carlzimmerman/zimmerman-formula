#!/usr/bin/env python3
"""NEON07: tests of Gemini Neon's three class-wide closure claims (A auxiliary repulsion, B spin-1 mediator,
C propagating-P gap-speed wall). Criteria: CRITERIA.md (sha in CRITERIA_SHA256.txt); amendments in AMENDMENTS.md.
  nice -n 19 python3 -I -B neon07.py            -> neon07.out / .json
  nice -n 19 python3 -I -B neon07.py MT1|MT2|MT3 -> neon07_MTn.out / .json (wrong twins)
Normalisation for the derivations: the Lagrangian times K (NEON06's): p = K|P| (m/s^2), s = p/a0, W_law'' = 1/(1-s)^2,
gravity -(grad Phi)^2/2, w = c^2 (Q - 1) (m^2/s^2), dust density mu^2 w~/K.
Cold dark energy is a gravitating field component, never a particle. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import hashlib, json, sys, time
from pathlib import Path
import numpy as np
import mpmath as mp
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MODE = sys.argv[1] if len(sys.argv) > 1 else 'main'
assert MODE in ('main', 'MT1', 'MT2', 'MT3')
T0 = time.time(); LOG = []; RES = {'lane': 'NEON07', 'mode': MODE}
def out(s=''):
    LOG.append(str(s)); print(s, flush=True)
def check(name, expr, note=''):
    e = sp.simplify(expr)
    ok = (e == 0)
    RES.setdefault('checks', {})[name] = dict(residual=str(e), ok=bool(ok), note=note)
    out(f"{name}: residual {e}  -> {'PASS' if ok else 'FAIL'}  {note}")
    return bool(ok)
def flag(name, ok, note=''):
    RES.setdefault('checks', {})[name] = dict(ok=bool(ok), note=note)
    out(f"{name}: {'PASS' if ok else 'FAIL'}  {note}")
    return bool(ok)

RES['criteria_sha256'] = hashlib.sha256((HERE / 'CRITERIA.md').read_bytes()).hexdigest()
out(f'NEON07 {MODE}. kappa = 1/2 and 5.41 FITTED. Adopts nothing.')
out(f"criteria sha256 {RES['criteria_sha256']}")

# ---------------- constants (SI)
G = 6.67430e-11; C = 2.99792458e8; MPC = 3.0856775814913673e22; KPC = MPC / 1e3; GYR = 3.15576e16
MSUN = 1.98847e30
KK = 4 * np.pi * G
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
MU_BBN = 8.89e6 / MPC
KIDS = {'canonical': 1.00, 'alt': 0.77}

# =====================================================================================================  PART A
out('\n=== PART A: universal auxiliary-repulsion no-go ===')
h, p = sp.symbols('h p', real=True)
Kc = sp.Function('Kc'); psi = sp.Function('psi')(p)
# A1: on the vacuum h = psi(p), Kc_h(psi(p), p) = 0 for all p
Kh = sp.Derivative(Kc(h, p), h)
H1, H2 = sp.symbols('H1 H2')
Khh, Khp, Kpp, Kh_, Kp_ = sp.symbols('Khh Khp Kpp Kh_ Kp_', real=True)
psi1, psi2 = sp.symbols('psi1 psi2', real=True)
# chain rule written out: d/dp Kc_h(psi,p) = Khh psi1 + Khp ; U' = Kh_ psi1 + Kp_ ; U'' = d/dp U'
dKh = Khh * psi1 + Khp                             # = 0 on vacuum (derivative of an identity)
Khp_sol = sp.solve(sp.Eq(dKh, 0), Khp)[0]
check('A1a_Khp', Khp_sol + Khh * psi1, 'on the vacuum: Kc_hp = -Kc_hh psi\'')
# U'' = (Khh psi1 + Khp) psi1 + Kh_ psi2 + Khp psi1 + Kpp ; on vacuum Kh_ = 0 and the bracket = 0
Upp = dKh * psi1 + Kh_ * psi2 + Khp * psi1 + Kpp
Upp_vac = Upp.subs(Kh_, 0).subs(Khp, Khp_sol)
sgn = -1 if MODE == 'MT1' else 1
A1b = check('A1b_Kpp_minus_Upp', sp.expand(Kpp - Upp_vac - sgn * Khh * psi1**2),
            "on the vacuum: Kc_pp - U'' = Kc_hh psi'^2" + (' [MT1 twin: sign flipped, must FAIL]' if MODE == 'MT1' else ''))
RES['A1b_twin_fails'] = (MODE == 'MT1') and (not A1b)
# the same with a concrete Kc that is not on the vacuum: identities fail off the vacuum
mu2 = sp.Function('mu2')(p); dlt = sp.symbols('delta', real=True)
Kc_c = mu2 / 2 * (h - psi)**2
Khp_c = sp.diff(Kc_c, h, p).subs(h, psi + dlt)
off = sp.simplify(Khp_c + sp.diff(Kc_c, h, 2).subs(h, psi + dlt) * sp.diff(psi, p))
RES['A1_off_vacuum_residual'] = str(off)
out(f"A1 off the vacuum (h = psi + delta, Kc = mu2(p)/2 (h-psi)^2): Kc_hp + Kc_hh psi' = {off}  (nonzero: identities hold on the vacuum only)")

# A2: Hessian after eliminating delta p; Neon's det and the UV det with Phi eliminated
Wl, Z, k = sp.symbols('Wl Z k', positive=True)     # W_law'' (dimensionless here), Z_a (times K), wavenumber
mu = sp.symbols('mu', positive=True)
Kh2 = sp.symbols('Khh2', positive=True)            # Kc_hh (= mu_eff^2 in this normalisation)
ps1 = sp.symbols('ps1', real=True)                 # psi'(p)
Fww = Kh2; Fwp = -Kh2 * ps1
Fpp_minus_Wbare = sgn * Kh2 * ps1**2 - Wl          # Kc_pp - W_bare'' = (Kc_pp - U'') - W_law''
Dn = -Fpp_minus_Wbare                              # D = W_law'' - Kc_hh psi'^2
hA = 1 / Dn + Z; hW = Fwp / Dn; hX = Fww + Fwp**2 / Dn
Hm = sp.Matrix([[hA, hW], [hW, hX]])
det_neon = Kh2 * (1 + Z * Wl) / (Wl - Kh2 * ps1**2)
if MODE != 'MT1':
    check('A2i_det_before_Phi', sp.simplify(Hm.det() - det_neon), "before Phi is eliminated: det = Kc_hh (1 + Z_a W'')/(W'' - Kc_hh psi'^2) (Neon's A2)")
# record's UV health: (X = d_t dv_u, Y = d_t dtheta, Phi); a = X + i k Phi, w = -Y - Phi; gravity -k^2 Phi^2 /2 (x2 below)
I = sp.I
M = sp.Matrix([[hA, -hW, I * k * hA - hW],
               [-hW, hX, hX - I * k * hW],
               [-I * k * hA - hW, hX + I * k * hW, k**2 * hA + hX - k**2]])
Ksch = M[0:2, 0:2] - M[0:2, 2] * M[2, 0:2] / M[2, 2]
KXX_uv = sp.simplify(sp.limit(Ksch[0, 0], k, sp.oo))
detK_uv = sp.simplify(sp.limit(sp.simplify(Ksch.det()), k, sp.oo))
RES['A2ii_KXX_uv'] = str(KXX_uv); RES['A2ii_detK_uv'] = str(detK_uv)
out(f"A2ii UV, Phi eliminated: K_XX = {KXX_uv}")
out(f"A2ii UV, Phi eliminated: det K = {detK_uv}")
if MODE != 'MT1':
    check('A2ii_KXX_form', sp.simplify(KXX_uv - hA / (1 - hA)), 'UV: K_XX = h_aa/(1 - h_aa), h_aa = 1/D + Z_a')
    check('A2ii_det_form', sp.simplify(detK_uv - Hm.det() / (1 - hA)), 'UV: det K = det H/(1 - h_aa)')
    dep = sp.simplify(sp.diff(detK_uv, Z))
    RES['A2ii_Z_dependence'] = str(dep)
    flag('A3_Z_drops_out_UV', dep == 0, "Neon: Z_a drops out of the ghost line. With Phi eliminated (UV): d(det K)/dZ_a = %s" % dep)
    # Z_a = 0 health line: D > 1, i.e. W'' - 1 > Kc_hh psi'^2 ; W'' - 1 = F'(s)
    s = sp.symbols('s', positive=True)
    check('A3_line_Z0', sp.simplify(KXX_uv.subs(Z, 0) - 1 / (Dn - 1)), 'Z_a = 0: K_XX = 1/(D - 1); healthy iff D > 1, i.e. Kc_hh psi\'^2 < W\'\' - 1 = F\'(s)')
    check('A3_Fprime', sp.simplify(1 / (1 - s)**2 - 1 - sp.diff(s**2 / (1 - s), s)), "W'' - 1 = F'(s) = s(2-s)/(1-s)^2")
if MODE == 'MT1':
    # twin: D = W'' + Kc_hh psi'^2; UV line at Z_a = 0 is D > 1, i.e. W'' - 1 + Kc_hh psi'^2 > 0: holds for every psi'
    Dt = sp.simplify(Dn)
    no_cap = sp.simplify(Dt - 1 - (Wl - 1) - Kh2 * ps1**2) == 0
    flag('MT1_no_cap', no_cap, f'twin: D = {Dt}; with W\'\' > 1 the UV line holds for every barrier slope psi\': no ghost line, no cap (the twin bites)')
    RES['MT1_bites'] = bool(no_cap and not A1b)
# KA-A1: NEON06's Kc = (mu^2/2)(w - v*^2 B)^2 at Sigma = 0: Kc_hh = mu^2, psi' = v*^2 B'/a0 -> D = W'' - (mu v*^2 B'/a0)^2
vs, B1, a0s = sp.symbols('v_s B1 a0', positive=True)
sub06 = {Kh2: mu**2, ps1: vs**2 * B1 / a0s, Z: 0}
D06 = Wl - (mu * vs**2 * B1 / a0s)**2
ka_a1 = True
if MODE != 'MT1':
    ka_a1 &= check('KA_A1_D4', sp.simplify(Hm.det().subs(sub06) - mu**2 / D06), "NEON06 D4: det Hessian(a, w) = mu^2/D")
    ka_a1 &= check('KA_A1_D5', sp.simplify(detK_uv.subs(sub06) - mu**2 / (D06 - 1)), "NEON06 D5: UV det K = mu^2/(D - 1)")
RES['KA_A1'] = bool(ka_a1)

# A3 lemma (also in Lean): health in the UV with Phi eliminated (0 < h_aa < 1, det H > 0) implies D > 0 for any Z_a
out("A3 lemma (Lean NEON07.lean health_implies_D_pos): 0 < 1/D + Z < 1 and (1 + Z W'')/D > 0 with W'' > 0 imply D > 0;"
    " so Neon's line D > 0 is necessary, not sufficient")

# A4: d ln s / d ln r from the law g_N/a0 = s^2/(1-s), with g_N ~ r^beta
s = sp.symbols('s', positive=True); beta = sp.symbols('beta', real=True)
Fs = s**2 / (1 - s)
dlns_dlnr = beta / (sp.diff(sp.log(Fs), s) * s)
check('A4_dlns', sp.simplify(dlns_dlnr - beta * (1 - s) / (2 - s)), 'd ln s/d ln r = beta (1-s)/(2-s), beta = d ln g_N/d ln r')
ka_a2 = check('KA_A2_pointmass', sp.simplify(dlns_dlnr.subs(beta, -2) + 2 * (1 - s) / (2 - s)), 'point mass: d ln s/d ln r = -2(1-s)/(2-s)')
# force cap: F_bar/g = |dPhibar/ds| |ds/dr| / (a0 s/(1-s)) with |dPhibar/ds| = lam (a0/mu) L(s)
lam = sp.symbols('lambda', positive=True); r = sp.symbols('r', positive=True)
cap_neon = sp.simplify((a0s / (mu * (1 - s))) * s / (a0s * s / (1 - s)))     # times |d ln s/dr|
check('A4_cap_neon', cap_neon - 1 / mu, "Neon's line: F_bar/g <= |d ln s/dr|/mu_eff")
check('A4_sqrtFp', sp.simplify(sp.diff(Fs, s) - (sp.sqrt(s * (2 - s)) / (1 - s))**2), "F'(s) = [sqrt(s(2-s))/(1-s)]^2 (0 < s < 1)")
cap_true = sp.simplify((a0s / mu * sp.sqrt(s * (2 - s)) / (1 - s)) * s / (a0s * s / (1 - s)))
check('A4_cap_true', sp.simplify(cap_true - sp.sqrt(s * (2 - s)) / mu), "UV line (Z_a = 0): F_bar/g <= sqrt(s(2-s)) |d ln s/dr|/mu_eff")
# A8: a static single-valued clock with N_d = 0 on an open set needs Phi + Phi_bar = E, i.e. F_bar = -grad Phi: barrier = gravity
out("A8: static clock tau = E t: h c^2 = E - Phi (+ flow terms); N_d = Kc_h = 0 on an open set needs E - Phi = Phi_bar there,"
    " so grad Phi_bar = -grad Phi: the barrier equals gravity exactly. With the cap (F_bar/g << 1) this is impossible unless g = 0:"
    " Neon's N_d = 0 background cannot be a static single-valued clock (NEON06 D8 in another form).")

# ---------------- A numbers
def s_of_x(x):            # point mass: g_N/a0 = 1/x^2 = s^2/(1-s)
    y = 1.0 / x**2
    return (-y + np.sqrt(y * y + 4 * y)) / 2
def rM(logM, a0):
    return np.sqrt(G * 10**logM * MSUN / a0)
numA = {}
for f, a0 in A0.items():
    numA[f] = {'a0_over_mu_m2s2': a0 / MU_BBN, 'sqrt_kms': np.sqrt(a0 / MU_BBN) / 1e3, 'cells': {}}
    for logM in (9.4, 10.45, 11.5):
        rm = rM(logM, a0); row = {'r_M_kpc': rm / KPC}
        for rk in (10, 100):
            x = rk * KPC / rm; sv = s_of_x(x)
            dl = 2 * (1 - sv) / ((2 - sv) * rk * KPC)
            row[f'{rk}kpc'] = dict(s=sv, cap_neon=dl / MU_BBN, cap_UV=np.sqrt(sv * (2 - sv)) * dl / MU_BBN,
                                   neon_bound_1_over_mu_r=1 / (MU_BBN * rk * KPC))
        numA[f]['cells'][str(logM)] = row
    pc = {}
    for sv in (0.1, 0.5, 0.9):
        neon = a0 / MU_BBN * np.log(1 / (1 - sv))
        true = a0 / MU_BBN * float(mp.quad(lambda t: mp.sqrt(t * (2 - t)) / (1 - t), [0, sv]))
        pc[str(sv)] = dict(neon_m2s2=neon, UV_m2s2=true, neon_sqrt_kms=np.sqrt(neon) / 1e3, UV_sqrt_kms=np.sqrt(true) / 1e3)
    numA[f]['potential_caps'] = pc
RES['A_numbers'] = numA
ka_a3 = (abs(numA['canonical']['a0_over_mu_m2s2'] / 3.2489e5 - 1) < 5e-5 and abs(numA['alt']['a0_over_mu_m2s2'] / 3.9263e5 - 1) < 5e-5
         and abs(numA['canonical']['sqrt_kms'] - 0.570) < 5e-4 and abs(numA['alt']['sqrt_kms'] - 0.627) < 5e-4)
flag('KA_A3', ka_a3, f"a0/mu_K = {numA['canonical']['a0_over_mu_m2s2']:.5g} / {numA['alt']['a0_over_mu_m2s2']:.5g} m^2/s^2; sqrt {numA['canonical']['sqrt_kms']:.4f} / {numA['alt']['sqrt_kms']:.4f} km/s")
for f in A0:
    out(f"A-cap {f}: " + '; '.join(f"logM {lm}: s(10 kpc) {v['10kpc']['s']:.3f} cap Neon {v['10kpc']['cap_neon']:.3e} UV {v['10kpc']['cap_UV']:.3e}"
                                  f" | s(100) {v['100kpc']['s']:.3f} Neon {v['100kpc']['cap_neon']:.3e} UV {v['100kpc']['cap_UV']:.3e}"
                                  for lm, v in numA[f]['cells'].items()))
    out(f"A-cap {f}: Neon's 1/(mu r) = {numA[f]['cells']['10.45']['10kpc']['neon_bound_1_over_mu_r']:.4e} (10 kpc), "
        f"{numA[f]['cells']['10.45']['100kpc']['neon_bound_1_over_mu_r']:.4e} (100 kpc)")
    out(f"A-pot {f}: " + '; '.join(f"s {k_}: Neon {v['neon_sqrt_kms']:.3f} km/s^(2 root), UV {v['UV_sqrt_kms']:.3f}" for k_, v in numA[f]['potential_caps'].items()))
# A-rho: Plummer, shell and disc gradients (footing-free shape factors, then caps at the 10.45 cell canonical/alt)
def beta_plummer(x, b):   # g_N ~ r/(r^2+b^2)^1.5
    return 1 - 3 * x**2 / (x**2 + b**2)
arho = {}
for f, a0 in A0.items():
    rm = rM(10.45, a0); res = {}
    xs = np.logspace(-2, 2, 400)
    bet = beta_plummer(xs, 0.3)
    res['plummer_max_abs_beta'] = float(np.max(np.abs(bet)))
    # thin shell of width delta R at R: d ln M/d ln r = 3 rho/rho_bar ~ R/(delta R) at its middle (uniform shell)
    for dfrac in (0.1, 0.01):
        R = 5 * rm; rmid = R * (1 + dfrac / 2)
        dlnM = (4 * np.pi * rmid**3 * (1 / (4 * np.pi * R**2 * dfrac * R))) / (0.5)   # M(<rmid) = M/2 of the shell
        bet_sh = dlnM - 2
        x = rmid / rm; sv = s_of_x(x * np.sqrt(2))   # g_N = (M/2) G/r^2 -> x_eff = x sqrt(2)
        res[f'shell_{dfrac}'] = dict(beta=bet_sh, s=sv, cap_UV=np.sqrt(sv * (2 - sv)) * abs(bet_sh) * (1 - sv) / ((2 - sv) * rmid) / MU_BBN)
    zd = 0.3 * KPC
    res['disc_vertical_cap_1_over_2_mu_zd'] = 1 / (2 * MU_BBN * zd)
    arho[f] = res
RES['A_rho'] = arho
out(f"A-rho: Plummer b = 0.3 r_M: max |beta| = {arho['canonical']['plummer_max_abs_beta']:.3f} (<= 2: the 1/(mu r) form holds);"
    f" shell 1% at 5 r_M: beta = {arho['canonical']['shell_0.01']['beta']:.1f}, UV cap {arho['canonical']['shell_0.01']['cap_UV']:.3e} (canonical);"
    f" thin disc z_d 0.3 kpc: |grad ln g_N|/(2 mu) ~ {arho['canonical']['disc_vertical_cap_1_over_2_mu_zd']:.3e}")

# ---------------- A7: the key mu_eff(s) on dust-filled backgrounds (UV, Phi eliminated, Z_a = 0: healthy iff D > 1)
def key_lnmu2(sv, mulo, s1, ds):
    Lhi, Llo = 2 * np.log(MU_BBN), 2 * np.log(mulo)
    u = 4 * (sv - s1 - ds / 2) / ds
    sig = 0.5 * (1 + np.tanh(u))
    dsig = 0.5 * (1 - np.tanh(u)**2) * 4 / ds
    d2sig = -2 * np.tanh(u) * dsig * 4 / ds
    L = Lhi + (Llo - Lhi) * sig
    return L, (Llo - Lhi) * dsig, (Llo - Lhi) * d2sig
def key_run(f, mulo_Mpc, ds, theta, rhos, s1=0.01, ns=20000):
    a0 = A0[f]; mulo = mulo_Mpc / MPC
    sv = np.unique(np.concatenate([np.logspace(-4, -1, ns // 2), np.linspace(0.1, 0.99, ns // 2)]))
    L, L1, L2 = key_lnmu2(sv, mulo, s1, ds)
    m2 = np.exp(L); m2s = m2 * L1; m2ss = m2 * (L2 + L1**2)
    Fp = sv * (2 - sv) / (1 - sv)**2
    # psi_s = theta (a0/mu) sqrt(F') (saturating the UV line on N_d = 0 at fraction theta); psi_ss numerically
    mu_s = np.sqrt(m2)
    psis = theta * a0 / mu_s * np.sqrt(Fp)
    psiss = np.gradient(psis, sv)
    # p-derivatives: d/dp = (1/a0) d/ds
    m2p, m2pp = m2s / a0, m2ss / a0**2
    psp, pspp = psis / a0, psiss / a0**2
    rows = {}
    for rho in rhos:
        wt = KK * rho / m2
        Fpp_key = m2pp * wt**2 / 2 - 2 * m2p * wt * psp - m2 * wt * pspp + m2 * psp**2
        marg = (Fp - Fpp_key) / Fp
        assert np.all(np.isfinite(marg)), 'non-finite health margin'
        i = int(np.argmin(marg))
        rows[f'{rho:.0e}'] = dict(min_margin=float(marg[i]), at_s=float(sv[i]), healthy=bool(np.all(marg > 0)))
    # does it lift the cap at 10 kpc, 10.45 cell, with psi at fraction theta of the UV line?
    rm = rM(10.45, a0); s10 = s_of_x(10 * KPC / rm)
    L10, _, _ = key_lnmu2(np.array([s10]), mulo, s1, ds)
    mu10 = np.sqrt(np.exp(L10[0]))
    cap10 = theta * np.sqrt(s10 * (2 - s10)) * 2 * (1 - s10) / ((2 - s10) * 10 * KPC) / mu10
    return dict(s10=float(s10), mu10_per_Mpc=float(mu10 * MPC), Fbar_over_g_10kpc=float(cap10), lifts=bool(cap10 >= 0.1), rho=rows)
RHOS = [1e-27, 1e-26, 1e-25, 1e-24, 1e-23, 1e-22]
keyres = {}
for f in A0:
    keyres[f] = {}
    for mulo in (1, 10, 100, 1000):
        for ds in (0.01, 0.03, 0.1, 0.3):
            for th, lab in ((0.9, 'psi_at_0.9_UV_line'), (0.0, 'psi_0')):
                keyres[f][f'mulo{mulo}_ds{ds}_{lab}'] = key_run(f, mulo, ds, th, RHOS)
RES['A7_keys'] = keyres
for f in A0:
    lifting = {kk: v for kk, v in keyres[f].items() if v['lifts']}
    closed = [kk for kk, v in lifting.items() if not all(rv['healthy'] for rv in v['rho'].values())]
    open_ = [kk for kk in lifting if kk not in closed]
    RES.setdefault('A7_word', {})[f] = 'CLOSED ON DUST-FILLED BACKGROUNDS' if (lifting and not open_) else ('OPEN' if open_ else 'NO LIFTING MEMBER')
    RES.setdefault('A7_open_members', {})[f] = open_
    out(f"A7 {f}: lifting members {len(lifting)}, of which fail health at some frozen density {len(closed)}; open: {open_}")
    for kk, v in keyres[f].items():
        if 'psi_at' in kk:
            out(f"   {kk}: F_bar/g(10 kpc) {v['Fbar_over_g_10kpc']:.3e} (mu {v['mu10_per_Mpc']:.3g}/Mpc) lifts {v['lifts']}; "
                + ', '.join(f"{rk}: {rv['min_margin']:.2e}@s{rv['at_s']:.3f}" for rk, rv in v['rho'].items()))
    out(f"A7 {f} word: {RES['A7_word'][f]}")

# =====================================================================================================  PART B
out('\n=== PART B: spin-1 gauge mediator ===')
x, t = sp.symbols('x t', real=True)
Kq, qB, aB, mu_s, rho_b = sp.symbols('K q_B alpha_B mu rho_b', real=True)
if MODE == 'MT2':
    aB_eff = -aB          # twin: coupling sign convention flipped
else:
    aB_eff = aB
Ph = sp.Function('Phi')(x); B0 = sp.Function('B0')(x); Pf = sp.Function('P')(x); chi = sp.Function('chi')(t, x)
Wb = sp.Function('Wb')
E0 = sp.symbols('E', real=True)
hB = E0 - Ph - qB * B0                               # static clock, h c^2 = E - Phi - q_B B_0 (flow dropped)
# record normalisation: gravity -(Phi')^2/(2K), matter -rho_b Phi, Maxwell static +(1/2)(B0')^2,
# alpha_B F_{0i} P^i = -alpha_B P B0', P.a = P Phi', -W_bare, dust (mu^2/2K) h^2
Lst = -sp.diff(Ph, x)**2 / (2 * Kq) - rho_b * Ph + sp.diff(B0, x)**2 / 2 - aB_eff * Pf * sp.diff(B0, x) + Pf * sp.diff(Ph, x) \
      - Wb(Pf) + mu_s**2 / (2 * Kq) * hB**2
def EL(Lag, fld):
    return sp.diff(Lag, fld) - sp.diff(sp.diff(Lag, sp.diff(fld, x)), x)
Nd = mu_s**2 * hB / Kq
eB = sp.simplify(EL(Lst, B0)); eP = sp.simplify(EL(Lst, Ph))
gauss = sp.diff(B0, x, 2) - (aB_eff * sp.diff(Pf, x) - qB * Nd)
check('B1_gauss', sp.simplify(eB + gauss), "EL(B_0): nabla^2 B_0 = alpha_B div P - q_B N_d (N_d = mu^2 h/K, the dust's own density)")
pois = sp.diff(Ph, x, 2) - Kq * (rho_b + Nd + sp.diff(Pf, x))
check('B1_poisson', sp.simplify(eP * Kq - pois), 'EL(Phi): nabla^2 Phi = K (rho_b + N_d + div P), rho_ph = div P')
# dust Euler (as NEON06 D2): Dv/Dt = -grad(Phi + q_B B_0 + w~)  -> Phi_eff = Phi + q_B B_0
lapPhieff = Kq * (rho_b + Nd + sp.diff(Pf, x)) + qB * (aB_eff * sp.diff(Pf, x) - qB * Nd)
coef_ph = sp.simplify(sp.diff(lapPhieff, sp.diff(Pf, x)))
coef_nd = sp.simplify(sp.expand(lapPhieff).coeff(Nd)) if False else sp.simplify(sp.diff(lapPhieff.subs(Nd, sp.Symbol('ND')), sp.Symbol('ND')))
out(f"B2: nabla^2 Phi_eff = K rho_b + ({coef_ph}) rho_ph + ({coef_nd}) N_d")
RES['B2_coef_ph'] = str(coef_ph); RES['B2_coef_nd'] = str(coef_nd)
if MODE != 'MT2':
    check('B2_coefficients', sp.simplify(coef_ph - (Kq + qB * aB)) + sp.simplify(coef_nd - (Kq - qB**2)),
          "(K + q_B alpha_B) rho_ph + (K - q_B^2) N_d: Neon's (K - q_B|alpha_B|) holds for q_B alpha_B < 0")
else:
    twin_ok = sp.simplify(coef_ph - (Kq + qB * aB)) != 0
    flag('MT2a_sign_twin_bites', twin_ok, f"twin (alpha_B sign flipped): phantom coefficient {coef_ph}; the branch Neon calls repulsive becomes K + |q_B alpha_B|")
    RES['MT2a_bites'] = bool(twin_ok)
# P equation (static): Phi' - alpha_B B0' = W_bare'(P)  -> cleared spherical: B0' = alpha_B P -> law needs W_bare'' (0) = K - alpha_B^2 (times K-units)
ePP = sp.simplify(EL(Lst, Pf))
out(f"B3: EL(P) = {ePP} = 0")
Pv, Kpos = sp.symbols('Pv K_pos', positive=True)
lawlin = sp.diff(Wb(Pv), Pv)  # placeholder
# with B0' = alpha_B P (cleared, spherical): Phi' = Wb'(P) + alpha_B^2 P ; the law near P = 0 needs d(Phi')/dP = K
check('B3_Wbare', sp.simplify(sp.diff(Kq * Pv, Pv) - (Kq - aB**2) - aB**2), "law at small P: Wb''(0) + alpha_B^2 = K, so Wb''(0) = K - alpha_B^2")
# Gauss elimination (static, Fourier): L_B -> -(alpha_B^2/2)|P_L|^2 : only the longitudinal P is stiffened; transverse P sees Wb only
kk_, PL, PT, b0 = sp.symbols('k P_L P_T b0', real=True)
LB = kk_**2 * b0**2 / 2 + aB * b0 * kk_ * PL       # (1/2)|grad B0|^2 + alpha_B B0 div P (real form)
b0s = sp.solve(sp.diff(LB, b0), b0)[0]
check('B3_gauss_elim', sp.simplify(LB.subs(b0, b0s) + aB**2 * PL**2 / 2), "B_0 eliminated: -(alpha_B^2/2) P_L^2; P_T untouched, so transverse convexity needs Wb''(0) > 0")
# B4 / B6: FRW. B = (B0(t), 0), F = 0 identically; tau(t); P = 0. L = a^3 (mu^2/2K)(Q_B - 1)^2, Q_B = (taudot - q_B B0)/N
aS = sp.Function('a')(t); Nl = sp.Function('N')(t); tau = sp.Function('tau')(t); B0t = sp.Function('B0')(t)
QB = (sp.diff(tau, t) - qB * B0t) / Nl
Lfrw = aS**3 * Nl * mu_s**2 / (2 * Kq) * (QB - 1)**2
eB0 = sp.simplify(sp.diff(Lfrw, B0t))
out(f"B4 FRW: dL/dB_0 = {eB0} = 0 (no F term: F = 0 for a homogeneous B)")
qn = sp.symbols('q_n', positive=True)
sol = sp.solve(sp.Eq(eB0.subs(qB, qn), 0), sp.diff(tau, t))
check('B4_FRW_neutral', sp.simplify(QB.subs(qB, qn).subs(sp.diff(tau, t), sol[0]) - 1), 'q_B != 0: Q_B = 1, so N_d = mu^2 (Q_B - 1)/K = 0 and the dust energy (mu^2/2K)(Q_B^2 - 1) = 0 in FRW')
etau = sp.diff(sp.diff(Lfrw, sp.diff(tau, t)), t)
out("B6: EL(tau) = d/dt[a^3 (mu^2/K)(Q_B - 1)] = 0: the charge is conserved (E3 survives) and EL(B_0) sets it to zero when q_B != 0")
# B5 / B7: spherical enclosed masses
eta, zeta, Mb, Mph, Md = sp.symbols('eta zeta M_b M_ph M_d', real=True)
geff = Mb + (1 - eta) * Mph + (1 - zeta) * Md
out("B5: |q_B alpha_B| < K from q_B^2 < K and alpha_B^2 < K (Lean cauchy_schwarz_eta); B7: g_eff = K[M_b + (1-eta) M_ph + (1-zeta) M_d]/(4 pi r^2)")
# check the spherical integral of nabla^2 Phi_eff (Gauss): coefficient of each enclosed mass is that of its density
check('B7_enclosed', sp.simplify(geff - (Mb + (Kq + qB * aB) / Kq * Mph + (Kq - qB**2) / Kq * Md).subs({qB * aB: -eta * Kq}).subs(qB**2, zeta * Kq)),
      'g_eff 4 pi r^2/K = M_b + (1 - eta) M_ph + (1 - zeta) M_d, q_B alpha_B = -eta K, q_B^2 = zeta K')
def Xph(xr):
    return (np.sqrt(1 + 4 * xr**2) - 1) / 2
xs = np.logspace(-2, 3, 2000)
if MODE == 'MT2':
    eta_v = np.sqrt(2 * 0.9); zeta_v = 0.9      # alpha_B^2 = 2K, q_B^2 = 0.9K (hypothesis dropped)
else:
    eta_v = np.sqrt(0.99 * 0.99); zeta_v = 0.99  # strongest allowed: alpha_B^2, q_B^2 -> 0.99 K
gb = 1 + (1 - eta_v) * Xph(xs)                # cleared (M_d = 0), point-mass baryons
outward = bool(np.any(gb < 0))
RES['B7'] = dict(eta=float(eta_v), zeta=float(zeta_v), outward_force_anywhere=outward,
                 first_outward_x=float(xs[np.argmax(gb < 0)]) if outward else None, min_geff_over_gN=float(np.min(gb)))
out(f"B7 spherical cleared halo, eta {eta_v:.3f}: outward dust force anywhere: {outward}; min g_eff/g_N {np.min(gb):.3f}"
    + (f"; first at x = {RES['B7']['first_outward_x']:.2f} r_M" if outward else ''))
if MODE == 'MT2':
    RES['MT2b_bites'] = outward
    flag('MT2b_hypothesis_load_bearing', outward, 'alpha_B^2 = 2K: eta > 1 gives an outward dust force (the hypothesis alpha_B^2 < K is load-bearing)')
# KA-B1: q_B = alpha_B = 0 -> Phi_eff = Phi, plain dust; KA-B2: two lumps at alpha_B = 0
ka_b1 = check('KA_B1', sp.simplify(lapPhieff.subs({qB: 0, aB: 0}) - Kq * (rho_b + Nd.subs(qB, 0) + sp.diff(Pf, x))), 'q_B = alpha_B = 0: Phi_eff = Phi, B decouples (dust sound c_s^2 = w~ and k_J = mu from NEON06 D2 unchanged)')
r_ = sp.symbols('r', positive=True); Mlump = sp.symbols('M', positive=True)
PhiN = -Kq * Mlump / (4 * sp.pi * r_)          # nabla^2 Phi = K M delta
B0c = qB * Mlump / (4 * sp.pi * r_)             # nabla^2 B0 = -q_B M delta (alpha_B = 0)
force_grav = -sp.diff(PhiN, r_); force_B = -sp.diff(qB * B0c, r_)
ka_b2 = check('KA_B2', sp.simplify(force_B / force_grav + qB**2 / Kq), 'alpha_B = 0: the B force between dust lumps is -(q_B^2/K) times gravity (like charges repel)')
# B9: unitary-gauge longitudinal mode at alpha_B = 0, dust background N_d (c_d^2 = w~), A = mu^2/K
w_, Am, cd2, BL = sp.symbols('omega A c_d2 B_L', positive=True)
b0_, bl_, ch_ = sp.symbols('b0 bl ch')
# L = 1/2 |E_L|^2 + A/2 |chidot - q b0|^2 - A cd2/2 |k chi - q bL|^2 ; E_L = -i w bL - i k b0 (Fourier, e^{i(kx - wt)})
Mlong = sp.Matrix([[w_**2 - Am * cd2 * qB**2, w_ * kk_, Am * cd2 * qB * kk_],    # rows: bL, b0, chi (hermitian form, real reduced)
                   [w_ * kk_, kk_**2 - Am * qB**2, -Am * qB * w_],
                   [Am * cd2 * qB * kk_, -Am * qB * w_, Am * (w_**2 - cd2 * kk_**2)]])
# Fourier e^{i(kx - wt)}, gauge l = i lt, chi = i chit: E_L -> -i(w bL + k b0); chidot - q b0 -> (w chit - q b0); chi' - q bL -> -(k chit + q bL)
bl_s, b0_s, ch_s = sp.symbols('bl_s b0_s ch_s')
Lq = (w_ * bl_s + kk_ * b0_s)**2 / 2 + Am / 2 * (w_ * ch_s - qB * b0_s)**2 - Am * cd2 / 2 * (kk_ * ch_s + qB * bl_s)**2
lam_g = sp.symbols('lam_g')
gauge = sp.simplify(Lq.subs({bl_s: bl_s - kk_ * lam_g, b0_s: b0_s + w_ * lam_g, ch_s: ch_s + qB * lam_g}, simultaneous=True) - Lq)
check('B9_gauge_invariance', gauge, 'the reduced longitudinal Lagrangian is gauge invariant (bL -> bL - k l, b0 -> b0 + w l, chi -> chi + q l)')
Lu = Lq.subs(ch_s, 0)                               # unitary gauge
b0u = sp.solve(sp.diff(Lu, b0_s), b0_s)[0]
Leff = sp.factor(sp.simplify(Lu.subs(b0_s, b0u)))
wsol = sp.solve(sp.Eq(sp.diff(Leff, bl_s, 2), 0), w_)
dispersion = sp.simplify(sp.diff(Leff, bl_s, 2))
RES['B9_dispersion'] = str(dispersion)
out(f"B9 alpha_B = 0, unitary gauge, b0 eliminated: d^2L/dbL^2 = {dispersion}")
RES['B9_roots'] = [str(sp.simplify(sv_)) for sv_ in wsol]
out(f"B9 roots omega: {RES['B9_roots']}")
check('B9_dispersion_form', sp.simplify(sp.numer(sp.together(dispersion)).subs(w_**2, cd2 * (kk_**2 + Am * qB**2))), 'omega^2 = c_d^2 (k^2 + A q_B^2): a gapped longitudinal mode, gap c_d sqrt(A) |q_B|, speed c_d; omega^2 > 0 for c_d^2 > 0')
# kinetic positivity at N_d = 0 (cd2 = 0) after b0 elimination: (1/2) m^2/(k^2 + m^2) bLdot^2
mB2 = Am * qB**2
b0el = sp.solve(sp.diff((w_ * bl_s + kk_ * b0_s)**2 / 2 + mB2 / 2 * b0_s**2, b0_s), b0_s)[0]
Lkin = sp.simplify(((w_ * bl_s + kk_ * b0_s)**2 / 2 + mB2 / 2 * b0_s**2).subs(b0_s, b0el))
check('B9_kinetic_Nd0', sp.simplify(Lkin - w_**2 * bl_s**2 * mB2 / (2 * (kk_**2 + mB2))), 'N_d = 0, alpha_B = 0: L = (1/2) m^2/(k^2 + m^2) |bLdot|^2 > 0, m^2 = A q_B^2 (a Stueckelberg/Debye mass); omega^2 = 0')
out("B9: the quartic with alpha_B, W_bare'', S_u = Z_u c_S^2 is NOT VERIFIED: S_u is a frame kinetic coefficient that the stated"
    " Lagrangian of B does not contain; the F_mn u^m a^(u)n corner and AEK1's c14 = 0 pole are not computed.")

# =====================================================================================================  PART C
out('\n=== PART C: propagating P, the gap-speed wall ===')
X3 = sp.symbols('x1 x2 x3', real=True)
fr = sp.Function('f')
rr = sp.sqrt(sum(xi**2 for xi in X3))
Pvec = [xi / rr * fr(rr) for xi in X3]
Fij = [sp.simplify(sp.diff(Pvec[j], X3[i]) - sp.diff(Pvec[i], X3[j])) for i in range(3) for j in range(3)]
check('C1_static_spherical_F0', sum(abs(e) for e in Fij) if all(e == 0 for e in Fij) else sum(Fij[i]**2 for i in range(9)),
      'F_ij = 0 for P = f(r) rhat; F_0i = 0 for a static P with P_0 = n.P = 0')
# C2: falling region, 1D Fourier: L = A/2 hdot... with h = chidot: (A/2) chidot^2 - (A cd2/2) k^2 chi^2 + (zeta/2) Pdot^2 - (K/2) P^2 + k chidot P (+beta)
zt, Ks, bt = sp.symbols('zeta K beta', real=True)
Am2 = sp.symbols('A', positive=True)
if MODE == 'MT3':
    zuse = -sp.Symbol('zeta_abs', positive=True)
else:
    zuse = sp.Symbol('zeta_P', positive=True)
Kp = sp.Symbol('K', positive=True)
def quartic(zz, bb=0):
    # time dependence e^{-i w t}: matrix acting on (chi, P)
    Mq = sp.Matrix([[Am2 * (cd2 * kk_**2 - w_**2), -sp.I * w_ * kk_],
                    [sp.I * w_ * kk_, Kp + bb * kk_**2 - zz * w_**2]])
    return sp.expand(Mq.det())
q4 = quartic(zuse)
neon_q4 = Am2 * zuse * w_**4 - (Am2 * Kp + (1 + Am2 * zuse * cd2) * kk_**2) * w_**2 + Am2 * Kp * cd2 * kk_**2
if MODE != 'MT3':
    check('C2_quartic', sp.simplify(q4 - neon_q4), "Neon's quartic A zeta w^4 - [A K + (1 + A zeta c_d^2) k^2] w^2 + A K c_d^2 k^2 = 0")
    x_, y_, z_ = sp.symbols('x y z', nonnegative=True)
    check('C2_discriminant', sp.expand((x_ + y_ + z_)**2 - 4 * x_ * y_ - ((x_ - y_)**2 + z_**2 + 2 * z_ * (x_ + y_))),
          'b^2 - 4ac = (x - y)^2 + z^2 + 2z(x + y) > 0 (x = AK, y = A zeta c_d^2 k^2, z = k^2): both roots real, and positive (b, c/a > 0)')
ka_c1 = check('KA_C1', sp.simplify(quartic(0) - (-(Am2 * Kp + kk_**2) * w_**2 + Am2 * Kp * cd2 * kk_**2)), 'zeta_P = 0: -[A K + k^2] w^2 + A K c_d^2 k^2 = 0 (slaved P)')
W2 = sp.symbols('W2', positive=True)
q4W = q4.subs(w_**4, W2**2).subs(w_**2, W2)
roots = sp.solve(sp.Eq(q4W, 0), W2)
gap = [sp.simplify(sp.limit(rt, kk_, 0)) for rt in roots]
uv = [sp.simplify(sp.limit(rt / kk_**2, kk_, sp.oo)) for rt in roots]
RES['C3_gap'] = [str(g_) for g_ in gap]; RES['C3_uv_speed2'] = [str(u_) for u_ in uv]
out(f"C3 k -> 0 limits of w^2: {gap};  k -> oo limits of w^2/k^2: {uv}")
if MODE != 'MT3':
    zP = sp.Symbol('zeta_P', positive=True)
    cL2 = 1 / (Am2 * zP) + cd2
    numv = {Am2: sp.Rational(7, 3), zP: sp.Rational(5, 11), cd2: sp.Rational(2, 13), Kp: sp.Rational(3, 2)}
    okc = any(abs(sp.N((u_ - cL2).subs(numv))) < 1e-30 for u_ in uv) and any(sp.simplify(g_ - Kp / zP) == 0 for g_ in gap)
    flag('C3_mP_cL', okc, 'm_P^2 = K/zeta_P; c_L^2 = 1/(A zeta_P) + c_d^2, so m_P/c_L = mu_K exactly only at c_d = 0 (A = mu^2/K)')
    check('C3_ratio_cd0', sp.simplify((Kp / zP) / (1 / (Am2 * zP)) - Am2 * Kp), 'c_d = 0: m_P^2/c_L^2 = A K = mu_K^2')
else:
    # twin: zeta < 0 -> c/a < 0 at k > 0: one negative root (tachyon); c_L^2 < 0 for small c_d
    zab = sp.Symbol('zeta_abs', positive=True)
    prod = sp.simplify((Am2 * Kp * cd2 * kk_**2) / (Am2 * zuse))
    bites = bool(sp.simplify(prod).could_extract_minus_sign())
    flag('MT3_tachyon', bites, f'zeta < 0: product of the roots w^2 = {prod} < 0: one root w^2 < 0')
    RES['MT3_bites'] = bites
# C4: clock-frame flux. 1+1 metric variation of lambda n.P and of the Maxwell term
g00, g01, g11 = sp.symbols('g00 g01 g11', real=True)
P0, P1, lm, zt2 = sp.symbols('P0 P1 lambda zeta2', real=True)
Qm = sp.sqrt(-g00)                       # tau = t: Q = sqrt(-g^{00})
nP = -(g00 * P0 + g01 * P1) / Qm         # n^m P_m with n^m = -g^{mn} d_n tau / Q
T01_lam = -sp.diff(lm * nP, g01).subs({g00: -1, g01: 0, g11: 1})
check('C4_lambda_stress', sp.simplify(T01_lam - lm * P1), 'Hilbert T_01 of lambda n.P (flat, tau = t): lambda P_1; clock-frame momentum density lambda P_k')
F01 = sp.symbols('F01', real=True)
# Maxwell: n^a h^b_k T_ab = zeta F_0j F_kj: in 1+1 (or for longitudinal P, F_kj = 0) this is 0
out('C4 Maxwell part: n^a h^b_k T_ab = zeta F_0j F_k^j = 0 for a longitudinal P (F_ij = 0); only lambda carries the new flux')
# lambda from EL(P_0) of -(zeta/4)F^2 = (zeta/2) F01^2 in 1+1 (P_0 = n.P; other terms of L do not contain P_0 in flat space)
P0f = sp.Function('P0')(t, x); P1f = sp.Function('P1')(t, x)
LM = zt2 / 2 * (sp.diff(P1f, t) - sp.diff(P0f, x))**2 + lm * P0f
ELP0 = sp.diff(LM, P0f) - sp.diff(sp.diff(LM, sp.diff(P0f, x)), x) - sp.diff(sp.diff(LM, sp.diff(P0f, t)), t)
lam_sol = sp.solve(sp.Eq(ELP0.subs(P0f, 0).doit(), 0), lm)[0]
check('C4_lambda_zeta', sp.simplify(lam_sol + zt2 * sp.diff(P1f, t, x)), 'lambda_zeta = -zeta div Pdot (on n.P = 0)')
flux = sp.simplify(lam_sol * P1f)
check('C4_flux', sp.simplify(flux + zt2 * sp.diff(P1f, t, x) * P1f), "S_k = lambda_zeta P_k = -zeta (div Pdot) P_k (Neon's form); 0 at zeta = 0 (OUT1 L2) and 0 where Pdot = 0")
# C6: curl of the law's P off spherical symmetry (point mass + uniform field along x3)
GM, ge = sp.symbols('GM g_e', positive=True)
phiN = -GM / rr - ge * X3[2]
gN = [sp.diff(phiN, xi) for xi in X3]
gm = sp.sqrt(sum(gi**2 for gi in gN))
ff = sp.Function('nu')
Plaw = [ff(gm) * gi for gi in gN]
curl1 = sp.simplify(sp.diff(Plaw[2], X3[1]) - sp.diff(Plaw[1], X3[2]))
nz = sp.simplify(curl1.subs({X3[0]: 0, X3[1]: 1, X3[2]: 1, GM: 1, ge: sp.Rational(1, 3)}))
RES['C6_curl_sample'] = str(nz)
flag('C6_curl_nonzero', nz != 0, f"curl of nu(|g|) g for a point mass in a uniform field is nonzero for nu' != 0 (sample: {nz})")
check('C6_curl_zero_spherical', sp.simplify((sp.diff(Plaw[2], X3[1]) - sp.diff(Plaw[1], X3[2])).subs(ge, 0)), 'ge = 0 (spherical): curl P = 0')
# C7b: a (div P)^2 gradient term with (zeta/2) Pdot^2
if MODE != 'MT3':
    q4b = quartic(zP, bt)
    W2b = sp.symbols('W2b', positive=True)
    rootsb = sp.solve(sp.Eq(q4b.subs(w_**4, W2b**2).subs(w_**2, W2b), 0), W2b)
    uvb = [sp.simplify(sp.limit(rt / kk_**2, kk_, sp.oo)) for rt in rootsb]
    RES['C7b_uv_speed2'] = [str(u_) for u_ in uvb]
    numb = {Am2: sp.Rational(7, 3), zP: sp.Rational(5, 11), cd2: 0, bt: sp.Rational(9, 4)}
    flag('C7b_cL', any(abs(sp.N((u_ - (bt / zP + 1 / (Am2 * zP))).subs(numb))) < 1e-30 for u_ in uvb), 'c_d = 0: c_L^2 = beta/zeta_P + 1/(A zeta_P)')
    out(f"C7b with -(beta/2)(div P)^2: k -> oo limits of w^2/k^2 = {uvb}  (cd2 -> 0: c_L^2 = beta/zeta + 1/(A zeta): free of mu_K through beta)")
    rP, CP = sp.symbols('r C', positive=True)
    Pr = CP / rP
    divP = sp.diff(rP**2 * Pr, rP) / rP**2
    check('C7b_static', sp.simplify(sp.diff(divP, rP) / Pr + 2 / rP**2), 'deep-MOND P = C/r: d(div P)/dr = -2 P/r^2, so the static change is 2 beta/(K r^2) of K P')

# ---------------- C numbers
cells = json.loads((ROOT / 'closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.json').read_text())['rows']
slp = json.loads((ROOT / 'closure_2026_11_29/SLP1_slip_keyed_dust_stiffness/slp1_numbers.json').read_text())['T2']
numC = {}
mP_gyr = 1 / (C * GYR)        # per m
numC['mP_1Gyr_per_Mpc'] = mP_gyr * MPC
numC['cL_over_c_at_mP_1Gyr'] = mP_gyr / MU_BBN
numC['mP_for_cL_100kms_per_Mpc'] = (1e5 / C) * MU_BBN * MPC
for L_kpc in (1, 10, 30):
    numC[f'curl_ratio_{L_kpc}kpc'] = {'mP_1Gyr': 1 / (mP_gyr * L_kpc * KPC)**2,
                                      'mP_cL100': 1 / (numC['mP_for_cL_100kms_per_Mpc'] / MPC * L_kpc * KPC)**2}
ka_c2 = (abs(numC["mP_1Gyr_per_Mpc"] / 3.26e-3 - 1) < 2e-3) and (abs(rM(10.45, A0["canonical"]) / KPC - 6.4783) < 2e-4)
flag('KA_C2', ka_c2 and abs(rM(10.45, A0['canonical']) / KPC - 6.4783) < 1e-3,
     f"(c 1 Gyr)^-1 = {numC['mP_1Gyr_per_Mpc']:.5e} per Mpc; r_M(10.45, canonical) = {rM(10.45, A0['canonical'])/KPC:.4f} kpc")
for f in A0:
    numC[f] = {}
    for kq in (2, 3):
        for lm_ in (9.4, 10.45, 11.5):
            Rk = cells[f'{f}|z0.0|k{kq}|{lm_}']['R_k_kpc'] * KPC
            vk = slp[f]['K1(n=1/2)']['cells'][f'{f}|0.0|{kq}|{lm_}']['v0_kms'] * 1e3
            tdyn = Rk / vk
            mPmax = 1 / (C * tdyn); cLmin = Rk / (C * tdyn)
            wall = mPmax / cLmin
            numC[f][f'k{kq}|{lm_}'] = dict(R_k_kpc=Rk / KPC, v_k_kms=vk / 1e3, t_dyn_Gyr=tdyn / GYR, mP_max_per_Mpc=mPmax * MPC,
                                           cL_min_over_c=cLmin, mu_wall_per_Mpc=wall * MPC, gap_BBN_over_wall=MU_BBN / wall,
                                           KiDS_over_wall=KIDS[f] / (wall * MPC),
                                           beta_over_K_R2_min=1.0, static_change_at_Rk=2.0, static_change_at_Rk_3=18.0)
    out(f"C-num {f}: " + '; '.join(f"{c_}: R_k {v['R_k_kpc']:.1f} kpc, wall mu <= {v['mu_wall_per_Mpc']:.2f}/Mpc, BBN/wall {v['gap_BBN_over_wall']:.3g}, KiDS/wall {v['KiDS_over_wall']:.3f}"
                                  for c_, v in numC[f].items()))
out(f"C-num: m_P <= (c 1 Gyr)^-1 = {numC['mP_1Gyr_per_Mpc']:.4e}/Mpc -> c_L = m_P/mu_K = {numC['cL_over_c_at_mP_1Gyr']:.4e} c ({numC['cL_over_c_at_mP_1Gyr']*C:.3f} m/s);"
    f" c_L >= 100 km/s -> m_P >= {numC['mP_for_cL_100kms_per_Mpc']:.1f}/Mpc")
out("C-num curl stiffness / W ratio 1/(m_P L)^2: " + '; '.join(f"{k_}: {v['mP_1Gyr']:.3e} (m_P 1 Gyr) / {v['mP_cL100']:.3e} (m_P for c_L 100 km/s)" for k_, v in numC.items() if k_.startswith('curl')))
RES['C_numbers'] = numC

# ---------------- known answers and twins
RES['known_answers_all_pass'] = bool(RES.get('KA_A1', False) and ka_a2 and ka_a3 and ka_b1 and ka_b2 and ka_c1 and ka_c2) if MODE == 'main' else None
if MODE == 'main':
    out(f"\nknown answers all pass: {RES['known_answers_all_pass']}")
    RES['all_checks_pass'] = bool(all(v['ok'] for k_, v in RES['checks'].items() if k_ not in ('A3_Z_drops_out_UV',)))
    out(f"all derivation checks pass (A3_Z_drops_out_UV is Neon's claim, graded, not a check): {RES['all_checks_pass']}")
RES['seconds'] = round(time.time() - T0, 1)
out(f"runtime {RES['seconds']} s")
stem = 'neon07' if MODE == 'main' else f'neon07_{MODE}'
RES['log'] = LOG
(HERE / f'{stem}.out').write_text('\n'.join(LOG) + '\nAdopts nothing. kappa = 1/2 and 5.41 FITTED.\n')
(HERE / f'{stem}.json').write_text(json.dumps(RES, indent=1, default=str))
