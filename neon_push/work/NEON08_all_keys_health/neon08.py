#!/usr/bin/env python3
"""NEON08: is there ANY dropping stiffness key mu_eff(s) healthy on dust-filled backgrounds? Criteria: CRITERIA.md
(sha256 in CRITERIA_SHA256.txt); amendments in AMENDMENTS.md.
  nice -n 10 python3 -I -B neon08.py            -> neon08.out / .json
  nice -n 10 python3 -I -B neon08.py MT1|MT2    -> neon08_MTn.out / .json (wrong twins)
Normalisation: the Lagrangian times K (NEON06/07's). p = K|P| = a0 s, ' = d/dp, u = 1/mu_eff, chi = psi'/u, n = K rho_d.
Health (UV, Phi eliminated, Z_a = 0): f(n) = chi^2 + n (3 chi u' - u chi') + n^2 (3 u'^2 - u u'') < F'(s).
Written by Claude (Opus) as a follow-up to NEON07; not Neon's work.
Cold dark energy is a gravitating field component, never a particle. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import hashlib, json, sys, time, io, contextlib, math, os
from pathlib import Path
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np
import sympy as sp
TRAPZ = getattr(np, "trapezoid", None) or np.trapz

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MODE = sys.argv[1] if len(sys.argv) > 1 else 'main'
assert MODE in ('main', 'MT1', 'MT2')
T0 = time.time(); LOG = []; RES = {'lane': 'NEON08', 'mode': MODE}
def out(s=''):
    LOG.append(str(s)); print(s, flush=True)
def check(name, expr, note=''):
    e = sp.simplify(expr); ok = (e == 0)
    RES.setdefault('checks', {})[name] = dict(residual=str(e), ok=bool(ok), note=note)
    out(f"{name}: residual {e}  -> {'PASS' if ok else 'FAIL'}  {note}"); return bool(ok)
def flag(name, ok, note=''):
    RES.setdefault('checks', {})[name] = dict(ok=bool(ok), note=note)
    out(f"{name}: {'PASS' if ok else 'FAIL'}  {note}"); return bool(ok)

RES['criteria_sha256'] = hashlib.sha256((HERE / 'CRITERIA.md').read_bytes()).hexdigest()
out(f'NEON08 {MODE}. kappa = 1/2 and 5.41 FITTED. Adopts nothing.')
out(f"criteria sha256 {RES['criteria_sha256']}")
DROP_N2 = (MODE == 'MT1')       # twin 1: the (mu^2)'' term (the whole n^2 coefficient) dropped
SGN_F = -1.0 if MODE == 'MT2' else 1.0   # twin 2: health read as f < -F'

# ---------------- constants (SI)
G = 6.67430e-11; C = 2.99792458e8; MPC = 3.0856775814913673e22; KPC = MPC / 1e3; MSUN = 1.98847e30
KK = 4 * np.pi * G
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
MU_K = 8.89e6 / MPC
S1, SE = 0.01, 0.99

# =====================================================================================================  S: sympy
out('\n=== S: the health line in (u, chi), re-derived ===')
p, h, n = sp.symbols('p h n', real=True)
u = sp.Function('u')(p); chi = sp.Function('chi')(p); psi = sp.Function('psi')(p)
m = 1 / u**2
Kc = m / 2 * (h - psi)**2
Kpp = sp.diff(Kc, p, 2)                                    # at fixed h
w_t = n / m                                                # h - psi = n/m on the dust-filled background
Kpp_bg = Kpp.subs(h, psi + w_t)
sub_psi = {sp.Derivative(psi, (p, 2)): sp.diff(chi * u, p), sp.Derivative(psi, p): chi * u}
Kpp_bg_uc = sp.expand(sp.simplify(Kpp_bg.subs(sub_psi)))
up, upp, cp = sp.diff(u, p), sp.diff(u, p, 2), sp.diff(chi, p)
f_uc = chi**2 + n * (3 * chi * up - u * cp) + n**2 * (3 * up**2 - u * upp)
ka1 = check('KA1a_f_form', Kpp_bg_uc - sp.expand(f_uc), 'Kc_pp(key) on dust = chi^2 + n(3 chi u\' - u chi\') + n^2(3u\'^2 - u u\'\')')
m2 = sp.Function('m2')(p)
neon07 = (sp.diff(m2, p, 2) * (n / m2)**2 / 2 - 2 * sp.diff(m2, p) * (n / m2) * sp.diff(psi, p) - m2 * (n / m2) * sp.diff(psi, p, 2)
          + m2 * sp.diff(psi, p)**2)
neon07_uc = neon07.subs(m2, m).doit().subs(sub_psi)
ka1 &= check('KA1b_vs_NEON07_formula', sp.simplify(neon07_uc - f_uc), "NEON07's Kc_pp = (mu^2)'' w~^2/2 - 2(mu^2)' w~ psi' - mu^2 w~ psi'' + mu^2 psi'^2")
ka1 &= check('KA1c_n2_is_mu2pp', sp.simplify(sp.diff(m, p, 2) / (2 * m**2) - (3 * up**2 - u * upp)), "n^2 coefficient = (mu^2)''/(2 mu^4): psi-free")
tot = (chi + 2 * n * up)**2 - sp.diff(n * u * chi + n**2 * u * up, p)
ka1 &= check('KA1d_total_derivative', sp.expand(tot - f_uc), 'constant n: f = (chi + 2n u\')^2 - d/dp[n u chi + n^2 u u\']')
# UV determinant with general Kc_hp (NEON07's matrix, Z_a = 0)
Dd, Fww, Fwp, kk = sp.symbols('D Fww Fwp k', positive=True)
hA = 1 / Dd; hW = Fwp / Dd; hX = Fww + Fwp**2 / Dd; I = sp.I
M = sp.Matrix([[hA, -hW, I * kk * hA - hW], [-hW, hX, hX - I * kk * hW], [-I * kk * hA - hW, hX + I * kk * hW, kk**2 * hA + hX - kk**2]])
Ksch = M[0:2, 0:2] - M[0:2, 2] * M[2, 0:2] / M[2, 2]
detK = sp.simplify(sp.limit(sp.simplify(Ksch.det()), kk, sp.oo)); KXX = sp.simplify(sp.limit(Ksch[0, 0], kk, sp.oo))
ka1 &= check('KA1e_detK_UV', sp.simplify(detK - Fww / (Dd - 1)), 'UV det K = Kc_hh/(D - 1): Kc_hp drops out')
ka1 &= check('KA1f_KXX_UV', sp.simplify(KXX - 1 / (Dd - 1)), 'UV K_XX = 1/(D - 1): healthy iff D > 1')
# Legendre form: J(n,p) = n psi + q n^2/2 + V, q = u^2, V'' = F': det Hess J = q (F' - f)
Fp_ = sp.symbols('Fp', positive=True)
q = u**2
Jpp = n * sp.diff(psi, p, 2) + sp.diff(q, p, 2) * n**2 / 2 + Fp_
Jnp = sp.diff(psi, p) + sp.diff(q, p) * n
detJ = (q * Jpp - Jnp**2).subs(sub_psi)
ka1 &= check('KA1g_Legendre', sp.simplify(detJ - q * (Fp_ - f_uc)), 'health <=> J = n psi + n^2/(2 mu^2) + V jointly convex in (n, p)')
RES['KA1'] = bool(ka1)

# =====================================================================================================  reference layout
out('\n=== reference layout (SRH1 halo(), executed read-only as RRG1 does) ===')
SRC = ROOT / 'closure_2026_11_10' / 'SRH1_settled_radius_history' / 'srh1_lens.py'; code = SRC.read_text()
SRH = {'__file__': str(SRC), '__name__': 'srh1_lens_lib'}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(code[:code.index('# ---------------- runs, checkpointed\n')], str(SRC), 'exec'), SRH)
halo, m_nfw_srh, FRs = SRH['halo'], SRH['m_nfw'], SRH['FR']
out(f"SRH1 prefix executed [{time.time() - T0:.0f} s]; SRH1 A0 = {SRH['A0']}, Msun = {SRH['Msun']}")
H0 = FRs['h'] * 1e5 / MPC; OM = FRs['Om']
RHO_BG = (5.41 / 6.41) * OM * 3 * H0**2 / (8 * np.pi * G)
out(f"rho_bg (cosmic mean cold density today, 5.41/6.41 Omega_m rho_crit, h {FRs['h']}, Om {OM}) = {RHO_BG:.4e} kg/m^3")
RES['rho_bg'] = RHO_BG
def mnfw(y): return np.log1p(y) - y / (1 + y)
CELLS = {}
def cell(ft, lM, z=0.0):
    key = (ft, lM, z)
    if key not in CELLS:
        X, xs, xta, xf, rM = halo(ft, lM, z); Mb = 10**lM * SRH['Msun']; rs = xs * rM
        CELLS[key] = dict(X=X, xs=xs, xta=xta, rM=rM, Mb=Mb, rs=rs, rta=xta * rM, A=X * Mb / (4 * np.pi * rs**3 * mnfw(xta / xs)))
    return CELLS[key]
def rho_ref(c, r):
    y = r / c['rs']; rho = c['A'] / (y * (1 + y)**2)
    return np.where(r <= c['rta'], rho, 0.0)
def r_of_s(c, s): return c['rM'] * np.sqrt(1 - s) / s
MAIN_CELLS = [9.4, 10.45, 11.5]
ka5 = True; k5 = {}
for ft in A0:
    for lM in MAIN_CELLS + [8.0, 9.0]:
        c = cell(ft, lM); rr = np.geomspace(c['rta'] * 1e-9, c['rta'], 400001)
        Mint = TRAPZ(4 * np.pi * rr**2 * rho_ref(c, rr), rr) + 4 * np.pi * c['A'] * c['rs']**3 * mnfw(rr[0] / c['rs'])
        rel = Mint / (c['X'] * c['Mb']) - 1; k5[f'{ft}|{lM}'] = dict(rel=rel, X=c['X'], r_M_kpc=c['rM'] / KPC, rs_kpc=c['rs'] / KPC, rta_kpc=c['rta'] / KPC)
        ka5 &= abs(rel) < 1e-6 and abs(float(m_nfw_srh(2.0)) - mnfw(2.0)) < 1e-14
    Xs = cell(ft, 10.45)['X']
    ka5 &= f"{Xs:.2f}" == ('59.49' if ft == 'canonical' else '59.50')
RES['KA5'] = dict(rows=k5, pass_=bool(ka5))
flag('KA5', ka5, '; '.join(f"{k}: rel {v['rel']:.1e}, X {v['X']:.3f}, r_s {v['rs_kpc']:.2f} kpc, r_ta {v['rta_kpc']:.0f} kpc" for k, v in k5.items() if k.split('|')[1] in ('9.4', '10.45', '11.5')))

# ---------------- lift point
def s_of_x(x):
    y = 1.0 / x**2; return (-y + np.sqrt(y * y + 4 * y)) / 2
def rM_own(logM, a0): return np.sqrt(G * 10**logM * MSUN / a0)
ka4v = rM_own(10.45, A0['canonical']) / KPC
ka4 = flag('KA4', abs(ka4v - 6.4783) < 2e-4, f'r_M(10.45, canonical) = {ka4v:.5f} kpc')
LIFT = {}
for ft, a0 in A0.items():
    rm = rM_own(10.45, a0); sg = s_of_x(10 * KPC / rm); dl = 2 * (1 - sg) / ((2 - sg) * 10 * KPC)
    mul1 = 10 * np.sqrt(sg * (2 - sg)) * dl
    LIFT[ft] = dict(s_g=sg, dlns_dr=dl, mu_lift1=mul1, mu_lift09=0.9 * mul1, u_lift1=1 / mul1)
    out(f"lift point {ft}: s_g = {sg:.5f}, |d ln s/dr| = {dl * MPC:.3f}/Mpc, mu_lift,1 = {mul1 * MPC:.2f}/Mpc, mu_lift,0.9 = {0.9 * mul1 * MPC:.2f}/Mpc, 1/mu_lift,1 = {1 / mul1 / KPC:.4f} kpc")
RES['lift'] = {ft: {k: (v * MPC if k.startswith('mu') else v) for k, v in d.items()} for ft, d in LIFT.items()}

# ---------------- the health evaluator (exact max over n in [0, N]; or at single densities)
def sqFp(s): return np.sqrt(s * (2 - s)) / (1 - s)
def dsqFp(s): g = s * (2 - s); return 1 / np.sqrt(g) + np.sqrt(g) / (1 - s)**2
def Fp(s): return s * (2 - s) / (1 - s)**2
def coeffs(u_, up_, upp_, ch, chp):
    al = 0.0 * u_ if DROP_N2 else 3 * up_**2 - u_ * upp_
    be = 3 * ch * up_ - u_ * chp
    ga = ch**2
    return al, be, ga
def margin_interval(s, al, be, ga, N):
    fN = ga + be * N + al * N**2
    fmax = np.maximum(ga, fN)
    with np.errstate(divide='ignore', invalid='ignore'):
        nst = np.where(al < 0, -be / (2 * al), -1.0)
        fv = np.where(al < 0, ga - be**2 / (4 * al), -np.inf)
    inside = (nst > 0) & (nst < N)
    fmax = np.where(inside, np.maximum(fmax, fv), fmax)
    F = SGN_F * Fp(s)
    marg = (F - fmax) / Fp(s)
    assert np.all(np.isfinite(marg)), 'non-finite margin'
    return marg
def margin_single(s, al, be, ga, N):
    f = ga + be * N + al * N**2
    marg = (SGN_F * Fp(s) - f) / Fp(s)
    assert np.all(np.isfinite(marg)), 'non-finite margin'
    return marg

# =====================================================================================================  KA2: NEON07's A7 table
out("\n=== KA2: NEON07's A7 key family from this lane's own (u, chi) code ===")
G1 = np.unique(np.concatenate([np.logspace(-4, -1, 10000), np.linspace(0.1, 0.99, 10000)]))
G2 = np.geomspace(S1, SE, 200000)
RHOS7 = [1e-27, 1e-26, 1e-25, 1e-24, 1e-23, 1e-22]
def tanh_key(s, mulo, s1=0.01, ds=0.1):
    Lhi, Llo = 2 * np.log(MU_K), 2 * np.log(mulo); x = 4 * (s - s1 - ds / 2) / ds; th = np.tanh(x)
    sig = 0.5 * (1 + th); dsig = 0.5 * (1 - th**2) * 4 / ds; d2sig = -2 * th * dsig * 4 / ds
    L = Lhi + (Llo - Lhi) * sig; L1 = (Llo - Lhi) * dsig; L2 = (Llo - Lhi) * d2sig     # s-derivatives
    u_ = np.exp(-L / 2); us = -L1 * u_ / 2; uss = u_ * (L1**2 / 4 - L2 / 2)
    return u_, us, uss
J7 = json.loads((ROOT / 'neon_push/work/NEON07_three_class_closures/neon07.json').read_text()); j7 = J7['A7_keys']; j7an = J7['A_numbers']
ka2 = True; ka2rows = {}; psi0_fail = {}
for ft, a0 in A0.items():
    rows = {}; nfail0 = 0
    for mulo in (1, 10, 100, 1000):
        for ds in (0.01, 0.03, 0.1, 0.3):
            u_, us, uss = tanh_key(G1, mulo / MPC, ds=ds)
            for th, lab in ((0.9, 'psi_at_0.9_UV_line'), (0.0, 'psi_0')):
                ch = th * sqFp(G1); chs = th * dsqFp(G1)
                al, be, ga = coeffs(u_, us / a0, uss / a0**2, ch, chs / a0)
                lowest = None
                for rho in RHOS7:
                    if not np.all(margin_single(G1, al, be, ga, KK * rho) > 0):
                        lowest = rho; break
                rm = rM_own(10.45, a0); s10 = s_of_x(10 * KPC / rm); u10, _, _ = tanh_key(np.array([s10]), mulo / MPC, ds=ds)
                lift = th * np.sqrt(s10 * (2 - s10)) * 2 * (1 - s10) / ((2 - s10) * 10 * KPC) * u10[0]
                ref = j7[ft][f'mulo{mulo}_ds{ds}_{lab}']
                ref_low = next((float(k) for k, v in ref['rho'].items() if not v['healthy']), None)
                okrow = (lowest == ref_low)
                if th > 0:
                    okrow &= (f"{lift:.3g}" == f"{ref['Fbar_over_g_10kpc']:.3g}")
                else:
                    nfail0 += lowest is not None
                rows[f'mulo{mulo}_ds{ds}_{lab}'] = dict(lowest_fail=lowest, neon07_lowest_fail=ref_low, Fbar_over_g=float(lift),
                                                       neon07_Fbar=ref['Fbar_over_g_10kpc'], match=bool(okrow))
                ka2 &= okrow
    ka2 &= (nfail0 == 15); psi0_fail[ft] = nfail0
    ka2rows[ft] = rows
    out(f"KA2 {ft}: " + '; '.join(f"mu_lo {mulo}: lift {rows[f'mulo{mulo}_ds0.01_psi_at_0.9_UV_line']['Fbar_over_g']:.3g}, lowest fail "
                                  + '/'.join(f"{rows[f'mulo{mulo}_ds{ds}_psi_at_0.9_UV_line']['lowest_fail']:.0e}" if rows[f'mulo{mulo}_ds{ds}_psi_at_0.9_UV_line']['lowest_fail'] else 'none'
                                             for ds in (0.01, 0.03, 0.1, 0.3)) for mulo in (1, 10, 100, 1000))
        + f"; psi = 0 members failing: {nfail0} of 16")
RES['KA2'] = dict(rows=ka2rows, psi0_fail=psi0_fail, pass_=bool(ka2))
flag('KA2', ka2, "NEON07's A7 table reproduced (lift to 3 digits, lowest failing frozen density per member, 15 of 16 psi = 0 fail)")

# KA3: BBN-constant key
ka3 = True; k3 = {}
for ft, a0 in A0.items():
    u_ = np.full_like(G1, 1 / MU_K); z0 = 0 * G1
    al, be, ga = coeffs(u_, z0, z0, 0.9 * sqFp(G1), 0.9 * dsqFp(G1) / a0)
    mg = margin_interval(G1, al, be, ga, KK * 1e-18)
    s10 = LIFT[ft]['s_g']; lift = 0.9 * np.sqrt(s10 * (2 - s10)) * LIFT[ft]['dlns_dr'] / MU_K
    k3[ft] = dict(lift=lift, min_margin=float(mg.min()), max_margin=float(mg.max()))
    ka3 &= lift < 0.1 and abs(mg.min() - 0.19) < 1e-9 and abs(mg.max() - 0.19) < 1e-9
    ref07 = 0.9 * j7an[ft]['cells']['10.45']['10kpc']['cap_UV']      # AMENDMENTS A1: compared with 0.9 x neon07.json, not a rounded literal
    k3[ft]['neon07_0.9_cap_UV'] = ref07
    ka3 &= f"{lift:.3g}" == f"{ref07:.3g}"
RES['KA3'] = dict(rows=k3, pass_=bool(ka3))
flag('KA3', ka3, '; '.join(f"{ft}: F_bar/g {v['lift']:.3e}, margin {v['min_margin']:.4f}..{v['max_margin']:.4f}" for ft, v in k3.items()))

# =====================================================================================================  P1 and family C
out('\n=== P1: family C on the brief\'s density path ===')
def rho_hi_P1(ft, s, lms=MAIN_CELLS, zs=(0.0,)):
    r = np.full_like(s, RHO_BG)
    for z in zs:
        for lM in lms:
            c = cell(ft, lM, z); r = np.maximum(r, rho_ref(c, r_of_s(c, s)))
    return r
def rho_hi_P3core(ft, s):
    v = RHO_BG
    for lM in MAIN_CELLS:
        c = cell(ft, lM); v = max(v, float(rho_ref(c, np.array(0.1 * c['rM']))))
    return np.full_like(s, v)
def S7(x):
    x = np.clip(x, 0, 1); return 35 * x**4 - 84 * x**5 + 70 * x**6 - 20 * x**7
def dS7(x):
    xc = np.clip(x, 0, 1); d = 140 * xc**3 - 420 * xc**4 + 420 * xc**5 - 140 * xc**6; return np.where((x > 0) & (x < 1), d, 0.0)
def d2S7(x):
    xc = np.clip(x, 0, 1); d = 420 * xc**2 - 1680 * xc**3 + 2100 * xc**4 - 840 * xc**5; return np.where((x > 0) & (x < 1), d, 0.0)
def member(ft, s, sb, lam, sa=S1):
    a0 = A0[ft]; sg = LIFT[ft]['s_g']; uK = 1 / MU_K; uL = lam / LIFT[ft]['mu_lift09']
    L = np.log(sb / sa); x = np.log(s / sa) / L
    u_ = uK + (uL - uK) * S7(x)
    us = (uL - uK) * dS7(x) / (s * L)
    uss = (uL - uK) * (d2S7(x) / (s**2 * L**2) - dS7(x) / (s**2 * L))
    sc = np.sqrt(sb * sg); L2 = np.log(sc / sb); y = np.log(s / sb) / L2
    ch = 0.9 * sqFp(s) * S7(y); chs = 0.9 * (dsqFp(s) * S7(y) + sqFp(s) * dS7(y) / (s * L2))
    return coeffs(u_, us / a0, uss / a0**2, ch, chs / a0), u_, ch
SB = [0.015, 0.02, 0.03, 0.05, 0.08, 0.12, 0.2, 0.3]; LAM = [1.1, 2.0, 10.0]
fam = {}; passing = {}
for ft, a0 in A0.items():
    fam[ft] = {}; passing[ft] = []
    N1, N2 = KK * rho_hi_P1(ft, G1), KK * rho_hi_P1(ft, G2)
    sg = LIFT[ft]['s_g']
    for sb in SB:
        for lam in LAM:
            (al, be, ga), u1, ch1 = member(ft, G1, sb, lam)
            mg1 = margin_interval(G1, al, be, ga, N1)
            sel = G1 >= S1; mg1 = mg1[sel]; s1g = G1[sel]
            (al2, be2, ga2), u2, _ = member(ft, G2, sb, lam)
            mg2 = margin_interval(G2, al2, be2, ga2, N2)
            (_, _, _), ug, chg = member(ft, np.array([sg]), sb, lam)
            lift = float(chg[0] * ug[0] * (1 - sg) * LIFT[ft]['dlns_dr'])
            ok = bool(mg1.min() > 1e-3 and mg2.min() > 1e-3 and lift >= 0.1 and np.all(u2 > 0))
            i1, i2 = int(np.argmin(mg1)), int(np.argmin(mg2))
            dsel = G2 <= sb; mgd = float(mg2[dsel].min())     # margin where the key drops (barrier off)
            key = f'sb{sb}_lam{lam}'
            fam[ft][key] = dict(min_margin_G1=float(mg1[i1]), at_s_G1=float(s1g[i1]), min_margin_G2=float(mg2[i2]), at_s_G2=float(G2[i2]),
                                rho_hi_at_min=float(rho_hi_P1(ft, np.array([G2[i2]]))[0]), min_margin_drop=mgd, lift=lift, mu_L_per_Mpc=float(LIFT[ft]['mu_lift09'] / lam * MPC), passes=ok)
            if ok: passing[ft].append(key)
    out(f"P1 {ft}: passing members {len(passing[ft])} of {len(fam[ft])}: {passing[ft]}")
    for kk_, v in fam[ft].items():
        out(f"   {kk_}: mu_L {v['mu_L_per_Mpc']:.1f}/Mpc lift {v['lift']:.3f}; min margin G1 {v['min_margin_G1']:+.3e} @ s {v['at_s_G1']:.4f}, "
            f"G2 {v['min_margin_G2']:+.3e} @ s {v['at_s_G2']:.4f} (rho_hi {v['rho_hi_at_min']:.2e}); where the key drops {v['min_margin_drop']:+.3e} -> {'PASS' if v['passes'] else 'fail'}")
RES['P1_family'] = fam; RES['P1_passing'] = passing

# rho_hi(s) table and the budget integral (reported)
tab = {}
for ft, a0 in A0.items():
    ss = np.array([0.01, 0.02, 0.03, 0.05, 0.08, 0.12, 0.2, 0.3, LIFT[ft]['s_g'], 0.7, 0.9, 0.99])
    rows = {}
    for sv in ss:
        rows[f'{sv:.4f}'] = {f'{lM}': float(rho_ref(cell(ft, lM), r_of_s(cell(ft, lM), np.array(sv)))) for lM in MAIN_CELLS + [8.0, 9.0]}
    sgr = np.geomspace(S1, LIFT[ft]['s_g'], 20001)
    bud = TRAPZ(sqFp(sgr) / (KK * rho_hi_P1(ft, sgr)), sgr) * a0
    tab[ft] = dict(rho_ref_rows=rows, budget_m=float(bud), budget_over_u_lift1=float(bud / LIFT[ft]['u_lift1']))
    out(f"rho_ref(s) {ft} (kg/m^3; cells 9.4 / 10.45 / 11.5 | 8.0 / 9.0): " + '; '.join(
        f"s {k}: " + '/'.join(f"{v[c]:.1e}" for c in ('9.4', '10.45', '11.5')) + ' | ' + '/'.join(f"{v[c]:.1e}" for c in ('8.0', '9.0')) for k, v in rows.items()))
    out(f"budget (reported) {ft}: int sqrt(F')/(K rho_hi) dp over [0.01, s_g] = {bud / KPC:.3f} kpc = {bud / LIFT[ft]['u_lift1']:.2f} x 1/mu_lift,1")
RES['rho_tables'] = tab

# reported checks R1-R3 for passing members
rep = {}
for ft, a0 in A0.items():
    rep[ft] = {}
    NR1 = KK * rho_hi_P1(ft, G2, lms=MAIN_CELLS + [8.0, 9.0], zs=(0.0, 0.3))
    NR2 = KK * rho_hi_P3core(ft, G2)
    for key in passing[ft]:
        sb = float(key.split('_')[0][2:]); lam = float(key.split('lam')[1])
        (al, be, ga), _, _ = member(ft, G2, sb, lam)
        r1 = margin_interval(G2, al, be, ga, NR1); r2 = margin_interval(G2, al, be, ga, NR2)
        (alg, beg, gag), _, _ = member(ft, G1, sb, lam); sel = G1 >= S1
        r3 = {f'{rho:.0e}': bool(np.all(margin_single(G1[sel], alg[sel], beg[sel], gag[sel], KK * rho) > 0)) for rho in RHOS7}
        rep[ft][key] = dict(R1_min=float(r1.min()), R1_at_s=float(G2[np.argmin(r1)]), R1_pass=bool(r1.min() > 1e-3),
                            R2_min=float(r2.min()), R2_at_s=float(G2[np.argmin(r2)]), R2_pass=bool(r2.min() > 1e-3), R3_healthy=r3)
        out(f"   reported {ft} {key}: R1 (cells 8.0, 9.0, z 0.3 added) min {r1.min():+.3e} @ s {G2[np.argmin(r1)]:.4f} -> {'pass' if r1.min() > 1e-3 else 'FAIL'}; "
            f"R2 (P3core, rho {NR2[0] / KK:.2e}) min {r2.min():+.3e} -> {'pass' if r2.min() > 1e-3 else 'FAIL'}; R3 (NEON07 frozen densities) healthy at "
            + ','.join(k for k, v in r3.items() if v))
RES['reported_R'] = rep

# =====================================================================================================  P3: theorem T1 numeric conclusion
out('\n=== P3: theorem T1 (Lean NEON08.lean) ===')
t1 = {}
for ft in A0:
    sg = LIFT[ft]['s_g']; mu_min = MU_K * np.sqrt((SE - sg) / (SE - S1))
    t1[ft] = dict(mu_min_per_Mpc=mu_min * MPC, mu_lift1_per_Mpc=LIFT[ft]['mu_lift1'] * MPC, ratio=mu_min / LIFT[ft]['mu_lift1'], excludes=bool(mu_min > LIFT[ft]['mu_lift1']))
    out(f"T1 {ft}: concave mu_eff^2 with mu_eff(0.01) = mu_K and mu_eff(0.99) > 0 gives mu_eff(s_g) > {mu_min * MPC:.4e}/Mpc; "
        f"lifting needs < {LIFT[ft]['mu_lift1'] * MPC:.1f}/Mpc: ratio {mu_min / LIFT[ft]['mu_lift1']:.3e} -> excludes {t1[ft]['excludes']}")
# P3 hypothesis h3: the reference cusp makes every density visited: rho_ref(r) -> infinity as r -> 0 (1/y)
cusp = {ft: float(rho_ref(cell(ft, 10.45), np.array(1e-6 * cell(ft, 10.45)['rs'])) * 1e-6 * cell(ft, 10.45)['rs'] / cell(ft, 10.45)['rs'] / cell(ft, 10.45)['A']) for ft in A0}
flag('P3_h3_cusp', all(abs(v - 1) < 1e-5 for v in cusp.values()), f'rho_ref y / A -> 1 as y -> 0 (NFW 1/y cusp: unbounded): {cusp}')
RES['T1'] = t1
# T1 twin readings: under MT1 the n^2 coefficient is gone, so (h3) gives no constraint on m''; report whether a lifting
# family member is healthy at arbitrarily large density (N = 1e30 K rho_bg) in the twin
p3num = {}
for ft in A0:
    Nbig = KK * RHO_BG * 1e30
    ok_any = []
    for sb in SB:
        for lam in LAM:
            (al, be, ga), _, _ = member(ft, G2, sb, lam)
            if margin_interval(G2, al, be, ga, np.full_like(G2, Nbig)).min() > 1e-3: ok_any.append(f'sb{sb}_lam{lam}')
    p3num[ft] = ok_any
    out(f"P3 numeric (family C at N = 1e30 x K rho_bg at every s): healthy members {ft}: {ok_any}")
RES['P3_family_numeric'] = p3num

# =====================================================================================================  words
out('\n=== words ===')
KA_ALL = bool(RES['KA1'] and ka2 and ka3 and ka4 and ka5)
RES['KA_all'] = KA_ALL
words = {}
for ft in A0:
    w1 = 'A KEY EXISTS (CANDIDATE, explicit)' if passing[ft] else 'NOT EVALUABLE'
    w3 = 'NO KEY EXISTS (THEOREM, hypotheses named)' if t1[ft]['excludes'] else 'NOT EVALUABLE'
    words[ft] = dict(P1=w1, P3=w3)
RES['words_before_twin_and_lean_gates'] = words
out(f"known answers all pass: {KA_ALL}")
for ft, w in words.items():
    out(f"{ft}: P1 {w['P1']}; P3 {w['P3']}  (final words also need the twins to bite and Lean exit 0 / mutant exit 1)")
if MODE == 'MT1':
    bites = (not ka2) and (psi0_fail['canonical'] < 15)
    RES['MT1_bites'] = bool(bites); out(f"MT1 bites (KA2 table changed, psi = 0 failures {psi0_fail}): {bites}")
if MODE == 'MT2':
    allfail = all(not passing[ft] for ft in A0)
    bites = (not ka3) and all(k3[ft]['max_margin'] < 0 for ft in A0) and allfail
    RES['MT2_bites'] = bool(bites); out(f"MT2 bites (BBN key unhealthy everywhere: max margin {[k3[ft]['max_margin'] for ft in A0]}, every member fails {allfail}): {bites}")
RES['runtime_s'] = time.time() - T0
suffix = '' if MODE == 'main' else f'_{MODE}'
(HERE / f'neon08{suffix}.json').write_text(json.dumps(RES, indent=1, default=float))
(HERE / f'neon08{suffix}.out').write_text('\n'.join(LOG) + '\n')
out(f'done [{time.time() - T0:.0f} s]')
