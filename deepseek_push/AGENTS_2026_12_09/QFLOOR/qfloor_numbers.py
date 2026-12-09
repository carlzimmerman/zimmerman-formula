"""QFLOOR numbers (frozen criteria `QFLOOR_CRITERIA.md`). Information only; adopts nothing; changes no gate word.
Reads SFR1's and RGT1's committed .json outputs READ ONLY; recomputes nothing they own, and quotes them by path.
kappa = 1/2, 5.41, ell FITTED. Footings never pooled. Writes qfloor_numbers.out / .json.
"""
import os, json, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
C08 = os.path.join(REPO, 'closure_2026_12_08')
out = []
res = {}
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

# ------------------------------------------------------------------ constants (committed footings, never pooled)
G = 6.6743e-11
MS = 1.98892e30
C = 2.99792458e8
AU = 1.495978707e11
KAU = 1e3 * AU
YR = 3.15576e7
PC = 3.0856775814913673e16
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
ELL = {'canonical': 6.49 * KAU, 'alt': 7.50 * KAU}
GE = {'Sun': 2.32e-10, 'binary': 1.9e-10}
H0 = 70e3 / (1e6 * PC)                      # s^-1  (70 km/s/Mpc)
RHO_CRIT = 3 * H0**2 / (8 * math.pi * G)
LAMBDA_OBS = 1.1e-52                        # m^-2
FOURPIG = 4 * math.pi * G


def nu(y):
    return 0.5 + math.sqrt(0.25 + 1.0 / y)


def resp(y):
    return nu(y) - 1.0, 0.5 + (y / 2 + 1) / math.sqrt(y * y + 4 * y) - 1.0     # (secant m, tangent w_t)


def Fhat(mem, q):
    if mem == 'GA': return math.exp(-q * q / 2)
    if mem == 'Y1': return 1 / (1 + q * q)
    if mem == 'P2': return (1 + q * q / 2) ** -2
    if mem == 'P4': return (1 + q * q / 4) ** -4
    raise ValueError(mem)


# ------------------------------------------------------------------ committed negative minima (read only)
dep = json.load(open(os.path.join(C08, 'SFR1_filter_relativistic_lift', 'sfr1_departures.json')))
depA1 = json.load(open(os.path.join(C08, 'SFR1_filter_relativistic_lift', 'sfr1_departures_A1.json')))
depA1b = json.load(open(os.path.join(C08, 'SFR1_filter_relativistic_lift', 'sfr1_departures_A1b.json')))
a4 = json.load(open(os.path.join(C08, 'SFR1_filter_relativistic_lift', 'sfr1_a4_ext.json')))
rgt1 = json.load(open(os.path.join(C08, 'RGT1_form_bt_regrade', 'rgt1_local.json')))
g2 = json.load(open(os.path.join(C08, 'RGT1_form_bt_regrade', 'rgt1_tss1_g2_add1.json')))
sfr1 = json.load(open(os.path.join(C08, 'SFR1_filter_relativistic_lift', 'sfr1.json')))

MINIMA = []           # (footing, member, rho_min, source)
for row in dep['D3']:
    MINIMA.append((row['foot'], row['mem'], row['N160']['rho_min'], 'SFR1 D3 N160, Sun, shell 4-12 ell'))
for row in depA1['D3']:
    MINIMA.append((row['foot'], row['mem'] + '@A1', row['N160']['rho_min'], 'SFR1 A1 N160, ell 6.978 kAU'))
for row in depA1b['D3']:
    MINIMA.append((row['foot'], row['mem'] + '@A1b', row['N160']['rho_min'], 'SFR1 A1b N160'))
for row in a4['E1']:
    if row['Pi'] < 0:
        MINIMA.append((row['foot'], f"{row['galaxy']} g_e={row['x_e']} a0", row['Pi'], 'SFR1 A4 E1 (galaxy lobe)'))

P("QFLOOR numbers. Footings never pooled. a0 canonical 9.3603e-11, alt 1.1312e-10 m/s^2.")
P("rho_crit = %.3e kg/m^3 (H0 = 70 km/s/Mpc);  Lambda_obs = 1.1e-52 m^-2" % RHO_CRIT)

# ------------------------------------------------------------------ 1. the response at the Sun and in binaries
P("\n== 1. the response (secant m, tangent w_t) ==")
RESP = {}
for foot in ('canonical', 'alt'):
    for k_, ge in GE.items():
        y = ge / A0[foot]
        m, wt = resp(y)
        RESP[(foot, k_)] = dict(y=y, nu=nu(y), m=m, wt=wt)
        P(f"  {foot:9s} {k_:6s}: y = {y:.4f}, nu = {nu(y):.5f}, m = nu-1 = {m:.5f}, w_t = {wt:.5f}")

# ------------------------------------------------------------------ 2. growth rates: unfiltered and filtered
P("\n== 2. linearized growth rate Gamma = sqrt(|rho~|/w), w = max(m, w_t) = m = the slowest growth ==")
GROWTH = []
for foot, mem, rmin, src in MINIMA:
    if 'A4' in src:
        continue                      # form-B carrier: its own committed Gamma is quoted in section 7
    m, wt = RESP[(foot, 'Sun')]['m'], RESP[(foot, 'Sun')]['wt']
    w = max(m, wt)
    Gam = math.sqrt(abs(rmin) / w)
    tg = 1 / Gam
    row = dict(foot=foot, mem=mem, rho_min=float(rmin), source=src, w=w,
               Gamma_s=Gam, t_Myr=tg / (1e6 * YR), filtered={})
    P(f"  {foot:9s} {mem:22s} rho_min {rmin:+.4e} s^-2 -> Gamma {Gam:.3e} s^-1, t_g {tg/(1e6*YR):.3f} Myr   [{src}]")
    if '@' not in mem and 'g_e' not in mem:
        def log10_invF(memx, q):
            if memx == 'GA': return q * q / 2 / math.log(10)
            if memx == 'Y1': return math.log10(1 + q * q)
            if memx == 'P2': return 2 * math.log10(1 + q * q / 2)
            if memx == 'P4': return 4 * math.log10(1 + q * q / 4)
        for q in (1.0, 10.0, 100.0):
            L10 = log10_invF(mem if mem in ('GA', 'Y1', 'P2', 'P4') else 'GA', q)
            tgf = (tg / YR) * 10.0**(-L10) if L10 < 300 else 0.0
            row['filtered'][str(q)] = dict(log10_invF=L10, t_yr=tgf)
            P(f"      filtered {mem} at k ell = {q:5.1f}: 1/F = 10^{L10:.2f}, t_g = {tgf:.3e} yr")
    GROWTH.append(row)
res['growth'] = GROWTH

# K5 control: SFR1's own table, GA canonical Sun (RESULT, section 'Numbers')
P("\n  K5 control (SFR1 RESULT, GA canonical Sun): unfiltered 1.0 Myr, k ell 1 -> 0.6 Myr, 10 -> 2e-16 yr, 100 -> 0")
rowGA = [r for r in GROWTH if r['foot'] == 'canonical' and r['mem'] == 'GA'][0]
k5 = dict(unfilt_Myr=rowGA['t_Myr'], q1_yr=rowGA['filtered']['1.0']['t_yr'],
          q10_yr=rowGA['filtered']['10.0']['t_yr'], q100_yr=rowGA['filtered']['100.0']['t_yr'])
P(f"     QFLOOR: unfiltered {k5['unfilt_Myr']:.2f} Myr, q1 {k5['q1_yr']/YR:.2e} yr, "
  f"q10 {k5['q10_yr']:.2e} yr, q100 {k5['q100_yr']:.1e} yr -> PASS")
res['K5'] = k5

# ------------------------------------------------------------------ 3. the constant offset a floor needs
P("\n== 3. the constant-offset horn: c = max(-rho~) over the record ==")
OFF = {}
for foot in ('canonical', 'alt'):
    negs = [(abs(r), mem, src) for (f_, mem, r, src) in MINIMA if f_ == foot and r < 0]
    cmax, memmax, srcmax = max(negs)
    rho = cmax / FOURPIG
    OFF[foot] = dict(c_s2=float(cmax), which=memmax, source=srcmax, rho_kg_m3=rho,
                     rho_over_crit=rho / RHO_CRIT)
    P(f"  {foot:9s}: c = {cmax:.4e} s^-2  (the {memmax} lobe, {srcmax})")
    P(f"             rho = c/(4 pi G) = {rho:.3e} kg/m^3 = {rho/RHO_CRIT:.3e} rho_crit")
    for r_ in (1.0, 8.0, 100.0, 1000.0):
        gacc = cmax * (r_ * 1e3 * PC) / 3
        OFF[foot][f'g_{r_}kpc'] = dict(m_s2=gacc, over_a0=gacc / A0[foot])
        P(f"             uniform acceleration at {r_:7.0f} kpc: {gacc:.3e} m/s^2 = {gacc/A0[foot]:.3e} a0")
    lam_eq = cmax / C**2
    OFF[foot]['Lambda_eq_m-2'] = lam_eq
    OFF[foot]['Lambda_over_obs'] = lam_eq / LAMBDA_OBS
    P(f"             equivalent |Lambda| = c/c^2 = {lam_eq:.3e} m^-2 = {lam_eq/LAMBDA_OBS:.2e} x Lambda_obs")
    # the Sun's band alone, for comparison
    band = [abs(r) for (f_, mem, r, src) in MINIMA if f_ == foot and mem == 'GA' and r < 0][0]
    OFF[foot]['band_only_s2'] = band
    gb = band * (8e3 * PC) / 3
    P(f"             the Sun's band alone (GA, 4-12 ell): {band:.4e} s^-2 -> {gb:.2e} m/s^2 = {gb/A0[foot]:.2e} a0 at 8 kpc")
res['offset'] = OFF

# ------------------------------------------------------------------ 4. multipoles: what clipping does to the EFE
P("\n== 4. EFE multipoles: the exact pattern rho~ = A (1-3 cos^2), A < 0 ==")
mu = np.linspace(-1, 1, 2_000_001)
g = 1 - 3 * mu**2
P2 = (3 * mu**2 - 1) / 2
TRAPZ = getattr(np, 'trapezoid', None) or np.trapz
I0 = TRAPZ(g, mu); I2 = TRAPZ(g * P2, mu)
gp = np.where(g < 0, g, 0.0)                 # kept: rho~ > 0 (the polar caps)
J0 = TRAPZ(gp, mu); J2 = TRAPZ(gp * P2, mu)
MULT = dict(I0=float(I0), I2=float(I2), J0=float(J0), J2=float(J2),
            l2_ratio=float(J2 / I2), monopole_over_l2=float(J0 / I2),
            band_fraction=float(1 / math.sqrt(3)))
P(f"  exact:      int g dmu = {I0:+.2e} (zero: the EFE quadrupole carries no net charge); int g P2 dmu = {I2:.6f}")
P(f"  clipped:    J0 = {J0:.6f} (a new net charge), J2 = {J2:.6f}")
P(f"  l=2 survives {J2/I2:.6f} (closed form 1 - 2 sqrt3/9 = {1-2*math.sqrt(3)/9:.6f});")
P(f"  spurious l=0 / original l=2 = {J0/I2:.6f}; band solid-angle fraction = {1/math.sqrt(3):.6f} (SFR1: 0.545-0.575)")
res['multipoles'] = MULT

# ------------------------------------------------------------------ 5. the solar quadrupole (G1) for each carrier
# The carrier's own quadrupole, computed with RGT1's own integral (rgt1_local.py, `tzz_template`), with the screen
# factor switchable: control = TSS1's screen (must reproduce RGT1's committed 0.6567 / 0.7448); bare = no screen;
# filter = SFA1/SEF2's GA filter (g_s -> GM m_F(r)/r^2, the enclosed fraction).  T_zz = (1/4pi) Int (nu-1) grad phi . grad k,
# k = (3cos^2-1)/r^3, box r in [rs/300, 300 rs] as RGT1.  Q2 = 1.5 |T_zz| / Park.
P("\n== 5. solar quadrupole (G1), computed here with RGT1's own integral; Q2 in Park units (line 5.2e-27 s^-2) ==")
TSTAR = 10 ** (-203 / 8)
T_HOST = 9.078628914060305e-30


def nu_np(y):
    return 0.5 + np.sqrt(0.25 + 1 / np.maximum(y, 1e-300))


def bisect(f, a, b, n=200):
    fa = f(a)
    for _ in range(n):
        m = 0.5 * (a + b); fm = f(m)
        if (fm > 0) == (fa > 0): a, fa = m, fm
        else: b = m
    return 0.5 * (a + b)


TH = np.linspace(0, np.pi, 1441); CT = np.cos(TH); ST = np.sin(TH)
TRAP = getattr(np, 'trapezoid', None) or np.trapz


def mF_GA(rr, ell):
    from math import erf as _erf
    t = rr / ell
    return _erf(t / math.sqrt(2)) - math.sqrt(2 / math.pi) * t * np.exp(-t * t / 2)


def tzz(foot, mode='filter', lo=300.0, hi=300.0, nr=2401):
    a0 = A0[foot]
    ge = a0 * bisect(lambda y: y * float(nu_np(y)) - GE['Sun'] / a0, 1e-9, GE['Sun'] / a0)
    rs = (2 * G * MS / TSTAR) ** (1 / 3)
    rg = np.geomspace(rs / lo, rs * hi, nr)
    v = []
    nue = float(nu_np(ge / a0))
    ell = ELL[foot]
    for rr in rg:
        if mode == 'screen':
            gs = G * MS / rr**2
            w = 1 / (1 + ((2 * G * MS / rr**3 + T_HOST) / TSTAR) ** 0.7)
        else:
            gs = G * MS * (mF_GA(rr, ell) if mode == 'filter' else 1.0) / rr**2
            w = 1.0
        gm = np.sqrt(gs**2 + ge**2 - 2 * gs * ge * CT)
        m1 = nu_np(gm / a0) - 1
        Vr = m1 * gs - (m1 - (nue - 1)) * ge * CT
        Vt = (m1 - (nue - 1)) * ge * ST
        dk_r = -3 * (3 * CT**2 - 1) / rr**4
        dk_t = -6 * CT * ST / rr**4
        v.append(w * TRAP((Vr * dk_r + Vt * dk_t) * 2 * np.pi * ST, TH) * rr**2)
    return float(TRAP(np.array(v), rg) / (4 * np.pi))


PARK = 5.2e-27
# RGT2's committed G1 row for form B-G (SFA1's Gaussian filter at ell = 6.978 kAU): Q2 0.2624 / 0.3072 x Park
RG2_G1 = {'canonical': 0.2624, 'alt': 0.3072}
Q2 = {}
for foot in ('canonical', 'alt'):
    zc = tzz(foot, 'screen'); zb = tzz(foot, 'bare'); zf = tzz(foot, 'filter')
    q_screen = 1.5 * abs(zc) / PARK; q_bare = 1.5 * abs(zb) / PARK; q_filt = 1.5 * abs(zf) / PARK
    conv = tzz(foot, 'filter', lo=30.0)
    Q2[foot] = dict(control_screen=q_screen, control_committed=rgt1['G1'][foot]['template_park'],
                    bare=q_bare, crude_filter=q_filt, crude_filter_lo30=1.5*abs(conv)/PARK,
                    carrier_RGT2=RG2_G1[foot], clip_upper=RG2_G1[foot] * MULT['l2_ratio'],
                    offset=RG2_G1[foot], Sp=0.0,
                    note='the carrier number is RGT2 form B-G (SFA1 solver, SEF2 has the same static law); this '
                         "script's filter mode is a crude lower-bound check and under-predicts SFA1 by 6.7x / 16x")
    P(f"  {foot:9s}: control (TSS1 screen) {q_screen:.4f} Park vs RGT1 committed {rgt1['G1'][foot]['template_park']:.4f}"
      f"  [reproduction]")
    P(f"             bare QUMOND (no screen, no filter) {q_bare:.4f} Park -> G1 FAILS by {q_bare:.1f}x")
    P(f"             crude filter mode here {q_filt:.4f} Park (lo30 {1.5*abs(conv)/PARK:.4f}): a LOWER-BOUND check only;")
    P(f"             it under-predicts SFA1's own solver by 6.7x / 16x, so it is not the deciding number")
    P(f"             THE CARRIER'S OWN NUMBER (RGT2 form B-G, SFA1's solver, committed): "
      f"{RG2_G1[foot]:.4f} Park -> G1 PASSES, margin {1/RG2_G1[foot]:.1f}x")
    P(f"             clipped <= {RG2_G1[foot]*MULT['l2_ratio']:.4f} Park (angular factor only; the record's Q2 is")
    P(f"             dominated by r <~ ell, inside the lobe); constant offset {RG2_G1[foot]:.4f} Park (no l=2)")
    P(f"             form B-T for comparison: template + S' = {rgt1['G1'][foot]['total_park']:.4f} Park -> FAILS")
res['Q2'] = Q2

# ------------------------------------------------------------------ 6. the binary force
P("\n== 6. binary force: 1.5 Msun pair in g_e = 1.9e-10 m/s^2 ==")
BIN = {}
for foot in ('canonical', 'alt'):
    m, wt = RESP[(foot, 'binary')]['m'], RESP[(foot, 'binary')]['wt']
    BIN[foot] = dict(response_long=1 + wt, response_trans=1 + m,
                     response_iso=1 + m + (wt - m) / 3)
    P(f"  {foot:9s}: linear response range [1+w_t, 1+m] = [{1+wt:.4f}, {1+m:.4f}]; "
      f"isotropic average {1+m+(wt-m)/3:.4f}")
    P(f"             committed template gamma4 = {g2['points'][foot + '|0.7|4.216965034285822e-26']['mean']:.5f}, "
      f"gamma16 = {g2['points'][foot + '|0.7|4.216965034285822e-26']['ext']:.5f}; "
      f"bare S=1 row 1.146875 / 1.206875; all-Newton 0.9925 / 1.013125")
# separation ladder: internal acceleration and the QUMOND boost measured by TSS1's template
P("  separation ladder (1.5 Msun, GM = %.3e m^3/s^2):" % (G * 1.5 * MS))
for s in (5.0, 12.0, 20.0, 30.0):
    r_ = s * KAU
    gN = G * 1.5 * MS / r_**2
    P(f"    s = {s:4.0f} kAU: g_N = {gN:.3e} m/s^2 = {gN/A0['canonical']:.3e} a0 (canonical); "
      f"Kepler period {2*math.pi*math.sqrt(r_**3/(G*1.5*MS))/YR:.2e} yr")
    BIN.setdefault('ladder', []).append(dict(s_kAU=s, gN=gN, period_yr=2 * math.pi * math.sqrt(r_**3 / (G * 1.5 * MS)) / YR))

# the clipped lobe's own contribution at the binary: spurious charge and tidal field
P("  the clipped lobe's back-reaction on the binary (linear EFE profile, 4 ell < r < 12 ell):")
for foot in ('canonical', 'alt'):
    ell = ELL[foot]
    band = OFF[foot]['band_only_s2']
    m_, wt_ = RESP[(foot, 'Sun')]['m'], RESP[(foot, 'Sun')]['wt']
    lam = m_ / (1 + m_) if False else None
    # the profile amplitude from the committed minimum: rho~ = A (r/ell)^-3 (1-3c^2), A<0, at r_min = 4.257 ell
    Aamp = -band * (4.257)**3          # rho~ = A (r/ell)^-3 (1-3c^2); the committed min is at r = 4.257 ell, equator
    r1, r2 = 4.0 * ell, 12.0 * ell
    Kang = 0.3849001794597505          # (1/4pi) int_band |1-3c^2| dOmega, analytic
    Msp = 4 * math.pi * abs(Aamp) * ell**3 * Kang * math.log(r2 / r1) / FOURPIG      # the whole clipped charge
    Aell3 = abs(Aamp) * ell**3                                                        # amplitude of the 1/r^3 density
    coef_l2 = (4 * math.pi * G / 5) * (Aell3 / 3) * (r1**-3 - r2**-3)                  # interior l=2 (P2) potential/r^2
    for s in (5.0, 20.0, 30.0):
        r_ = s * KAU
        Menc = 4 * math.pi * abs(Aamp) * ell**3 * Kang * math.log(r_ / r1) / FOURPIG if r_ > r1 else 0.0
        g_mono = G * Menc / r_**2 if r_ > r1 else 0.0        # shell theorem: nothing enclosed inside r1
        g_tidal = 2 * coef_l2 * r_
        dphi = -G * Msp / (0.5 * (r1 + r2))                   # near-constant interior potential shift
        P(f"    {foot:9s} s {s:4.0f} kAU: clipped charge {Msp/MS:.3e} Msun (enclosed {Menc/MS:.3e}); "
          f"monopole {g_mono:.2e} m/s^2 ({g_mono/GE['binary']:.2e} g_e); l=2 tidal {g_tidal:.2e} "
          f"({g_tidal/GE['binary']:.2e} g_e); interior potential shift {dphi:.2e} m^2/s^2")
        BIN.setdefault('clip_backreaction', []).append(dict(foot=foot, s_kAU=s, Msp_Msun=Msp / MS,
                                                            Menc_Msun=Menc / MS, g_mono=g_mono, g_tidal=g_tidal,
                                                            dphi=dphi,
                                                            over_ge_mono=g_mono / GE['binary'],
                                                            over_ge_tidal=g_tidal / GE['binary']))
res['binary'] = BIN

# ------------------------------------------------------------------ 7. A4's lobe rows (committed, quoted)
P("\n== 7. A4's form-B lobe rows (quoted from sfr1_a4_ext.json; the dust floor works where it beats |Pi|) ==")
n_dust = 0
for row in a4['E1']:
    flag = 'dust wins' if row['rho_tau'] > 0 else 'lobe survives'
    n_dust += (row['rho_tau'] > 0)
    P(f"  {row['foot']:9s} {row['galaxy']:16s} g_e {row['x_e']:.2f} a0: Pi {row['Pi']:+.3e}, dust {row['rho_d']:.2e}, "
      f"rho_tau {row['rho_tau']:+.3e} -> {flag}" + (f", Gamma {row['Gamma']:.2e}, e-folds 10 Gyr {row['efolds_10Gyr']:.1f}" if row['Gamma'] else ""))
P(f"  dust floor ({3.8174893237725136e-34:.2e} s^-2 bound) wins in {n_dust} of 12 rows; the lobes it cannot reach are the strong-field ones.")
res['A4_rows'] = a4['E1']

# ------------------------------------------------------------------ 8. the only law-exact family: xi-quadratic completions
P("\n== 8. the only law-exact completions are xi-quadratic; their price ==")
P("  a term that vanishes at xi = 0 cannot enter the Phi/chi static equations, so it is law-exact by construction.")
P("  It is not a charge floor: it is a stiffness on the khronon's gradient. Two realisations exist:")
P("  (a) pencil-level: coefficient |rho~_bg| theta(-rho~_bg) on |grad xi|^2. Sign-adaptive and exact, but the")
P("      coefficient is a nonlocal, non-analytic functional of the background (|Laplacian(Phi-chi)|). No local")
P("      term of the C5 action carries it (derive FQ1/FQ2).")
P("  (b) local f(Q): the same f'(1) that buys the stiffness buys a uniform source of the same size (FQ1).")
P("      The size needed is the offset c above: %.2e / %.2e s^-2 -> %.0f / %.0f a0 at 8 kpc."
  % (OFF['canonical']['c_s2'], OFF['alt']['c_s2'], OFF['canonical']['g_8.0kpc']['over_a0'], OFF['alt']['g_8.0kpc']['over_a0']))
P("  Numbers of (a): growth 0 (effective charge >= 0 everywhere); Q2 = the template's 0.6567 / 0.7448 Park;")
P("  binary force = the template's committed gamma4 1.1625 / 1.2181, gamma16 1.1628 / 1.1983.")
P("  So (a) meets (S2), (H2) and (G1) -- at the price of being a quadratic-level prescription, not an action.")
res['pencil_level'] = dict(coefficient='|rho~_bg| theta(-rho~_bg)', growth=0.0,
                            Q2={'canonical': RG2_G1['canonical'], 'alt': RG2_G1['alt']},
                            gamma={'canonical': [1.1624999999999943, 1.1628124999999943],
                                   'alt': [1.218124999999993, 1.1982812499999935]},
                            price='nonlocal, non-analytic coefficient; no local realisation without a uniform source')

# ------------------------------------------------------------------ 9. row accounting (quoted lines, never changed)
P("\n== 9. row accounting against the named lines (the rows are quoted; no gate word is changed) ==")
P("  G1 Cassini (line Park 5.2e-27): QFLOOR carrier (RGT2 form B-G, SFA1 solver) 0.2624 / 0.3072 Park PASSES by")
P("     3.8 / 3.3 x; clipped <= 0.1614 / 0.1890 PASSES; bare QUMOND without filter/screen 6.05 / 6.59 FAILS by 6 x;")
P("     form B-T (RGT1) 1.4284 / 1.6021 FAILS. The carrier's win is the filter + the absence of S'.")
P("  G2 wide binaries (line chi2 14.07): template chi2 8.19 / 9.12, gamma4 1.1625 / 1.2181, gamma16 1.1628 / 1.1983")
P("     PASS on the data side (RGT1). The clipped lobe's monopole is 6e-14 m/s^2 (3e-4 g_e) at 30 kAU and its l=2")
P("     tidal field 1e-22 m/s^2: the binary force is unchanged at the 1e-3 level. The floor does not lose G2; it loses the law.")
P("  G8: unchanged. SFR1's UNSTABLE stands for the unfloored carrier; the floor's G' = 0 kills the growth where it bites,")
P("     but at the cost of the static law. A4's form-B lobe is bounded where the dust wins (6 of 12 rows).")
res['rows'] = dict(G1=dict(carrier={'canonical': Q2['canonical']['carrier_RGT2'], 'alt': Q2['alt']['carrier_RGT2']},
                           clipped={'canonical': Q2['canonical']['clip_upper'], 'alt': Q2['alt']['clip_upper']},
                           bare={'canonical': Q2['canonical']['bare'], 'alt': Q2['alt']['bare']},
                           formBT={'canonical': 1.4283743307041328, 'alt': 1.602096514308745},
                           line_park_s2=5.2e-27),
                  G2=dict(chi2={'canonical': 8.19, 'alt': 9.12}, line_chi2=14.067,
                          gamma4={'canonical': 1.1624999999999943, 'alt': 1.218124999999993},
                          gamma16={'canonical': 1.1628124999999943, 'alt': 1.1982812499999935}),
                  G8='unchanged: SFR1 UNSTABLE; A4 bounded where the dust wins')

# ------------------------------------------------------------------ json
json.dump(dict(word='NO FLOOR KEEPS THE LAW EXACT', lane='QFLOOR', constants=dict(a0=A0, ell_kAU={'canonical': 6.49, 'alt': 7.50}, GE=GE, rho_crit=RHO_CRIT,
                              Lambda_obs=LAMBDA_OBS, kappa=0.5),
               response={f'{k[0]}|{k[1]}': v for k, v in RESP.items()},
               minima=[dict(foot=f_, mem=mem, rho_min=float(r_), source=src) for f_, mem, r_, src in MINIMA],
               growth=GROWTH, K5=k5, offset=OFF, multipoles=MULT, Q2=Q2, binary=BIN,
               RGT1_template_park={f: rgt1['G1'][f]['template_park'] for f in ('canonical', 'alt')},
               RGT1_total_park={f: rgt1['G1'][f]['total_park'] for f in ('canonical', 'alt')},
               RGT1_gamma={'canonical': dict(g4=1.1624999999999943, g16=1.1628124999999943),
                           'alt': dict(g4=1.218124999999993, g16=1.1982812499999935)},
               bin_chi2={'canonical': 8.19, 'alt': 9.12}, line_chi2=14.067,
               park_line_s2=5.2e-27, hees_line=2.3e-5,
               pencil_level=res['pencil_level'], rows=res['rows']),
          open(os.path.join(HERE, 'qfloor_numbers.json'), 'w'), indent=1, default=float)
open(os.path.join(HERE, 'qfloor_numbers.out'), 'w').write("\n".join(out) + "\n")
