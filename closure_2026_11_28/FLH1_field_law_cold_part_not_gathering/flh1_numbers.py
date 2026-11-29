#!/usr/bin/env python3
"""FLH1 numbers: the cold part's gathering inside R_k in the class C_u (phantom not the charge), both footings.

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Cold dark energy is a gravitating field component, never a particle.
Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Criteria: FROZEN_CRITERIA.md (sha in FROZEN_SHA256.txt).
Run:  nice -n 19 python3 flh1_numbers.py            -> flh1_numbers.out / .json
      nice -n 19 python3 flh1_numbers.py --mutate   -> flh1_numbers_MUTATE.out / .json  (MT1: Newton in the hydrostatic
                                                       potential; MT2: the law in the Newtonian test-shell bracket)
Reads (read only): RRG1 rrg1_budget.json (cells), KD1 kd1.json (background), FROZEN_CRITERIA.md (sha).
"""
import hashlib
import json
import math
import sys
import time
from pathlib import Path

from scipy.integrate import quad, solve_ivp

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
MUTATE = '--mutate' in sys.argv
T0 = time.time()
LOG = []


def out(s=''):
    LOG.append(s)
    print(s, flush=True)


# ---------------------------------------------------------------- SI constants (own set, not a0kit's)
G = 6.67430e-11
MSUN = 1.988409870698051e30
KPC = 3.0856775814913673e19
MPC = 1e3 * KPC
GYR = 3.15576e16
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
FLINE = {'canonical': 0.345, 'alt': 0.215}          # DEC1 [N19], beside
W1_Z3400, W1_BBN = 198.25, 8.89e6                   # per Mpc
WEB_MIN, KIDS_MAX_REC = 10.0, 0.063                 # census_A C56
G_U = G * MSUN * GYR ** 2 / MPC ** 3                # Mpc^3 Msun^-1 Gyr^-2

RES = {'lane': 'FLH1', 'script': 'flh1_numbers.py', 'mutate': MUTATE,
       'criteria_sha256': hashlib.sha256((HERE / 'FROZEN_CRITERIA.md').read_bytes()).hexdigest(),
       'header': 'kappa = 1/2 FITTED; not theory closed. Adopts nothing.'}
out('FLH1 numbers. ' + RES['header'] + (' MUTATE run.' if MUTATE else ''))
out(f"criteria sha256 {RES['criteria_sha256']}")

RR = json.load(open(REPO / 'closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.json'))['rows']
KD1 = json.load(open(REPO / 'closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json'))['footings']
MASSES, ZS, KS = ['9.4', '10.45', '11.5'], ['0.0', '0.3'], [2, 3]


def gamma_law(xx):
    """g / a0 for the a0 law of a point mass at x = r / r_M (g_N / a0 = 1 / x^2)."""
    gn = 1.0 / xx ** 2
    return 0.5 * (gn + math.sqrt(gn * gn + 4 * gn))


def gamma_newton(xx):
    return 1.0 / xx ** 2


def demand(xx):
    return (math.sqrt(1 + 4 * xx * xx) - 1) / 2


def rM_m(logMb, a0):
    return math.sqrt(G * 10 ** float(logMb) * MSUN / a0)


def J_hydro(xk, xref, gfun):
    """int_0^xk x^2 H(x) dx with H(x) = int_x^xref gamma: = xk^3/3 H(xk) + (1/3) int_0^xk x^3 gamma dx (x <= xref)."""
    Hk = quad(gfun, xk, xref, limit=400)[0] if xref > xk else 0.0
    tail = quad(lambda s: s ** 3 * gfun(s), 0.0, xk, limit=400)[0]
    return xk ** 3 / 3 * Hk + tail / 3


def Mc_over_Mb(mu_per_mpc, logMb, a0, R_kpc, Rref_kpc, gfun=gamma_law):
    """hydrostatic K(Q) cold mass inside R over M_b: (mu r_M)^2 J (L5: N = mu^2 (Phi_ref - Phi)/K)."""
    rM = rM_m(logMb, a0)
    J = J_hydro(R_kpc * KPC / rM, max(Rref_kpc, R_kpc) * KPC / rM, gfun)
    return (mu_per_mpc / MPC * rM) ** 2 * J


# ---------------------------------------------------------------- KA (SI) and KA4
ka = {}
rm = rM_m(10.45, A0['canonical']) / KPC
ka['SI_rM'] = dict(value=rm, record=6.48, ok=bool(abs(rm - 6.48) < 0.006))
out(f"SI check r_M(10.45, canonical) = sqrt(G M_b / a0) = {rm:.4f} kpc (TDK1 6.48): {'PASS' if ka['SI_rM']['ok'] else 'FAIL'}")
mx = 0.0
for key, r in RR.items():
    if key.split('|')[-1] in MASSES and key.split('|')[1][1:] in ZS:
        mx = max(mx, abs(demand(r['x_k']) / r['demand'] - 1))
ka['KA4'] = dict(max_rel=mx, ok=bool(mx < 1e-4))
out(f"KA4 demand = (sqrt(1 + 4 x_k^2) - 1)/2 vs RRG1 in 24 rows: max rel {mx:.1e} (line 1e-4): {'PASS' if ka['KA4']['ok'] else 'FAIL'}")
gka = gamma_newton if MUTATE else gamma_law          # MT1
ka1 = {}
for f, m, k, rec in (('canonical', '9.4', 2, 21.5), ('canonical', '10.45', 2, 10.8), ('alt', '9.4', 2, 21.6)):
    r = RR[f'{f}|z0.0|k{k}|{m}']
    unit = Mc_over_Mb(1.0, m, A0[f], r['R_k_kpc'], 1000.0, gka)
    mus = math.sqrt(r['demand'] / unit)
    ka1[f'{f}|{m}|k{k}'] = dict(mu_star=mus, record=rec, ok=bool(abs(mus / rec - 1) < 0.01))
ka['KA1'] = dict(rows=ka1, ok=bool(all(v['ok'] for v in ka1.values())))
out('KA1 CPF1 mu* (R_ref 1 Mpc): ' + '; '.join(f"{k} {v['mu_star']:.2f} vs {v['record']}" for k, v in ka1.items())
    + f" (1 %): {'PASS' if ka['KA1']['ok'] else 'FAIL'}")
ka2v = []
for R, rec in ((10, 0.00346), (30, 0.0184), (100, 0.127), (300, 0.647)):
    xx = R * KPC / rM_m(10.45, A0['canonical'])
    ka2v.append((R, Mc_over_Mb(3.71, '10.45', A0['canonical'], R, 1000.0, gka) / demand(xx), rec))
ka['KA2'] = dict(rows=ka2v, ok=bool(all(abs(v / rc - 1) < 0.02 for _, v, rc in ka2v)))
out('KA2 COL1 check (mu 3.71): ' + ' / '.join(f'{v:.4g}' for _, v, _ in ka2v) + ' vs 0.00346 / 0.0184 / 0.127 / 0.647 (2 %): '
    + ('PASS' if ka['KA2']['ok'] else 'FAIL'))


# ---------------------------------------------------------------- test shells (B1 Newton, B2 law)
class Bg:
    def __init__(self, f):
        s, b1 = KD1[f]['setting'], KD1[f]['B1']
        self.h = s['h']
        self.Om = (s['omega_b'] + s['omega_d']) / self.h ** 2
        self.Od = s['omega_d'] / self.h ** 2
        self.Or = b1['Omega_r']
        self.OL = 1 - self.Om - self.Or
        self.H0 = 100 * self.h * 1e3 / MPC * GYR
        self.rho_c0 = 3 * self.H0 ** 2 / (8 * math.pi * G_U)
        self.rho_c0_SI = 3 * (100 * self.h * 1e3 / MPC) ** 2 / (8 * math.pi * G)

    def H(self, a):
        return self.H0 * math.sqrt(self.Om / a ** 3 + self.Or / a ** 4 + self.OL)

    def addot(self, a):
        return -self.H0 ** 2 * (0.5 * self.Om / a ** 3 + self.Or / a ** 4 - self.OL)


def shell(bg, xx, Mb, a0_U, law, t_ramp, a_end, a_i=1 / 11.):
    r0 = a_i * xx

    def mb(tt):
        return Mb if t_ramp <= 0 else Mb * min(1.0, tt / t_ramp)

    def rhs(tt, y):
        a, r, vv = y
        gn = G_U * mb(tt) / r ** 2
        g = 0.5 * (gn + math.sqrt(gn * gn + 4 * gn * a0_U)) if law else gn
        return [a * bg.H(a), vv, -g + bg.addot(a) * r]

    def ev_turn(tt, y):
        return y[2]
    ev_turn.terminal, ev_turn.direction = True, -1

    def ev_end(tt, y):
        return y[0] - a_end
    ev_end.terminal, ev_end.direction = True, 1
    sol = solve_ivp(rhs, (0, 40.0), [a_i, r0, bg.H(a_i) * r0], method='DOP853', rtol=1e-10, atol=1e-14,
                    events=[ev_turn, ev_end])
    if len(sol.t_events[0]):
        return True, sol.y_events[0][0][1]
    return False, None


def x_bisect(cond, lo=1e-4, hi=50.0):
    if not cond(lo):
        return 0.0
    if cond(hi):
        return float('inf')
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        if cond(mid):
            lo = mid
        else:
            hi = mid
        if hi / lo - 1 < 1e-6:
            break
    return math.sqrt(lo * hi)


# KA3: SLR2a Q_ta with Newton (scale-free), canonical
bgc = Bg('canonical')
lawka = bool(MUTATE)                                  # MT2
ka3 = {}
for lab, tr, rec in (('ramp', 1.0, 1.1208), ('once', 0.0, 1.5835)):
    Mb = 1e11
    xt = x_bisect(lambda xx: shell(bgc, xx, Mb, A0['canonical'] * GYR ** 2 / MPC, lawka, tr, 1.0)[0])
    q = bgc.Od * bgc.rho_c0 * 4 * math.pi / 3 * xt ** 3 / Mb
    ka3[lab] = dict(Q_ta=q, record=rec, ok=bool(abs(q / rec - 1) < 2e-3))
ka['KA3'] = dict(rows=ka3, ok=bool(all(v['ok'] for v in ka3.values())))
out(f"KA3 SLR2a Q_ta/M_b (Newton, test field): ramp {ka3['ramp']['Q_ta']:.4f} vs 1.1208, at once {ka3['once']['Q_ta']:.4f} vs 1.5835 "
    f"(2e-3): {'PASS' if ka['KA3']['ok'] else 'FAIL'}")
RES['KA'] = ka
KA_OK = all(v['ok'] for v in ka.values())
out(f"known answers all pass: {KA_OK}")

# ---------------------------------------------------------------- M0 and M1 on the 12 cells per footing
cells = {}
for f in A0:
    bg = Bg(f)
    a0U = A0[f] * GYR ** 2 / MPC
    for z in ZS:
        a_end = 1 / (1 + float(z))
        for m in MASSES:
            Mb = 10 ** float(m)
            # B2 / B1 test shells: largest x turned by a_end with r_ta <= R_k (k 2, 3); also all turned
            tot = {}
            for lab, law in (('B2_law', True), ('B1_newton', False)):
                for rl, tr in (('ramp', 1.0), ('once', 0.0)):
                    xt = x_bisect(lambda xx: shell(bg, xx, Mb, a0U, law, tr, a_end)[0])
                    tot[f'{lab}|{rl}'] = bg.Od * bg.rho_c0 * 4 * math.pi / 3 * xt ** 3 / Mb
            for k in KS:
                r = RR[f'{f}|z{z}|k{k}|{m}']
                Rk, dem = r['R_k_kpc'], r['demand']
                rM = r['R_k_kpc'] / r['x_k']
                rta = r['x_ta'] * rM
                c = dict(R_k_kpc=Rk, r_M_kpc=rM, r_ta_kpc=rta, demand=dem, s_k=r['s_k'], C_R_k=r['C_R_k'])
                for lab, law in (('B2_law', True), ('B1_newton', False)):
                    for rl, tr in (('ramp', 1.0), ('once', 0.0)):
                        def cond(xx):
                            tu, rr = shell(bg, xx, Mb, a0U, law, tr, a_end)
                            return tu and rr * 1e3 <= Rk
                        xi = x_bisect(cond)
                        qin = bg.Od * bg.rho_c0 * 4 * math.pi / 3 * xi ** 3 / Mb
                        c[f'{lab}|{rl}'] = dict(Q_in_Rk=qin, ratio=qin / dem, Q_turned_total=tot[f'{lab}|{rl}'])
                # M1 hydrostatic
                for rlab, Rref in (('Rk', Rk), ('1Mpc', 1000.0), ('rta', rta)):
                    unit = Mc_over_Mb(1.0, m, A0[f], Rk, Rref)
                    c[f'M1|{rlab}'] = dict(unit_per_mu2=unit, mu_cap=math.sqrt(FLINE[f] * dem / unit),
                                          mu_star_fill=math.sqrt(dem / unit))
                rho_bar = bg.Od * bg.rho_c0 * (1 + float(z)) ** 3 * 1e-9      # Msun / kpc^3
                c['background_over_demand'] = rho_bar * 4 * math.pi / 3 * Rk ** 3 / Mb / dem
                cells[f'{f}|z{z}|k{k}|{m}'] = c
                out(f"[{f}] z{z} k{k} {m}: R_k {Rk:.1f} kpc demand {dem:.2f}; s_k {r['s_k']:.3f}; "
                    f"B2 law in R_k ramp/once {c['B2_law|ramp']['ratio']:.3f}/{c['B2_law|once']['ratio']:.3f} "
                    f"(turned total {c['B2_law|ramp']['Q_turned_total']:.2f}/{c['B2_law|once']['Q_turned_total']:.2f} M_b); "
                    f"B1 Newton in R_k {c['B1_newton|ramp']['ratio']:.4f}/{c['B1_newton|once']['ratio']:.4f}; "
                    f"M1 mu_cap (R_ref r_ta / 1 Mpc / R_k) {c['M1|rta']['mu_cap']:.2f} / {c['M1|1Mpc']['mu_cap']:.2f} / "
                    f"{c['M1|Rk']['mu_cap']:.2f} per Mpc; background {c['background_over_demand']:.2e} of demand")
RES['cells'] = cells

# ---------------------------------------------------------------- lines: forest, KiDS (own), window
lines = {}
for f in A0:
    bg = Bg(f)
    rho0 = bg.Od * bg.rho_c0_SI
    fr = {}
    for z, cs in ((2, 13.0), (2, 6.0), (3, 13.0), (3, 6.0)):
        fr[f'z{z}|cs{cs:g}'] = math.sqrt(4 * math.pi * G * rho0 * (1 + z) ** 3) / (cs * 1e3) * MPC
    kid = {}
    for R in (1000.0, 3000.0):
        unit = Mc_over_Mb(1.0, '10.45', A0[f], R, 2 * R)
        dm = demand(R * KPC / rM_m(10.45, A0[f]))
        kid[f'{R / 1000:g}Mpc'] = math.sqrt(0.122 * (1 + dm) / unit)
    capcells = [cells[k]['M1|rta']['mu_cap'] for k in cells if k.startswith(f + '|')]
    capRk = [cells[k]['M1|Rk']['mu_cap'] for k in cells if k.startswith(f + '|')]
    lower = max(W1_BBN, W1_Z3400, fr['z2|cs13'], WEB_MIN)
    upper = min(min(capcells), KIDS_MAX_REC, min(kid.values()))
    upper_noKids = min(capcells)
    upper_fav = min(capRk)
    lines[f] = dict(forest_mu_min=fr, kids_cap_own=kid, mu_cap_cells_rta=[min(capcells), max(capcells)],
                    mu_cap_cells_Rk=[min(capRk), max(capRk)], lower=lower, upper=upper,
                    window=bool(lower <= upper), gap_dex=math.log10(lower / upper),
                    gap_dex_forest_vs_cap=math.log10(fr['z2|cs13'] / upper_noKids),
                    gap_dex_forest_vs_cap_favourable=math.log10(fr['z2|cs13'] / upper_fav),
                    gap_dex_BBN_vs_cap=math.log10(W1_BBN / upper_noKids),
                    gap_dex_web_vs_kids=math.log10(WEB_MIN / KIDS_MAX_REC))
    L_ = lines[f]
    out(f"[{f}] forest mu_min (sqrt(4 pi G rho_c(z))/c_s): " + ', '.join(f'{k} {v:.1f}' for k, v in fr.items()) + ' per Mpc')
    out(f"[{f}] own KiDS cap (log M_b 10.45, R_ref 2R, <= 0.122 of the law's mass): " + ', '.join(f'{k} {v:.3f}' for k, v in kid.items())
        + f" per Mpc (record C56: {KIDS_MAX_REC})")
    out(f"[{f}] M1 mu_cap over 12 cells: R_ref r_ta {L_['mu_cap_cells_rta'][0]:.2f}-{L_['mu_cap_cells_rta'][1]:.2f}; "
        f"R_ref R_k {L_['mu_cap_cells_Rk'][0]:.2f}-{L_['mu_cap_cells_Rk'][1]:.2f} per Mpc")
    out(f"[{f}] constant-mu window: lower {lower:.3g} (W1 BBN) vs upper {upper:.3g}: {'WINDOW' if L_['window'] else 'EMPTY'}, "
        f"gap {L_['gap_dex']:+.2f} dex; forest vs cells {L_['gap_dex_forest_vs_cap']:+.2f} dex "
        f"(favourable zero point {L_['gap_dex_forest_vs_cap_favourable']:+.2f}); BBN vs cells {L_['gap_dex_BBN_vs_cap']:+.2f}; "
        f"web vs KiDS (record) {L_['gap_dex_web_vs_kids']:+.2f}")
RES['lines'] = lines

# ---------------------------------------------------------------- clusters (reported): log M_b 14, inside 1 Mpc, R_ref 3 Mpc
clu = {}
for f in A0:
    dm = demand(1000 * KPC / rM_m(14.0, A0[f]))
    for lab, mu_ in (('KiDS_record_0.063', KIDS_MAX_REC), ('min_cell_cap', lines[f]['mu_cap_cells_rta'][0]),
                     ('web_min_10', WEB_MIN)):
        add = Mc_over_Mb(mu_, '14.0', A0[f], 1000.0, 3000.0) / (1 + dm)
        clu[f'{f}|{lab}'] = dict(mu=mu_, added_fraction_of_law_mass=add, dex=math.log10(1 + add))
    out(f"[{f}] cluster log M_b 14 inside 1 Mpc (R_ref 3 Mpc): cold added at mu 0.063 / {lines[f]['mu_cap_cells_rta'][0]:.2f} / 10 = "
        + ' / '.join(f"{clu[f'{f}|{l}']['dex']:+.3f}" for l in ('KiDS_record_0.063', 'min_cell_cap', 'web_min_10'))
        + ' dex over the law (needed +0.4675 / +0.4345)')
RES['clusters'] = clu

# ---------------------------------------------------------------- grades
gr = {}
for f in A0:
    ks = [k for k in cells if k.startswith(f + '|')]
    s_pass = sum(cells[k]['s_k'] <= FLINE[f] for k in ks)
    b2r = sum(cells[k]['B2_law|ramp']['ratio'] <= FLINE[f] for k in ks)
    b2o = sum(cells[k]['B2_law|once']['ratio'] <= FLINE[f] for k in ks)
    gr[f] = dict(M0_ref_pass=f'{s_pass}/12', M0_B2_ramp_pass=f'{b2r}/12', M0_B2_once_pass=f'{b2o}/12',
                 M0_ref_range=[min(cells[k]['s_k'] for k in ks), max(cells[k]['s_k'] for k in ks)],
                 M0_B2_ramp_range=[min(cells[k]['B2_law|ramp']['ratio'] for k in ks), max(cells[k]['B2_law|ramp']['ratio'] for k in ks)],
                 M0_B2_once_range=[min(cells[k]['B2_law|once']['ratio'] for k in ks), max(cells[k]['B2_law|once']['ratio'] for k in ks)],
                 M0_B1_range=[min(cells[k]['B1_newton|once']['ratio'] for k in ks), max(cells[k]['B1_newton|once']['ratio'] for k in ks)],
                 M0_word='FAILS AT SPARC SHAPE' if s_pass == 0 else 'see cells',
                 M1_word=('WINDOW' if lines[f]['window'] else 'EMPTY (FAILS AT W1 and the forest against the SPARC-shape cap; '
                          'and at the web against KiDS)'))
    out(f"[{f}] GRADE M0 (dust-like): reference s_k {gr[f]['M0_ref_range'][0]:.3f}-{gr[f]['M0_ref_range'][1]:.3f}, passes the "
        f"{FLINE[f]} line in {gr[f]['M0_ref_pass']}; B2 law test field (lower bound) ramp {gr[f]['M0_B2_ramp_range'][0]:.3f}-"
        f"{gr[f]['M0_B2_ramp_range'][1]:.3f} ({gr[f]['M0_B2_ramp_pass']} pass), once {gr[f]['M0_B2_once_range'][0]:.3f}-"
        f"{gr[f]['M0_B2_once_range'][1]:.3f} ({gr[f]['M0_B2_once_pass']} pass); B1 Newton {gr[f]['M0_B1_range'][0]:.4f}-"
        f"{gr[f]['M0_B1_range'][1]:.4f}: {gr[f]['M0_word']}")
    out(f"[{f}] GRADE M1 (constant mu): {gr[f]['M1_word']}")
RES['grades'] = gr
RES['known_answers_ok'] = bool(KA_OK)
if MUTATE:
    RES['MT1_bites'] = bool(not ka['KA1']['ok'])
    RES['MT2_bites'] = bool(not ka['KA3']['ok'])
    out(f"MT1 (Newton in the hydrostatic potential): KA1 {'FAILS -> BITES' if RES['MT1_bites'] else 'passes -> does NOT bite'}; "
        f"MT2 (law in the B1 bracket): KA3 {'FAILS -> BITES' if RES['MT2_bites'] else 'passes -> does NOT bite'}")
RES['seconds'] = round(time.time() - T0, 1)
out(f"seconds {RES['seconds']}")
RES['log'] = LOG
stem = 'flh1_numbers_MUTATE' if MUTATE else 'flh1_numbers'
(HERE / f'{stem}.out').write_text('\n'.join(LOG) + '\n')
(HERE / f'{stem}.json').write_text(json.dumps(RES, indent=1))
