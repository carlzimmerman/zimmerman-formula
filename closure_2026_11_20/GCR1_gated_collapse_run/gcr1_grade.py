#!/usr/bin/env python3
"""GCR1 grading: stages S1-S4, labels per footing (raw / blend stiffness), frozen reading and A2 reading; MUTATE M1-M4.

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
Run: OMP_NUM_THREADS=1 nice -n 15 python3 gcr1_grade.py           -> gcr1_grade.out / gcr1_results.json
     OMP_NUM_THREADS=1 nice -n 15 python3 gcr1_grade.py --mutate  -> gcr1_grade_MUTATE.out / gcr1_results_MUTATE.json
"""
import json
import math
import sys
import time

import numpy as np

import gcr1_lib as L

T0 = time.time()
MUTATE = '--mutate' in sys.argv
STEM = 'gcr1_grade_MUTATE' if MUTATE else 'gcr1_grade'
log = L.Log(L.HERE / f'{STEM}.out')
log(f'GCR1 grading{" (MUTATE)" if MUTATE else ""}. {L.NOTE}')
KA = json.load(open(L.HERE / 'gcr1_ka.json'))
SEEDS = json.load(open(L.HERE / 'gcr1_seeds.json'))
FOOTS = ('canonical', 'alt')
BRS = ('raw', 'blend')
UB = L.U_BAND_LO
NEED60 = {'canonical': 59.49, 'alt': 59.50}
NEED_K = {10: 9.51, 30: 29.50}
DATA_ALL = {'canonical': 98.9, 'alt': 89.4}
DATA_LATE = {'canonical': 76.4, 'alt': 69.2}
H9 = {'canonical': (1.270, 0.207), 'alt': (1.161, 0.189)}
MU_KIDS = {'canonical': 1.00, 'alt': 0.765}
H8_LINE = {'canonical': 0.33, 'alt': 0.19}
FB = 0.091
C_KMS = 299792.458


def rn(f, zi, lM):
    return f'{f}_z{zi:g}_M{lM:g}'


RUNS = {(f, zi, lM): json.load(open(L.HERE / 'runs' / f'{rn(f, zi, lM)}.json'))
        for f in FOOTS for zi in L.ZIS for lM in L.MASSES}
res = {'note': L.NOTE, 'mutate': MUTATE}

# ---------------------------------------------------------------- A2 item 4: re-execution agrees with runs_first
dmax = 0.0
for k, o in RUNS.items():
    p = json.load(open(L.HERE / 'runs_first' / f'{rn(*k)}.json'))
    a, b = np.array(o['profile_Mcold']), np.array(p['profile_Mcold'])
    dmax = max(dmax, float(np.max(np.abs(a / np.maximum(b, 1e-300) - 1))), abs(o['steps'] - p['steps']),
               abs(o['first_fold']['Rxi_min'] / p['first_fold']['Rxi_min'] - 1),
               abs((o['fold_global_Rxi_min'] or 0) - (p['fold_global_Rxi_min'] or 0)))
res['reexecution_max_diff'] = dmax
log(f'A2 item 4: re-execution vs runs_first, max difference in shared outputs (profiles, steps, folds): {dmax:.1e}')

# ---------------------------------------------------------------- known answers
ka_ok = dict(KA1=all(v['ok'] for v in KA['KA1'].values()), KA3=all(v['ok'] for v in KA['KA3'].values()),
             KA4=KA['KA4']['ok'], KA5=KA['KA5']['ok'], KA2_mean=KA['KA2']['ok_mean_part'], KA2_slope=KA['KA2']['ok_slope_part'])
log(f'known answers: {ka_ok} (KA2 slope failed as frozen -> S4-2 and Y_10 read NO VERDICT, A1 c)')
res['KA'] = ka_ok


def run_U_all(o):
    """Largest coarse U on [3 eps, 60 r_M] over every check and snapshot; and the pre-fold maximum."""
    us = [max(s.get('Umax_rM_60rM_0.05', 0.0), s.get('Umax_3eps_rM_0.05', 0.0)) for s in o['snaps']]
    pf = o['prefold']
    return max(us + [pf['U'], pf.get('U_at_fold_state', 0.0)]), pf['U']


def run_Ag_all(o):
    ags = [s.get('Agmax_3eps_60rM_0.05', 0.0) for s in o['snaps']]
    pf = o['prefold']
    return max(ags + [pf['Ag'], pf.get('Ag_at_fold_state', 0.0)]), pf['Ag']


# KA6 as frozen (smallest frozen xi of the footing's raw window, 10^-2.1)
ka6 = {}
for k, o in RUNS.items():
    Uall, _ = run_U_all(o)
    Agall, _ = run_Ag_all(o)
    xi_min = 10 ** -2.1
    ka6[rn(*k)] = dict(Ag_max=Agall, u3_at_xi_min=(Uall / xi_min) ** 3,
                       ok=bool(Agall <= 1e-6 and (Uall / xi_min) ** 3 <= 1e-6))
res['KA6_frozen'] = ka6
log(f'KA6 as frozen: {sum(v["ok"] for v in ka6.values())} of {len(ka6)} runs pass (|A|/g max '
    f'{max(v["Ag_max"] for v in ka6.values()):.1e}; u^3 at xi_min {min(v["u3_at_xi_min"] for v in ka6.values()):.1e} to '
    f'{max(v["u3_at_xi_min"] for v in ka6.values()):.1e}) -> every graded run NO VERDICT under the frozen reading')


def cert(o, xi):
    """A2 reading: (prefold certified, whole run certified)."""
    Uall, Upf = run_U_all(o)
    Agall, Agpf = run_Ag_all(o)
    pre = (Upf / xi < UB) and Agpf <= 5e-8
    whole = (Uall / xi < UB) and Agall <= 5e-8
    return pre, whole


# KA7 scale freedom (for L1)
ka7 = {}
for f in FOOTS:
    for zi in L.ZIS:
        Mmin = 10 ** min(L.MASSES)
        s_lo = 3 * L.EPS / Mmin ** (1 / 3)
        s_hi = 60 * L.r_M(Mmin, f) / Mmin ** (1 / 3)
        sg = np.geomspace(s_lo * 1.01, s_hi, 40)
        ref = RUNS[(f, zi, 11.0)]
        Mr = 1e11
        y_ref = np.interp(np.log(sg * Mr ** (1 / 3)), np.log(ref['profile_r']), ref['profile_Mcold']) / Mr
        dev = 0.0
        for lM in L.MASSES:
            o = RUNS[(f, zi, lM)]
            M = 10 ** lM
            y = np.interp(np.log(sg * M ** (1 / 3)), np.log(o['profile_r']), o['profile_Mcold']) / M
            dev = max(dev, float(np.max(np.abs(y / y_ref - 1))))
        ka7[f'{f}|{zi:g}'] = dict(max_rel=dev, ok=bool(dev <= 0.02))
res['KA7'] = ka7
log(f'KA7 scale freedom (scaled M_cold profiles of the four masses, 3 eps to 60 r_M of the smallest): '
    + '; '.join(f'{k} {v["max_rel"]:.3f} {"PASS" if v["ok"] else "FAIL"}' for k, v in ka7.items()))


def Mc(o, r):
    return float(np.interp(math.log(r), np.log(o['profile_r']), o['profile_Mcold']))


def Y(f, zi, lM_obs, k, bracket):
    """Y_k = M_cold(< k r_M,obs)/M_b,obs; L0 / L2 from the run at lM_obs; L1 from the scale-free map of the nearest run."""
    Mo = 10 ** lM_obs
    R = k * L.r_M(Mo, f)
    if bracket in ('L0', 'L2'):
        return Mc(RUNS[(f, zi, lM_obs)], R) / Mo, (f, zi, lM_obs)
    Ms = Mo / FB
    lM1 = min(L.MASSES, key=lambda x: abs(x - math.log10(Ms)))
    M1 = 10 ** lM1
    Rm = R * (M1 / Ms) ** (1 / 3)
    return (Ms / M1) * Mc(RUNS[(f, zi, lM1)], Rm) / Mo, (f, zi, lM1)


# ---------------------------------------------------------------- per-run rows that do not depend on the bracket
def S1_0(o, xi, reading, planted=None):
    if planted is not None:                      # MUTATE M1: the SLR2a static state imposed inside 60 r_M
        f, Mb = planted
        rM = L.r_M(Mb, f)
        rr = np.geomspace(rM, 10 * rM, 200)
        u = L.rho_halo(rr, Mb, f) / (L.thresholds(f)['rho_d0'] * xi)
        return ('PASS', f'planted u min {u.min():.3g} >= 3') if u.min() >= 3 else ('NV', 'planted state below 3')
    if reading == 'frozen' and not ka6[o['name']]['ok']:
        return 'NV', 'KA6 (frozen) failed in this run'
    if reading == 'A2' and not cert(o, xi)[1]:
        return 'NV', 'not certified to z = 0 (a coarse band entry or |A|/g line, A2)'
    umax = max(s.get('Umax_rM_60rM_0.05', 0.0) for s in o['snaps']) / xi
    if umax < UB:
        return 'FAIL', f'u max on [r_M, 60 r_M] = {umax:.3g} < 0.874 at every snapshot: no held interior can start'
    umin10 = o['snaps'][-1].get('Umin_rM_10rM_0.05', 0.0) / xi
    if umin10 >= 3:
        return 'PASS', f'u >= 3 on [r_M, 10 r_M] at z = 0 (min {umin10:.3g})'
    return 'NV', f'u reaches {umax:.3g} but not >= 3 on [r_M, 10 r_M] (min {umin10:.3g}): gated h solve needed'


def S2_rows(o, xi, f, br, reading, m_mult=1.0):
    """Rows S2-1, S2-2, S2-3 in order; stops grading after the first FAIL (later rows reported as computed)."""
    rows = []
    killed = False
    pre, whole = cert(o, xi)
    frozen_ok = ka6[o['name']]['ok']
    # S2-1
    ff = o['first_fold']
    R1 = ff['Rxi_min'] / xi
    ok1, nb1, ub1 = L.band_test(f, R1, xi, br, m_mult)
    c1 = frozen_ok if reading == 'frozen' else pre
    w1 = ('PASS' if ok1 else 'FAIL') if c1 else 'NV'
    rows.append(dict(row='S2-1', word=w1, R=R1, n_unhealthy=nb1, u_first_bad=ub1, t_gyr=ff['t_since_start_gyr'],
                     z=ff['z'], r_c_kpc=ff['r_c'], computed_ok=ok1, certified=c1))
    killed = w1 == 'FAIL'
    # S2-2
    R2 = (o['fold_global_Rxi_min'] or ff['Rxi_min']) / xi
    ok2, nb2, _ = L.band_test(f, R2, xi, br, m_mult)
    c2 = frozen_ok if reading == 'frozen' else whole
    w2 = 'not graded (stage killed)' if killed else (('PASS' if ok2 else 'FAIL') if c2 else 'NV')
    rows.append(dict(row='S2-2', word=w2, R=R2, computed_ok=ok2, certified=c2))
    killed = killed or w2 == 'FAIL'
    # S2-3: the first snapshot with a coarse band entry
    entry = None
    for s in o['snaps']:
        pts = [p for p in s.get('S23_pts', []) if p[0] / xi >= UB]
        if pts:
            entry = (s, pts)
            break
    if entry is None:
        ok3, w3, det = True, 'PASS', 'no coarse band entry at any snapshot'
    else:
        s, pts = entry
        bad = 0
        for U, n in pts:
            uu = L.U_SWEEP[L.U_SWEEP <= U / xi]
            if len(uu) and not L.band_test(f, n / xi, xi, br, m_mult, u=uu)[0]:
                bad += 1
        ok3 = bad == 0
        w3 = 'PASS' if ok3 else 'FAIL'
        det = f'first entry z {s["z"]:.2f}: {len(pts)} points, {bad} unhealthy'
    c3 = frozen_ok if reading == 'frozen' else True
    w3 = 'not graded (stage killed)' if killed else (w3 if c3 else 'NV')
    rows.append(dict(row='S2-3', word=w3, detail=det, computed_ok=ok3))
    return rows


def combine(words):
    """Rows (in order) of one stage over masses -> stage outcome: FAIL (first row failing for some mass), else NV, else PASS."""
    return words


def stage_from_rows(per_mass_rows, row_names):
    """per_mass_rows: {lM: [(row, word, why), ...]} -> (outcome, row, detail)."""
    for rname in row_names:
        ws = {lM: next((w for (r, w, _) in rows if r == rname), None) for lM, rows in per_mass_rows.items()}
        if any(w == 'FAIL' for w in ws.values()):
            return 'FAIL', rname, [lM for lM, w in ws.items() if w == 'FAIL']
    for rname in row_names:
        ws = {lM: next((w for (r, w, _) in rows if r == rname), None) for lM, rows in per_mass_rows.items()}
        if any(w == 'NV' for w in ws.values()):
            return 'NV', rname, [lM for lM, w in ws.items() if w == 'NV']
    return 'PASS', None, []


# ---------------------------------------------------------------- S3 and S4 (xi-dependent only through certification)
def S3_outcome(f, xi, reading):
    rows = {}
    for lM in L.MASSES:
        best, cert_all = -1.0, True
        for zi in L.ZIS:
            for br in ('L0', 'L1', 'L2'):
                y, key = Y(f, zi, lM, 60, br)
                o = RUNS[key]
                c = ka6[o['name']]['ok'] if reading == 'frozen' else cert(o, xi)[1]
                if br == 'L1' and not ka7[f'{f}|{zi:g}']['ok']:
                    c = False
                if c:
                    best = max(best, y)
                else:
                    cert_all = False
        if best >= NEED60[f]:
            rows[lM] = 'PASS'
        elif cert_all:
            rows[lM] = 'FAIL'
        else:
            rows[lM] = 'NV'
    if any(w == 'FAIL' for w in rows.values()):
        return 'FAIL', 'S3-1', rows
    if any(w == 'NV' for w in rows.values()):
        return 'NV', 'S3-1', rows
    return 'PASS', None, rows          # S3-2 would be graded here; never reached in this lane (see output)


def S4_outcome(f):
    h4 = SEEDS['footings'][f]['H4_MET']
    if not h4:
        return 'FAIL', 'S4-1', 'H4 not met'
    return 'NV', 'S4-2', 'H4 MET; H8 rests on KA2 slope, failed as frozen (A1 c)'


# ---------------------------------------------------------------- labels
SCORE = {'PASS': 100}


def score(word, stage):
    if word == 'PASS':
        return 100
    if word == 'NV':
        return 50
    return 10 + stage


def label_for(f, br, reading, m_mult=1.0, planted=False):
    xi_out = {}
    for lx in L.LOGXI[(f, br)]:
        xi = 10 ** lx
        best = None
        for zi in L.ZIS:
            stages = []
            # S1
            pm = {}
            for lM in L.MASSES:
                o = RUNS[(f, zi, lM)]
                w, why = S1_0(o, xi, reading, planted=(f, 10 ** lM) if planted else None)
                pm[lM] = [('S1-0', w, why)]
            s1 = stage_from_rows(pm, ['S1-0'])
            if s1[0] == 'PASS':
                # S1-1..3 (reachable only under MUTATE M1)
                for lM in L.MASSES:
                    o = RUNS[(f, zi, lM)]
                    ag = o['Ag_ext'] or 0.0
                    RJ = o['n_ext_over_rhod0'] / xi
                    ok2 = L.band_test(f, RJ, xi, br, m_mult)[0]
                    pm[lM] += [('S1-1', 'PASS' if ag <= 0.01 else 'FAIL', f'|A|/g {ag:.1e}'),
                               ('S1-2', 'PASS' if ok2 else 'FAIL', f'R_J {RJ:.3g}'),
                               ('S1-3', 'PASS' if o['delta_ext_60_66rM'] <= 135 * xi - 1 else 'FAIL',
                                f'delta_ext {o["delta_ext_60_66rM"]:.3g} vs {135 * xi - 1:.3g}')]
                s1 = stage_from_rows(pm, ['S1-0', 'S1-1', 'S1-2', 'S1-3'])
            stages.append(('S1', s1))
            # S2
            pm2 = {}
            for lM in L.MASSES:
                rows = S2_rows(RUNS[(f, zi, lM)], xi, f, br, reading, m_mult)
                pm2[lM] = [(r['row'], r['word'], '') for r in rows]
            stages.append(('S2', stage_from_rows(pm2, ['S2-1', 'S2-2', 'S2-3'])))
            # S3, S4
            stages.append(('S3', S3_outcome(f, xi, reading)))
            stages.append(('S4', S4_outcome(f)))
            fails = [(i, nm, st) for i, (nm, st) in enumerate(stages) if st[0] == 'FAIL']
            nvs = [(i, nm, st) for i, (nm, st) in enumerate(stages) if st[0] == 'NV']
            if fails:
                i, nm, st = fails[0]
                word, sc = f'FAILS AT {nm} ({st[1]})', score('FAIL', i + 1)
            elif nvs:
                i, nm, st = nvs[0]
                word, sc = f'NO VERDICT ({nm}: {st[1]})', score('NV', i + 1)
            else:
                word, sc = 'PASSES S1-S4', 100
            cell = dict(zi=zi, word=word, score=sc, stages={nm: [st[0], st[1], str(st[2])] for nm, st in stages})
            if best is None or sc > best['score']:
                best = cell
        xi_out[f'{lx}'] = best
    top = max(xi_out.values(), key=lambda c: c['score'])
    return top['word'], xi_out


labels = {}
readings = ('frozen', 'A2')
if not MUTATE:
    for reading in readings:
        labels[reading] = {}
        for f in FOOTS:
            for br in BRS:
                w, xo = label_for(f, br, reading)
                labels[reading][f'{f}|{br}'] = dict(label=w, per_xi=xo)
                log(f'[{reading}] {f} {br}: F3C GATED COLLAPSE {w}; NOT ADOPTED | per log10 xi: '
                    + '; '.join(f'{lx}: {c["word"]} (z_i {c["zi"]:g})' for lx, c in xo.items()))
    res['labels'] = labels

    # ------------------------------------------------------------ detail tables (computed numbers)
    det = {}
    for f in FOOTS:
        th = L.thresholds(f)
        for zi in L.ZIS:
            for lM in L.MASSES:
                o = RUNS[(f, zi, lM)]
                Mb = 10 ** lM
                rM = L.r_M(Mb, f)
                ff = o['first_fold']
                d = dict(first_fold=dict(t_gyr=ff['t_since_start_gyr'], z=ff['z'], r_c=ff['r_c'], R_xi=ff['Rxi_min']),
                         fold_global_Rxi_min=o['fold_global_Rxi_min'], fold_count_max=o['fold_count_max'],
                         first_center=o['first_center'],
                         U_max_rM_60rM=max(s.get('Umax_rM_60rM_0.05', 0.0) for s in o['snaps']),
                         U_max_3eps_rM=max(s.get('Umax_3eps_rM_0.05', 0.0) for s in o['snaps']),
                         U_prefold=o['prefold']['U'], Ag_max=run_Ag_all(o)[0], ejected_cold_over_Mb=o['ejected_turned_cold_over_Mb'],
                         delta_ext=o['delta_ext_60_66rM'], r_ta_over_rM=o['r_ta_now'] / rM)
                if o['first_center']:
                    d['first_center']['R_xi_lower'] = (o['fd'] and o['first_center']['m_cold_min'] /
                                                        (4 * math.pi / 3 * th['mu'] ** -3) / th['rho_d0'])
                for k in (10, 30, 60):
                    d[f'Y{k}_L0'] = Y(f, zi, lM, k, 'L0')[0]
                    d[f'Y{k}_L1'] = Y(f, zi, lM, k, 'L1')[0]
                M60 = Mc(o, 60 * rM)
                d['fold_pol_share_60rM'] = o['fold_pol_charge_inside_60rM'] / M60
                d['standing_share_60rM'] = d['fold_pol_share_60rM']        # no held region (S1-0 never PASS)
                for R in (100.0, 300.0):
                    d[f'lens_dust_over_law_{R:g}kpc'] = Mc(o, R) / float(L.M_ph_law(R, Mb, f))
                Rd = 10 ** (-3.31 + 0.35 * lM)
                d['H8_f'] = {f'{kk}Rd': Mc(o, max(kk * Rd, 3 * L.EPS)) / Mb for kk in (2, 3, 4)}
                # conversion bound: dust density at k r_M against 135 xi rho_d0 (reported)
                for k in (10, 30, 60):
                    r1, r2 = k * rM * 0.95, k * rM * 1.05
                    n = (Mc(o, r2) - Mc(o, r1)) / (4 * math.pi / 3 * (r2 ** 3 - r1 ** 3))
                    d[f'n_over_rhod0_{k}rM'] = n / th['rho_d0']
                det[rn(f, zi, lM)] = d
    res['detail'] = det
    log('')
    log('S2-1 (first fold outside 3 eps): R_min x xi, z, r_c; band test needs R <= ~135 (raw)')
    for k, d in det.items():
        ff = d['first_fold']
        log(f'  {k}: R xi {ff["R_xi"]:.3e} at z {ff["z"]:.2f}, r_c {ff["r_c"]:.1f} kpc; global fold min R xi '
            f'{d["fold_global_Rxi_min"]:.3g} (max {d["fold_count_max"]} folds); first centre passage R xi >= '
            f'{d["first_center"]["R_xi_lower"]:.2e}')
    log('')
    log('S3 delivery Y = M_cold(< k r_M,obs)/M_b,obs at z 0 (L0 = L2; L1 F_b 0.091 removed after collapse)')
    for k, d in det.items():
        log(f'  {k}: Y10 {d["Y10_L0"]:.2f} / {d["Y10_L1"]:.2f}; Y30 {d["Y30_L0"]:.2f} / {d["Y30_L1"]:.2f}; '
            f'Y60 {d["Y60_L0"]:.2f} / {d["Y60_L1"]:.2f} (L0 / L1); standing share {d["standing_share_60rM"]:.1e}; '
            f'dust/law at 100 / 300 kpc {d["lens_dust_over_law_100kpc"]:.2f} / {d["lens_dust_over_law_300kpc"]:.2f}; '
            f'delta_ext {d["delta_ext"]:.2f}; r_ta {d["r_ta_over_rM"]:.1f} r_M; ejected {d["ejected_cold_over_Mb"]:.2e} M_b')
    best60 = {}
    for f in FOOTS:
        for lM in L.MASSES:
            vals = [(Y(f, zi, lM, 60, br)[0], zi, br) for zi in L.ZIS for br in ('L0', 'L1', 'L2')]
            best60[f'{f}|{lM}'] = max(vals)
    res['best_Y60'] = {k: dict(Y=v[0], zi=v[1], bracket=v[2]) for k, v in best60.items()}
    log('best Y60 over z_i and L0/L1/L2 per observed mass (need 59.49 / 59.50; data-normalized 98.9 / 89.4): '
        + '; '.join(f'{k} {v[0]:.2f} ({v[2]}, z_i {v[1]:g})' for k, v in best60.items()))
    log('')
    log('S4: H4 ' + '; '.join(f'{f} {"MET" if SEEDS["footings"][f]["H4_MET"] else "NOT MET"}' for f in FOOTS)
        + ' (gcr1_seeds.out). H8 computed f (NO VERDICT, A1 c): '
        + '; '.join(f'{k} ' + '/'.join(f'{v:.2f}' for v in d['H8_f'].values()) for k, d in det.items() if '_z10_' in k))
else:
    # ------------------------------------------------------------ MUTATE
    mres = {}
    # M1: planted held interior (J0 exterior kept) -> S1-0 must flip to PASS; S1-1..3 reported
    m1 = {}
    for f in FOOTS:
        for br in BRS:
            w, xo = label_for(f, br, 'A2', planted=True)
            s10 = {lx: c['stages']['S1'] for lx, c in xo.items()}
            m1[f'{f}|{br}'] = dict(label=w, S1=s10)
            log(f'M1 {f} {br}: S1 under the planted held interior: '
                + '; '.join(f'{lx}: {v[0]} {v[1] or ""}' for lx, v in s10.items()))
    flips1 = all(any(v['S1'][lx][0] == 'PASS' or v['S1'][lx][1] in ('S1-1', 'S1-2', 'S1-3') for lx in v['S1'])
                 for v in m1.values())
    mres['M1'] = dict(rows=m1, bites=bool(flips1))
    log(f'M1 bites (S1-0 flips to PASS on both footings): {flips1}')
    # M2: M1 with a held exterior (I0): S1-2 must FAIL at every xi
    m2 = {}
    allfail = True
    for f in FOOTS:
        th = L.thresholds(f)
        for br in BRS:
            for lx in L.LOGXI[(f, br)]:
                xi = 10 ** lx
                for lM in L.MASSES:
                    Mb = 10 ** lM
                    rJ = 60 * L.r_M(Mb, f)
                    Mtot = Mb * (math.sqrt(3600.25) + 0.5)
                    epsI = th['eps_bg'] + L.G * Mtot / rJ / C_KMS ** 2
                    RI = epsI / (xi * th['eps_bg'])
                    ok = L.band_test(f, RI, xi, br)[0]
                    m2[f'{f}|{br}|{lx}|{lM}'] = dict(R_I=RI, healthy=ok)
                    allfail &= not ok
    mres['M2'] = dict(rows=m2, bites=bool(allfail))
    log(f'M2 (held exterior I0): S1-2 fails at every xi, mass, footing, bracket: {allfail} '
        f'(R_I from {min(v["R_I"] for v in m2.values()):.2e} to {max(v["R_I"] for v in m2.values()):.2e})')
    # M3: stiffness x 1e40 -> S2-1 must flip to PASS on both footings
    m3 = {}
    flips3 = True
    for f in FOOTS:
        for br in BRS:
            for lx in L.LOGXI[(f, br)]:
                xi = 10 ** lx
                for zi in L.ZIS:
                    for lM in L.MASSES:
                        r0 = S2_rows(RUNS[(f, zi, lM)], xi, f, br, 'A2', m_mult=1e40)[0]
                        m3[f'{f}|{br}|{lx}|{zi:g}|{lM}'] = r0['computed_ok']
                        flips3 &= r0['computed_ok']
    mres['M3'] = dict(all_S2_1_healthy=bool(flips3), bites=bool(flips3))
    log(f'M3 (gamma_L x 1e40): S2-1 healthy at every xi, run, footing, bracket: {flips3}')
    # M4: self-gravity off
    ot = json.load(open(L.HERE / 'runs' / 'canonical_z10_M10.5_M4test.json'))
    op = RUNS[('canonical', 10.0, 10.5)]
    R60 = 60 * L.r_M(10 ** 10.5, 'canonical')
    yt, yp = Mc(ot, R60) / 10 ** 10.5, Mc(op, R60) / 10 ** 10.5
    mres['M4'] = dict(Y60_primary=yp, Y60_selfgrav_off=yt, ratio=yp / yt, bites=bool(yp / yt >= 1.5))
    log(f'M4 (self-gravity off, canonical 10.5, z_i 10): Y60 {yp:.2f} -> {yt:.2f} (x{yp / yt:.2f}; line x1.5): '
        f'bites {yp / yt >= 1.5}')
    res['MUTATE'] = mres
    res['mutate_all_bite'] = bool(all(v['bites'] for v in mres.values()))
    log(f'MUTATE all bite: {res["mutate_all_bite"]}')

res['runtime_s'] = time.time() - T0
log(f'runtime {res["runtime_s"]:.1f} s')
(L.HERE / ('gcr1_results_MUTATE.json' if MUTATE else 'gcr1_results.json')).write_text(json.dumps(res, indent=1, default=str))
