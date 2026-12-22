"""MBF10: collect the run records of this folder into tables and apply A3's words as CANDIDATES 6-7 make them precise.

Reads only this folder's mbf10_dyn_*.json and mbf10_mutate_*.json (never partial records). Writes mbf10_tables.out/.json.
"""
import glob
import json
import numpy as np

YR = 3.15576e7
AU = 1.495978707e11
PC = 3.0856775814913673e16
# MBF6 record (RESULT.md and mbf6_tables.out), released from rest, for the lead's comparison (not used in any word)
MBF6 = {('WB', 'canonical', 'MS'): dict(f=0.2246, t_T=10.0, r_s='4.871 kAU', strip_kyr=212.7, t90_kyr=387.8),
        ('WB', 'alt', 'MS'): dict(f=0.2306, t_T=10.0, r_s='4.431 kAU', strip_kyr=217.0, t90_kyr=390.7),
        ('WB', 'canonical', 'SSHJ'): dict(f=0.1662, t_T=6.0, r_s='3.636 kAU', strip_kyr=187.6, t90_kyr=337.7),
        ('WB', 'alt', 'SSHJ'): dict(f=0.1700, t_T=6.0, r_s='3.828 kAU', strip_kyr=188.8, t90_kyr=358.1),
        ('PAL4', 'canonical', 'MS'): dict(f=-0.0017, t_T=100.0, r_s='1.148 pc', strip_kyr=49025.8, t90_kyr=76709.4,
                                          f30=0.5486),
        ('PAL4', 'alt', 'MS'): dict(f=-0.0019, t_T=100.0, r_s='1.044 pc', strip_kyr=46925.9, t90_kyr=64349.5,
                                    f30=0.5677),
        ('PAL4', 'canonical', 'SSHJ'): dict(f=-0.0018, t_T=100.0, r_s='1.148 pc', strip_kyr=39016.2, t90_kyr=67886.7,
                                            f30=0.5404),
        ('PAL4', 'alt', 'SSHJ'): dict(f=-0.0019, t_T=100.0, r_s='1.044 pc', strip_kyr=37122.0, t90_kyr=68733.2,
                                      f30=0.6186)}
GAMMA_STATIC = {'canonical': (1.1614, 1.1814), 'alt': (1.1917, 1.2267)}
DR4 = {'canonical': (1.1375, 0.0475), 'alt': (1.1575, 0.0487)}


def interp_hist(H, key, k, t):
    ts = np.array([h['t'] for h in H]); v = np.array([h[key][k] for h in H])
    return float(np.interp(t, ts, v))


def first_below(H, key, k, thr=0.5):
    ts = np.array([h['t'] for h in H]); v = np.array([h[key][k] for h in H])
    i = np.nonzero(v < thr)[0]
    if not i.size:
        return None
    i = i[0]
    if i == 0:
        return 0.0
    return float(ts[i - 1] + (v[i - 1] - thr) / (v[i - 1] - v[i]) * (ts[i] - ts[i - 1]))


def t90(H, key, k):
    ts = np.array([h['t'] for h in H]); v = np.array([h[key][k] for h in H])
    tot = abs(v[0] - v[-1])
    if tot < 1e-3:
        return 0.0
    bad = np.nonzero(np.abs(v - v[-1]) > 0.1 * tot)[0]
    return float(ts[bad[-1] + 1]) if bad.size else 0.0


def unit(d):
    return (d['rM_m'] / (1e3 * AU), 'kAU') if d['system'] == 'WB' else (d['rM_m'] / PC, 'pc')


runs = {}
for f in sorted(glob.glob('mbf10_dyn_*.json')) + sorted(glob.glob('mbf10_mutate_*.json')):
    if f.endswith('_partial.json'):
        continue
    d = json.load(open(f))
    runs[d['name']] = d

# my plunge t_f from S-REL MS (first time f_EFE at the graded radius < 0.5)
tf_mine = {}
for n, d in runs.items():
    if d['start'] == 'REL' and d['reading'] == 'MS' and not d['mutate'] and n.endswith('_MS'):   # untagged runs only
        k = d['names'].index(d['graded'])
        tf_mine[(d['system'], d['footing'])] = first_below(d['history'], 'fE', k)

rows = []
lines = []
for n, d in runs.items():
    H = d['history']
    sysn, ft, st, rd = d['system'], d['footing'], d['start'], d['reading']
    k = d['names'].index(d['graded'])
    sc, un = unit(d)
    T_yr = d['T_s'] / YR
    tf = tf_mine.get((sysn, ft)) or d['tf_sched']
    fE_end = H[-1]['fE']; fr_end = H[-1]['frel']
    lad = np.array(d['ladder'])
    snap = d['snaps'][-1]
    fEl = np.array(snap['fE_lad']); frl = np.array(snap['frel_lad'])
    sel = lad >= 0.1
    bl = np.nonzero(fEl[sel] < 0.5)[0]
    r_s = float(lad[sel][bl[0]]) if bl.size else None
    r_s_to30 = bool(bl.size and np.all(fEl[sel][bl[0]:] < 0.5))
    A_end = H[-1]['A'] / d['x_e']
    As = np.array([h['A'] for h in H]) / d['x_e']
    row = dict(name=n, system=sysn, footing=ft, start=st, reading=rd, pert=d['pert'], R_choice=d['R_choice'],
               relax=d['relax'], mutate=d['mutate'], tagged=not n.endswith('_' + rd), t_end_T=d['t_end'], t_end_Myr=d['t_end'] * T_yr / 1e6,
               tf_used_T=tf, run_in_tf=d['t_end'] / tf, names=d['names'], fE_end=fE_end, frel_end=fr_end,
               r_s=(r_s * sc if r_s else None), r_s_unit=un, r_s_below_to_30rM=r_s_to30,
               A_end=A_end, A_min=float(As.min()), A_max=float(As.max()), max_x=d['max_x'],
               max_pdrift=d['max_pdrift'], q_absorbed=d['q_absorbed'], steps=d['steps'], wall_s=d['wall_s'],
               P0=d['P0'], Fh0=d['Fh0'], A_br0=d['A_br0'] / d['x_e'], A_used0=d['A_used0'] / d['x_e'])
    # post hoc (DEPARTURES 3): from t_reg on, the evolution rests on the eps regularisation (largest x above 1e3, where
    # the exact law has no Xi); the momentum drift is a diagnostic only and is not used here
    treg = None
    for h in H:
        if h['t'] > 0 and h['max_x'] > 1e3:
            treg = h['t']; break
    row['t_reg_T'] = treg
    row['t_reg_in_tf'] = treg / tf if treg is not None else None
    row['t_collapse_T'] = d.get('t_collapse')
    if treg is not None:
        j = max(0, [h['t'] for h in H].index(treg) - 1)
        row['at_t_reg'] = dict(t=H[j]['t'], fE=H[j]['fE'], frel=H[j]['frel'], r_e=(H[j]['r_e'] * sc if H[j]['r_e'] else None),
                               A=H[j]['A'] / d['x_e'])
    row['t_strip_T'] = first_below(H, 'fE', k)
    row['t_strip_Myr'] = row['t_strip_T'] * T_yr / 1e6 if row['t_strip_T'] is not None else None
    row['t90_T'] = t90(H, 'fE', k)
    if st == 'HC2':
        dev = max(abs(v - 1) for h in H for v in h['fE'])
        row['HC2_max_dev'] = dev
    if st == 'REL' and not d['mutate']:
        rec = MBF6.get((sysn, ft, rd))
        if rec:
            row['mbf6'] = rec
            row['f_at_mbf6_time'] = interp_hist(H, 'fE', k, rec['t_T'])
            sn = min(d['snaps'], key=lambda x: abs(x['t'] - rec['t_T']))
            fl = np.array(sn['fE_lad'])[sel]
            b2 = np.nonzero(fl < 0.5)[0]
            row['r_s_at_mbf6_time'] = (float(lad[sel][b2[0]]) * sc if b2.size else None, sn['t'])
            if 'f30' in rec:
                row['f_at_30T'] = interp_hist(H, 'fE', k, 30.0)
        row['STRIPPED'] = fE_end[k] < 0.5
    if st == 'COF':
        R = d['R']; core = d['r_core']
        iR2, iR = d['names'].index('R/2'), d['names'].index('R')
        inside = [i for i, r in enumerate(d['radii_named'][:len(d['names']) - 2]) if r < R]
        chk = [iR2, iR] + inside
        min_fr = min(min(h['frel'][i] for i in chk) for h in H)
        re_end = H[-1]['r_e']
        ts = np.array([h['t'] for h in H])
        jprev = int(np.argmin(np.abs(ts - (ts[-1] - tf))))
        re_prev = H[jprev]['r_e']
        selD = (lad >= 2 * core) & (lad <= R)
        all_below = bool(np.all(frl[selD] < 0.5))
        settled = (re_end is not None and re_prev is not None and abs(re_end - re_prev) <= 0.1 * re_end)
        if min_fr >= 0.9:
            word = 'COFALLING-PERSISTS'
        elif all_below:
            word = 'COFALLING-UNSTABLE'
        elif fr_end[iR] < 0.5 and settled and re_end >= 2 * core:
            word = f'COFALLING-ERODES-TO-r (r_e* = {re_end * sc:.3f} {un} = {re_end / R:.3f} R)'
        else:
            word = 'no frozen word applies'
        # A3: the words read the run "through the run (at least 10 plunge t_f)"; a run that crosses the regularisation
        # threshold has no exact-law record after t_reg (DEPARTURES 3), so its word is NOT EVALUABLE and the state at
        # t_reg is given
        span_tf = ts[-1] / tf
        if row.get('t_reg_T') is not None or span_tf < 10.0 - 1e-6:
            row['word_as_computed_at_end'] = word
            why = []
            if row.get('t_reg_T') is not None:
                why.append(f"exact-law record ends at t_reg = {row['t_reg_T']:.2f} T = {row['t_reg_T'] / tf:.2f} t_f")
            if span_tf < 10.0 - 1e-6:
                why.append(f"run reached {span_tf:.2f} of the 10 t_f")
            word = 'NOT EVALUABLE (' + '; '.join(why) + ')'
            jr = len(H) - 1 if row.get('t_reg_T') is None else max(0, [h['t'] for h in H].index(row['t_reg_T']) - 1)
            hr = H[jr]
            row['state_before_t_reg'] = dict(t=hr['t'], t_in_tf=hr['t'] / tf, frel=dict(zip(d['names'], hr['frel'])),
                                             fE=dict(zip(d['names'], hr['fE'])),
                                             r_e=(hr['r_e'] * sc if hr['r_e'] else None),
                                             r_e_over_R=(hr['r_e'] / R if hr['r_e'] else None), A=hr['A'] / d['x_e'],
                                             min_frel_checked=min(min(h['frel'][i] for i in chk) for h in H[:jr + 1]))
        rate = ((re_end - re_prev) / (ts[-1] - ts[jprev]) if (re_end is not None and re_prev is not None) else None)
        row.update(R=R * sc, R_code=R, M_D=d['M_D'], min_frel_checked=min_fr, r_e_end=(re_end * sc if re_end else None),
                   r_e_prev=(re_prev * sc if re_prev else None), r_e_rate_per_tf=(rate * tf * sc if rate is not None else None),
                   r_e_settled=settled, all_below_2core_to_R=all_below, word=word, residual=d['residual'],
                   t_frelR_below_half_T=first_below(H, 'frel', iR))
    if st in ('FORM1', 'FORM2i', 'FORM2ii'):
        fe = fE_end[k]
        row['word'] = 'FORMATION-GATHERS' if fe >= 0.5 else ('FORMATION-PARTIAL' if fe >= 0.1 else 'FORMATION-EMPTY')
    rows.append(row)

# stability: p1 / p2 against the unperturbed S-COF of the same system, footing, reading
for r in rows:
    if r['start'] != 'COF' or r['pert'] == 'none' or r['mutate']:
        continue
    base = [b for b in rows if b['start'] == 'COF' and b['pert'] == 'none' and b['relax'] == r['relax'] and
            b['system'] == r['system'] and b['footing'] == r['footing'] and b['reading'] == r['reading'] and
            b['R_choice'] == r['R_choice'] and not b['mutate'] and not b['tagged']]
    if not base:
        r['stability'] = 'no unperturbed run'
        continue
    dB = runs[base[0]['name']]; dP = runs[r['name']]
    HB, HP = dB['history'], dP['history']
    iR2, iR = dP['names'].index('R/2'), dP['names'].index('R')
    tf = r['tf_used_T']
    ts = np.array([h['t'] for h in HP])
    tmax = min(ts[-1], HB[-1]['t'])
    treg = [x for x in (r.get('t_reg_T'), base[0].get('t_reg_T')) if x is not None]
    if treg:
        # compare only on the exact-law record (before the first regularisation threshold of the two runs)
        tmax = min(tmax, min(treg) - 1e-9)
    out = {}
    for lab, i in (('R/2', iR2), ('R', iR)):
        dl = np.array([h['frel'][i] - interp_hist(HB, 'frel', i, h['t']) for h in HP])
        last = (ts >= tmax - tf) & (ts <= tmax)
        inn = ts <= tmax
        out[lab] = dict(initial=float(abs(dl[0])), max_abs=float(np.abs(dl[inn]).max()), t_max_abs=float(ts[inn][np.argmax(np.abs(dl[inn]))]),
                        max_abs_last_tf=float(np.abs(dl[last]).max()), end=float(dl[ts <= tmax][-1]))
    worst_last = max(v['max_abs_last_tf'] for v in out.values())
    grows = any(v['max_abs'] > max(0.1, v['initial'] + 1e-12) for v in out.values())
    erosion_new = (r['frel_end'][iR] < 0.5) and (base[0]['frel_end'][iR] >= 0.5)
    if grows or erosion_new:
        cls = 'UNSTABLE'
    elif worst_last <= 0.02:
        cls = 'STABLE'
    elif worst_last <= 0.1:
        cls = 'MARGINAL'
    else:
        cls = 'no frozen class (bounded above 0.1, not growing)'
    # r_h (graded) as information: the frozen stability rule reads R/2 and R (CANDIDATES 7)
    kg = dP['names'].index(dP['graded'])
    dg = np.array([h['frel'][kg] - interp_hist(HB, 'frel', kg, h['t']) for h in HP])[ts <= tmax]
    out['graded (information)'] = dict(initial=float(abs(dg[0])), max_abs=float(np.abs(dg).max()),
                                       t_max_abs=float(ts[ts <= tmax][np.argmax(np.abs(dg))]))
    if treg or ts[-1] / tf < 10.0 - 1e-6:
        r['stability_as_computed'] = cls
        if grows:
            # the growth line is an event: once met on the exact-law record, later behaviour cannot undo it
            cls = (f"UNSTABLE (growth line met on the exact-law stretch, compared up to t = {tmax:.2f} T = "
                   f"{tmax / tf:.2f} t_f; the run does not reach 10 t_f in the exact law)")
        else:
            cls = (f"NOT EVALUABLE (compared up to t = {tmax:.2f} T = {tmax / tf:.2f} t_f, where the first of the two "
                   f"runs leaves the exact law; the class as computed on that stretch: {cls})")
    r['stability'] = cls
    r['stability_detail'] = out

# gamma_pred (A4), only if a start keeps f_EFE >= 0.5 at 10 kAU for the wide binary (POST HOC)
gam = []
for r in rows:
    if r['system'] == 'WB' and not r['mutate'] and r['start'] not in ('HC2', 'REL'):
        names = r['names']
        if r['fE_end'][names.index('10kAU')] >= 0.5:
            lo, hi = GAMMA_STATIC[r['footing']]
            mu, sg = DR4[r['footing']]
            g = {}
            for nm in ('10kAU', '20kAU', '30kAU'):
                f = r['fE_end'][names.index(nm)]
                gl, gh = 1 + f * (lo - 1), 1 + f * (hi - 1)
                z = [(x - mu) / sg for x in (gl, gh)]
                worst = max(abs(x) for x in z); best = min(abs(x) for x in z)
                grade = lambda s: 'CONSISTENT' if s < 2 else ('TENSION' if s <= 3 else 'EXCLUDED')
                g[nm] = dict(f_EFE=f, gamma_pred=[gl, gh], sigma=[z[0], z[1]], grade_best=grade(best),
                             grade_worst=grade(worst))
            gam.append(dict(run=r['name'], flag='POST HOC', gamma=g))

for r in rows:
    nm = r['names']
    lines.append(f"{r['name']}")
    lines.append(f"   span {r['t_end_T']:.2f} T = {r['t_end_Myr']:.3f} Myr = {r['run_in_tf']:.2f} t_f (t_f used {r['tf_used_T']:.3f} T) | "
                 f"f_EFE " + ' '.join(f"{a}:{b:.4f}" for a, b in zip(nm, r['fE_end'])) +
                 (" | f_rel " + ' '.join(f"{a}:{b:.4f}" for a, b in zip(nm, r['frel_end'])) if r['start'] == 'COF' else ''))
    lines.append(f"   r_s {('%.3f %s' % (r['r_s'], r['r_s_unit'])) if r['r_s'] else 'none'} (below 0.5 out to 30 r_M: "
                 f"{r['r_s_below_to_30rM']}) | t(f_EFE<0.5) {r['t_strip_T']} T | t90 {r['t90_T']:.3f} T | A/g_ext end "
                 f"{r['A_end']:.4f} (min {r['A_min']:.3f}, max {r['A_max']:.3f}); A(0) back-reaction {r['A_br0']:.4f}, used "
                 f"{r['A_used0']:.4f} | max x {r['max_x']:.1f} | momentum drift {r['max_pdrift']:.2e} | absorbed "
                 f"{r['q_absorbed']:.2e} | P_0 {r['P0']:.2e}, F_h,0 {r['Fh0']:.2e} | {r['steps']} steps, {r['wall_s']:.0f} s")
    if r.get('t_reg_T') is not None:
        a = r['at_t_reg']
        lines.append(f"   REGULARISATION-DEPENDENT from t_reg = {r['t_reg_T']:.3f} T ({r['t_reg_in_tf']:.2f} t_f; negative-clump "
                     f"flag {r['t_collapse_T']}); last diagnostic before it, t = {a['t']:.3f} T: f_EFE " +
                     ' '.join(f"{x}:{y:.4f}" for x, y in zip(nm, a['fE'])) +
                     (" | f_rel " + ' '.join(f"{x}:{y:.4f}" for x, y in zip(nm, a['frel'])) + f" | r_e {a['r_e']}"
                      if r['start'] == 'COF' else '') + f" | A/g_ext {a['A']:.4f}")
    if 'HC2_max_dev' in r:
        lines.append(f"   held at rest: max |f_EFE - 1| = {r['HC2_max_dev']:.2e}")
    if 'mbf6' in r:
        m = r['mbf6']
        lines.append(f"   S-REL against MBF6 (lead compares): f_EFE at MBF6's end time {m['t_T']} T: here "
                     f"{r['f_at_mbf6_time']:.4f}, MBF6 {m['f']:.4f}" +
                     (f"; at 30 T here {r['f_at_30T']:.4f}, MBF6 {m['f30']:.4f}" if 'f_at_30T' in r else '') +
                     f"; strip time here {r['t_strip_Myr'] * 1e3 if r['t_strip_Myr'] is not None else float('nan'):.1f} kyr, "
                     f"MBF6 {m['strip_kyr']:.1f} kyr; r_s here at the end {r['r_s']} {r['r_s_unit']}, at t = {r['r_s_at_mbf6_time'][1]:.2f} T "
                     f"{r['r_s_at_mbf6_time'][0]} {r['r_s_unit']}, MBF6 {m['r_s']}; STRIPPED: {r['STRIPPED']}")
    if r['start'] == 'COF':
        lines.append(f"   S-COF R = {r['R']:.3f} {r['r_s_unit']} ({r['R_choice']}), M_D = {r['M_D']:.4f} M_b; min f_rel over the run "
                     f"(R/2, R, graded inside R) {r['min_frel_checked']:.4f}; f_rel(R) < 0.5 first at {r['t_frelR_below_half_T']} T; "
                     f"r_e end {r['r_e_end']}, one t_f earlier {r['r_e_prev']}, rate per t_f {r['r_e_rate_per_tf']}; "
                     f"settled {r['r_e_settled']}; all below 0.5 from 2 cores to R {r['all_below_2core_to_R']} -> {r['word']}")
        if r.get('residual'):
            lines.append("   residual at release: " + '; '.join(f"{k}: mean_z {v['mean_az_over_gext']:+.4f}, rms "
                                                              f"{v['rms_over_gext']:.4f}" for k, v in r['residual'].items()))
    if 'state_before_t_reg' in r:
        q = r['state_before_t_reg']
        lines.append(f"   state at t = {q['t']:.3f} T ({q['t_in_tf']:.2f} t_f), last diagnostic of the exact-law record: f_rel " +
                     ' '.join(f"{x}:{y:.4f}" for x, y in q['frel'].items()) + ' | f_EFE ' +
                     ' '.join(f"{x}:{y:.4f}" for x, y in q['fE'].items()) +
                     f" | r_e {q['r_e']} ({q['r_e_over_R']} R) | A/g_ext {q['A']:.4f} | min f_rel (R/2, R, graded inside R) "
                     f"so far {q['min_frel_checked']:.4f}; word as computed at the run's end: {r['word_as_computed_at_end']}")
    if 'stability' in r:
        lines.append(f"   stability against the unperturbed run: {r['stability']} {r.get('stability_detail', '')}")
    if r['start'].startswith('FORM'):
        lines.append(f"   formation word: {r['word']}")
lines.append('')
# information: tagged reruns (eps, angular cells, MBF6's step rule) against the untagged run of the same set-up
tagcmp = []
for r in rows:
    if not r['tagged'] or r['mutate']:
        continue
    base = [b for b in rows if not b['tagged'] and not b['mutate'] and all(b[k] == r[k] for k in
            ('system', 'footing', 'start', 'reading', 'pert', 'R_choice', 'relax'))]
    if not base:
        continue
    b = base[0]
    dT, dB = runs[r['name']], runs[b['name']]
    k = dT['names'].index(dT['graded'])
    tmax = min(dT['history'][-1]['t'], dB['history'][-1]['t'])
    tt = [h['t'] for h in dT['history'] if h['t'] <= tmax]
    dfe = [abs(interp_hist(dT['history'], 'fE', k, t) - interp_hist(dB['history'], 'fE', k, t)) for t in tt]
    treg = [x for x in (r.get('t_reg_T'), b.get('t_reg_T')) if x is not None]
    tcut = min(treg) if treg else tmax
    dfe_cut = [d_ for t, d_ in zip(tt, dfe) if t < tcut]
    c = dict(run=r['name'], base=b['name'], eps=dT.get('eps'), steprule=dT.get('steprule'),
             t_collapse=(r['t_collapse_T'], b['t_collapse_T']), t_reg=(r.get('t_reg_T'), b.get('t_reg_T')),
             t_strip=(r['t_strip_T'], b['t_strip_T']), fE_end=(r['fE_end'][k], b['fE_end'][k]),
             max_dfE_graded=max(dfe) if dfe else None, max_dfE_graded_before_first_t_reg=max(dfe_cut) if dfe_cut else None)
    tagcmp.append(c)
    lines.append(f"TAGGED {c['run']} against {c['base']}: eps {c['eps']}, step rule {c['steprule']}; negative-clump flag "
                 f"{c['t_collapse']}; t_reg {c['t_reg']}; t(f_EFE graded < 0.5) {c['t_strip']}; f_EFE graded at the end "
                 f"{c['fE_end']}; max |delta f_EFE graded| {c['max_dfE_graded']} (before the first t_reg "
                 f"{c['max_dfE_graded_before_first_t_reg']})")
lines.append('')
lines.append(f"my plunge t_f (S-REL MS, first f_EFE < 0.5 at the graded radius), T units: {tf_mine}")
for gm in gam:
    lines.append(f"gamma_pred (A4, POST HOC) {gm['run']}: " + '; '.join(
        f"{k}: f {v['f_EFE']:.4f} -> [{v['gamma_pred'][0]:.4f}, {v['gamma_pred'][1]:.4f}], {v['sigma'][0]:+.2f} to "
        f"{v['sigma'][1]:+.2f} sigma, {v['grade_best']} / {v['grade_worst']}" for k, v in gm['gamma'].items()))
txt = "\n".join(lines)
print(txt)
open('mbf10_tables.out', 'w').write(txt + "\n")
json.dump(dict(tagged=tagcmp, rows=rows, tf_mine={f'{a}_{b}': v for (a, b), v in tf_mine.items()}, gamma=gam),
          open('mbf10_tables.json', 'w'), indent=1, default=float)
