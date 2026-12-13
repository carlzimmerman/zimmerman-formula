#!/usr/bin/env python3
"""build_data_v3 -- the record's gate data in the target tables (FROZEN_CRITERIA §2).

Reads ONLY the lab's committed data files (read-only, never edited):
    qwen_4_push/QW_MONKEY_LAB/click/data_mmr1.json      (MMR1, 258 rows/footing)
    qwen_4_push/QW_MONKEY_LAB/click/data_g2_g10c.json   (HUD-G10c 105 + one WB-G2 row)
    qwen_4_push/QW_MONKEY_LAB/click/data_v2_gas.json    (fg column, row-parallel)
Writes:  data_v3.json  (in this lane's pinned/ directory)

Changes, exactly as frozen:
  * G13a: the three stale KiDS rows G-OUT-M1/M2/M3 are DROPPED and replaced by ONE row:
    the record's G-OUT-M3 feature vector with y = +0.239 (can) / +0.252 (alt) dex above
    form B, sig = 0.028 (QW9_G13A_SHEAR_READING/REPORT.md §3).  The shape datum (A = +0.028
    +- 0.034, passes) is metadata, not a row.
  * G2: the single WB row is replaced by the BAND, coded as two rows R = 1 and R = R_hi with
    sig = half the band width, R_hi = (top/floor)^2 (FROZEN_CRITERIA §2b).  The DR4
    measurement is metadata, not a row.
  * every other family is kept row-for-row in its record order.
Controls C1-C7 (FROZEN_CRITERIA §2c) are computed here and the script exits non-zero if any
fails.  No fabricated numbers: every value comes from a committed file or from arithmetic on
it.  Adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.
"""
import json, math, os, sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LAB = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'QW_MONKEY_LAB'))
CLICK = os.path.join(LAB, 'click')
sys.path.insert(0, HERE)
import qwenlib_pinned as Q

OUT = os.path.join(HERE, 'data_v3.json')

# record quotes frozen in FROZEN_CRITERIA §2
G13A = {'canonical': dict(level=0.239, sig=0.028, Z_printed=8.598),
        'alt': dict(level=0.252, sig=0.028, Z_printed=9.052)}
G13A_SHAPE = dict(A=0.028, sig=0.034, Z_can=0.81, Z_alt=0.79, word='PASSES')
DR4 = {'canonical': dict(g=1.1375, sig_fit=0.0475, sig_b=0.06291, z_N=2.186, z_A=0.380),
       'alt': dict(g=1.1575, sig_fit=0.0487, sig_b=0.05720, z_N=2.754, z_A=0.598)}
GATE_WORDS = {'G13a': 'FAILS/FAILS', 'G2': 'FAILS/FAILS', 'G10c': 'FAILS/FAILS', 'G11a': 'FAILS/FAILS'}


def main():
    d = json.load(open(os.path.join(CLICK, 'data_mmr1.json')))
    d2 = json.load(open(os.path.join(CLICK, 'data_g2_g10c.json')))
    gas = json.load(open(os.path.join(CLICK, 'data_v2_gas.json')))
    rows, meta = {}, {}

    # ---------- C1: the footings are identified by the record's own EFE asymptote ----------
    print('C1 - gamma_v at the recorded footings vs the record\'s frozen asymptote')
    gv = {f: Q.gamma_v(Q.A0[f])[0] for f in Q.FOOTINGS}
    gv_bank = {f: Q.gamma_v(Q.A0_BANKED[f])[0] for f in Q.FOOTINGS}
    gv_stale = {f: Q.gamma_v(Q.A0_STALE[f])[0] for f in Q.FOOTINGS}
    for f in Q.FOOTINGS:
        Q.check(abs(gv[f] - Q.GAMMA_FROZEN[f]) <= 1e-9, f'C1 gamma_v {f} == record to 1e-9',
                f'{gv[f]:.9f} vs {Q.GAMMA_FROZEN[f]:.9f}')
        Q.check(abs(gv_bank[f] - {'canonical': 1.177371121, 'alt': 1.212584087}[f]) <= 1e-9,
                f'C1 banked rounded pair reads the banked value ({f})', f'{gv_bank[f]:.9f}')
        Q.check(abs(gv_stale[f] - Q.GAMMA_FROZEN[f]) > 1e-5,
                f'C1 stale qwenlib pair excluded ({f})', f'{gv_stale[f]:.9f}')

    # ---------- rows ----------
    for f in Q.FOOTINGS:
        base = d[f] + d2[f]
        fg = gas['fg'][f]
        assert len(fg) == len(base), (len(fg), len(base))
        stale_g13 = [r for r in d[f] if r['set'] == 'G13a']
        m3 = [r for r in stale_g13 if r['name'] == 'G-OUT-M3']
        assert len(m3) == 1
        out = []
        for i, r in enumerate(d[f]):
            if r['set'] == 'G13a':
                continue                                   # stale three-row target removed
            out.append(dict(set=r['set'], name=r['name'], R=r['R'], sig=r['sig'], z=r['z'],
                            Mb_tot=r['Mb_tot'], Sigma_b=r['Sigma_b'], yN=r['yN'], V_b=r['V_b'],
                            r_over_rta=r['r_over_rta'], fg=fg[i], kind='gauss', band=''))
        # G13a: one row, the record's OUTER-bin feature vector, the HSC level as y
        m3 = m3[0]; i_m3 = d[f].index(m3)
        out.append(dict(set='G13a', name='HSC-ESH1-G-OUT-M3-level',
                        R=10 ** G13A[f]['level'], sig=G13A[f]['sig'], z=m3['z'],
                        Mb_tot=m3['Mb_tot'], Sigma_b=m3['Sigma_b'], yN=m3['yN'], V_b=m3['V_b'],
                        r_over_rta=m3['r_over_rta'], fg=fg[i_m3], kind='level', band=''))
        # HUD-G10c: kept, all 105
        n1 = len(d[f])
        for j, r in enumerate(d2[f]):
            if r['set'] != 'HUD-G10c':
                continue
            out.append(dict(set=r['set'], name=r['name'], R=r['R'], sig=r['sig'], z=r['z'],
                            Mb_tot=r['Mb_tot'], Sigma_b=r['Sigma_b'], yN=r['yN'], V_b=r['V_b'],
                            r_over_rta=r['r_over_rta'], fg=fg[n1 + j], kind='gauss', band=''))
        # G2: the band, two rows
        wb = [r for r in d2[f] if r['set'] == 'WB-G2']
        assert len(wb) == 1
        wb = wb[0]; j_wb = d2[f].index(wb)
        r_lo, r_hi, half = Q.band_R(f)
        for tag, R in (('lo', r_lo), ('hi', r_hi)):
            out.append(dict(set='G2', name=f'WB-G2-band-{tag}', R=R, sig=half, z=wb['z'],
                            Mb_tot=wb['Mb_tot'], Sigma_b=wb['Sigma_b'], yN=wb['yN'], V_b=wb['V_b'],
                            r_over_rta=wb['r_over_rta'], fg=fg[n1 + j_wb], kind='band', band=tag))
        rows[f] = out

    # ---------- C2-C7 ----------
    print('C2 - yN_can/yN_alt on identical-feature rows vs the footing ratio')
    rc, ra = d['canonical'], d['alt']
    rat = [b['yN'] / a['yN'] for a, b in zip(rc, ra)
           if a['Mb_tot'] == b['Mb_tot'] and a['Sigma_b'] == b['Sigma_b'] and a['V_b'] == b['V_b']]
    n_id = len(rat); rat = float(np.mean(rat))
    r_rec = Q.A0_CAN / Q.A0_ALT
    Q.check(n_id == 255, 'C2 255 identical-feature rows', str(n_id))
    Q.check(abs(rat - r_rec) <= 1e-6, 'C2 yN ratio == a0_can/a0_alt to 1e-6', f'{rat:.9f} vs {r_rec:.9f}')
    Q.check(abs(rat - Q.A0_STALE['canonical'] / Q.A0_STALE['alt']) > 1e-3,
            'C2 stale pair excluded by the same ratio', f"stale ratio {Q.A0_STALE['canonical']/Q.A0_STALE['alt']:.6f}")

    print('C3 - implied a0_can from R*yN*a0*nu_B(yN) across footings (median)')
    imp = [Q.A0_ALT * (c['R'] * c['yN'] * float(Q.nu_B(c['yN']))) /
                       (b['R'] * b['yN'] * float(Q.nu_B(b['yN']))) for b, c in zip(rc, ra)]
    med = float(np.median(imp))
    Q.check(abs(med / Q.A0_CAN - 1.0) <= 1e-6, 'C3 implied a0_can == record to 1e-6 rel',
            f'{med:.9g} vs {Q.A0_CAN:.9g}')

    print('C4 - the removed stale G13a rows mean log10 R')
    for f, exp in (('canonical', -0.0241), ('alt', -0.0629)):
        m = float(np.mean([math.log10(r['R']) for r in d[f] if r['set'] == 'G13a']))
        Q.check(abs(m - exp) <= 1e-3, f'C4 stale G13a mean log10R ({f})', f'{m:+.4f} vs {exp:+.4f}')

    print('C5 - HUD-G10c mean log10 R')
    for f, exp in (('canonical', -0.3917381), ('alt', -0.4297343)):
        m = float(np.mean([math.log10(r['R']) for r in d2[f] if r['set'] == 'HUD-G10c']))
        Q.check(abs(m - exp) <= 1e-6, f'C5 HUD mean log10R ({f})', f'{m:+.7f} vs {exp:+.7f}')

    print('C6 - SPARC law-alone chi2/n (the control line for this lane)')
    for f, exp in (('canonical', 1.428164), ('alt', 1.516738)):
        rr = [r for r in rows[f] if r['set'] == 'SPARC']
        y = np.log10([r['R'] for r in rr]); e = np.array([r['sig'] for r in rr])
        w = 1.0 / (e ** 2 + Q.SINT ** 2)
        chi = float(np.mean(y * y * w))
        Q.check(abs(chi - exp) <= 1e-5, f'C6 SPARC law-alone chi2/n ({f})', f'{chi:.6f} vs {exp:.6f}')

    print('C7 - form B\'s own gamma_v inside the G2 band, band chi2')
    for f, exp in (('canonical', 1.360531), ('alt', 1.045217)):
        lo, top = Q.GAMMA_BAND[f]; g = Q.GAMMA_FROZEN[f]
        inside = lo <= g <= top
        chi = float(Q.band_chi(math.log10((g / lo) ** 2), f))
        Q.check(inside, f'C7 form B gamma_v inside the band ({f})', f'{g:.6f} in [{lo},{top}]')
        Q.check(abs(chi - exp) <= 1e-5, f'C7 band chi2 ({f})', f'{chi:.6f} vs {exp:.6f}')

    # ---------- write ----------
    counts = {f: {} for f in Q.FOOTINGS}
    for f in Q.FOOTINGS:
        for r in rows[f]:
            counts[f][r['set']] = counts[f].get(r['set'], 0) + 1
    meta = dict(
        provenance=dict(
            mmr1='qwen_4_push/QW_MONKEY_LAB/click/data_mmr1.json '
                 '(closure_2026_12_11/MMR1_missing_mass_ratio/mmr1_main.json)',
            g2_g10c='qwen_4_push/QW_MONKEY_LAB/click/data_g2_g10c.json '
                    '(HCR1 105 HUDs; RAW2 A1 pooled gamma, 7,416 pairs)',
            fg='qwen_4_push/QW_MONKEY_LAB/click/data_v2_gas.json',
            g13a='QW9_G13A_SHEAR_READING/REPORT.md §3: HSC-SSP ESH1 level +0.239+-0.028 '
                 '(Z +8.598) can / +0.252+-0.028 (Z +9.052) alt dex above form B; shape '
                 'A = +0.028+-0.034 (Z +0.81/+0.79) PASSES',
            g2='QW8_BAND_TOP §1 registered K-ROUTEA band [1.1614,1.1814] can / [1.1917,1.2267] alt; '
               'K-AQUAL floor/top 1.1614/1.1814 and 1.1892/1.2242 beside (not substituted); '
               'DR4 label UNDECIDED'),
        footings=Q.A0, a0_stale=Q.A0_STALE, a0_banked=Q.A0_BANKED,
        gamma_frozen=Q.GAMMA_FROZEN, gamma_band=Q.GAMMA_BAND,
        gamma_kaqual_floor=Q.GAMMA_KAQUAL_FLOOR, gamma_kaqual_top=Q.GAMMA_KAQUAL_TOP,
        g13a=G13A, g13a_shape=G13A_SHAPE, dr4=DR4, gate_words=GATE_WORDS,
        g2_band_R={f: dict(R_lo=Q.band_R(f)[0], R_hi=Q.band_R(f)[1], half_dex=Q.band_R(f)[2])
                   for f in Q.FOOTINGS},
        counts=counts, n_rows={f: len(rows[f]) for f in Q.FOOTINGS},
        sint=Q.SINT, lam=Q.LAMBDA, note='Adopts nothing; changes no gate word.')
    json.dump(dict(meta=meta, **rows), open(OUT, 'w'), indent=1)
    print(f"written {OUT}: " + ", ".join(f"{f} {len(rows[f])} rows" for f in Q.FOOTINGS))
    print("counts: " + json.dumps(counts))
    Q.finish('build_data_v3')


if __name__ == '__main__':
    main()
