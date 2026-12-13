#!/usr/bin/env python3
"""QW6_GATE_SCOPE · Test 1 (G10c): the HUD deficit restatement, verified.

Reruns the committed HCR1 join lane read-only (astra_63_push/join/replay.py + seeded.py),
identifies the statistic behind each of 0.185 / 0.223 / 0.322 / 0.359, checks the uniform
rescaling arithmetic, reproduces the fixed-seed upper-endpoint bound, reports FRD1 separately
and states, with numbers, why a SLACS failure is a different test.

usage: python3 -B scripts/qw6gs_g10c.py   (writes QW6GS_G10C.out and the lane JSON)
Information only; adopts nothing; changes no gate word.
"""
from __future__ import annotations

import ast
import json
import math
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import qw6gs_common as C

sys.path.insert(0, str(C.JOIN))
import replay  # the committed lane, read-only


OUT = []
RES = {'lane': 'QW6_GATE_SCOPE', 'test': 'G10c', 'checks': {}, 'numbers': {}}


def P(s=''):
    print(s, flush=True)
    OUT.append(str(s))


def chk(name, ok, **kw):
    RES['checks'][name] = dict(ok=bool(ok), **kw)
    P(f'  CHECK {name}: {"PASS" if ok else "FAIL"} ' +
      ' '.join(f'{k}={v}' for k, v in kw.items()))


def main():
    t0 = time.time()
    P('QW6_GATE_SCOPE · Test 1 (G10c): the HUD deficit restatement and the fixed-seed bound')
    P('Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.')
    P('')

    # ---------------------------------------------------------------- C1 reproduction
    P('== C1 · reproduction of the committed HCR1 intervals (join/replay.py, read-only)')
    data = list(replay.rows(C.HCR / 'hcr1_table.csv'))
    ids = [r['name'] for r in data]
    chk('C1a_row_count', len(ids) == 105 and len(set(ids)) == 105, n=len(ids))
    cross, sig, rep = replay.join(ids)
    ref = C.jload(C.JOIN / 'results.json')
    hcr = C.jload(C.HCR / 'hcr1.json')
    repro = {}
    for label, column, arch, key in [
            ('canonical', 'D_B_can_J', hcr['corner_J']['canonical']['boot'], 'canonical'),
            ('alt', 'D_B_alt_J', hcr['corner_J']['alt']['boot'], 'alt'),
            ('R1+NFW', 'D_LCDM_R1NFW_J', hcr['lcdm']['J corner (canonical)']['R1+NFW'],
             'R1+NFW at canonical J')]:
        got = replay.test([float(r[column]) for r in data], sig, arch)
        repro[label] = got
        dev = max(abs(got['median'] - ref[key]['median']),
                  *(abs(a - b) for a, b in zip(got['ci95'], ref[key]['ci95'])))
        chk(f'C1_repro|{label}', got['max_error'] <= 1e-4 and dev <= 2e-4,
            median=round(got['median'], 6), ci_lo=round(got['ci95'][0], 6),
            ci_hi=round(got['ci95'][1], 6), max_error=got['max_error'], dev=dev)

    can, alt = repro['canonical'], repro['alt']
    upper = {'canonical': can['ci95'][1], 'alt': alt['ci95'][1]}
    median = {'canonical': can['median'], 'alt': alt['median']}
    r1 = repro['R1+NFW']
    RES['numbers'].update(dict(upper=upper, median=median,
                               r1_median=r1['median'], r1_upper=r1['ci95'][1]))
    P('   published: canonical median %.4f [-.502, -.285], alt %.4f [-.540, -.323]'
      % (median['canonical'], median['alt']))
    P('   R1+NFW at canonical J: median %.4f, upper %.4f'
      % (r1['median'], r1['ci95'][1]))

    # ---------------------------------------------------------------- C2 statistic identity
    P('')
    P('== C2 · which statistic each number is (line L = %.2f)' % C.LINE)
    for f in C.FOOTS:
        u = C.LINE - upper[f]
        m = C.LINE - median[f]
        RES['numbers'][f'u_{f}'] = u
        RES['numbers'][f'm_{f}'] = m
        P(f'   [{f}] upper endpoint {upper[f]:+.6f} -> L - upper = {u:.6f} dex'
          f'   |  median {median[f]:+.6f} -> L - median = {m:.6f} dex')
    u_can, u_alt = RES['numbers']['u_canonical'], RES['numbers']['u_alt']
    m_can, m_alt = RES['numbers']['m_canonical'], RES['numbers']['m_alt']
    chk('C2_upper_deficit', abs(u_can - 0.18486403547885253) < 1e-12
        and abs(u_alt - 0.2228960907214518) < 1e-12,
        u_can=round(u_can, 9), u_alt=round(u_alt, 9))
    chk('C2_median_distance', abs(m_can - 0.3221) < 5e-5 and abs(m_alt - 0.3590) < 5e-5,
        m_can=round(m_can, 6), m_alt=round(m_alt, 6))
    # the two pairs are different statistics: no interval endpoint sits at a median, and the
    # gap is large
    endpoints_are = [abs(upper[f] - median[g]) > 0.05 for f in C.FOOTS for g in C.FOOTS]
    gap_can = m_can - u_can
    gap_alt = m_alt - u_alt
    chk('C2_assignment', all(endpoints_are) and abs(gap_can - 0.1372) < 5e-4
        and abs(gap_alt - 0.1361) < 5e-4,
        gap_can=round(gap_can, 4), gap_alt=round(gap_alt, 4))
    P('   => 0.185 / 0.223 are UPPER-ENDPOINT deficits; 0.3221 / 0.3590 are MEDIAN distances;'
      ' the pairs differ by %.4f / %.4f dex' % (gap_can, gap_alt))

    # ---------------------------------------------------------------- C3 rescaling
    P('')
    P('== C3 · uniform rescaling of predicted accelerations (Delta -> Delta - log10 q)')
    # Delta -> Delta - log10 q, so Delta rises by 0.1849 / 0.2229 for q = 10^(upper - L)
    q = {f: 10.0 ** (upper[f] - C.LINE) for f in C.FOOTS}
    qm = {f: 10.0 ** (median[f] - C.LINE) for f in C.FOOTS}
    RES['numbers']['q'] = q
    RES['numbers']['q_med'] = qm
    for f in C.FOOTS:
        P(f'   [{f}] q = 10^(upper - L) = {q[f]:.6f} ({100 * q[f]:.3f}% of predicted g);'
          f' q_med = {100 * qm[f]:.2f}% (context only)')
    chk('C3_rescale', abs(q['canonical'] - 0.65) <= 0.005 and abs(q['alt'] - 0.60) <= 0.005,
        q_can=round(100 * q['canonical'], 3), q_alt=round(100 * q['alt'], 3),
        claim='about 65% / 60%')
    # what the factor does to the other statistic (prints the coupling)
    for f in C.FOOTS:
        shift = -math.log10(q[f])
        P(f'   [{f}] the same q moves the median by {shift:+.4f} dex:'
          f' {median[f]:+.4f} -> {median[f] + shift:+.4f} (needs +{C.LINE - median[f]:.4f}'
          f' to reach the line: it still misses by {abs(C.LINE - (median[f] + shift)):.4f})')
    P('   a uniform rescale is the SAME factor at every radius; it cannot repair a central-only'
      ' defect without moving the whole curve')

    # ---------------------------------------------------------------- C4 fixed-seed bound
    P('')
    P('== C4 · the fixed-seed upper-endpoint bound (join/seeded.py, 4,000 draws, seed 11)')
    t = time.time()
    proc = subprocess.run([sys.executable, '-B', str(C.JOIN / 'seeded.py')],
                          cwd=C.REPO, capture_output=True, text=True)
    P(f'   seeded.py exit {proc.returncode}, wall {time.time() - t:.1f} s')
    chk('C4_exit', proc.returncode == 0, rc=proc.returncode,
        stderr=proc.stderr.strip()[-300:] if proc.stderr else '')
    text = proc.stdout
    start = text.find('{')
    seeded = json.loads(text[start:text.rfind('}') + 1]) if start >= 0 else {}
    committed = C.jload(C.JOIN / 'seeded.json')
    chk('C4_byte_equal', seeded == committed, keys=sorted(seeded))
    scores = {k: seeded[k]['score'] for k in ('D_B_can_J', 'D_B_alt_J', 'D_LCDM_R1NFW_J')}
    RES['numbers']['seeded'] = scores
    P('   scores M (max draws any four rows can flip, two quartets -> <= M): ' +
      ', '.join(f'{k} {v}' for k, v in scores.items()))
    chk('C4_bound_below_100', all(v < 100 for v in scores.values()) and seeded['planted']['score'] == 200,
        scores=scores, planted=seeded['planted']['score'])

    # the percentile arithmetic: 97.5% of 4000 linear-interpolated = (39 s_3899 + s_3900)/40,
    # so >= 100 of the 4000 medians must reach the line for the endpoint to reach it
    n_draws = 4000
    need = math.ceil(0.025 * n_draws)
    chk('C4_percentile_need', need == 100, need=need, n=n_draws,
        percentile_at='(39*s[3899] + s[3900])/40')

    # independent recomputation of the recorded maximiser's score from the committed table
    indep = {}
    for column in ('D_B_can_J', 'D_B_alt_J', 'D_LCDM_R1NFW_J'):
        counts = replay_trials(np.array([float(r[column]) for r in data]), sig)
        best = committed[column]['example_indices']
        total = counts.sum(axis=1)
        v = 2 * counts[:, best].sum(axis=1) - (total - 52)
        indep[column] = int((v > 0).sum() + (v >= 0).sum())
    chk('C4_independent_score', indep == scores, indep=indep, recorded=scores)
    P('   => with M <= %d < %d, at most M of the %d draws can be flipped; the upper 95%% endpoint'
      ' (needing >= %d draws at the line) cannot reach %.2f under ANY eight-row improvement'
      % (max(scores.values()), need, n_draws, need, C.LINE))

    # ---------------------------------------------------------------- C5 FRD1 separately
    P('')
    P('== C5 · FRD1, reported separately (no word merges with HCR1)')
    tab = list(C.rows(C.FRD / 'prediction_table.csv'))
    graded = sorted({r['galaxy'] for r in tab if r['graded'] == 'True'})
    allr = sorted({r['galaxy'] for r in tab})
    jn = list(C.rows(C.JOIN / 'join.csv'))
    qw4 = (C.REPO / 'qwen_4_push/AGENTS_2026_12_11/QW4_A4_HUD_JOIN/REPORT.md').read_text()
    m_res = re.search(r'resolves (0\.[0-9]+) dex at 2 sigma against a 0\.10 dex line', qw4)
    RES['numbers']['frd1'] = dict(n_predicted=len(allr), n_graded=len(graded),
                                  n_exact_agc=sum(1 for r in jn if r['exact_AGC'] == 'True'),
                                  join_pairs=len(jn), resolution_2sigma=m_res.group(1) if m_res else None)
    chk('C5_frd1_counts', len(allr) == 12 and len(graded) == 8 and len(jn) == 8,
        predicted=len(allr), graded=len(graded), join_rows=len(jn))
    chk('C5_zero_overlap', all(r['exact_AGC'] == 'False' for r in jn),
        exact_agc_matches=sum(1 for r in jn if r['exact_AGC'] == 'True'))
    P(f'   FRD1: {len(allr)} predicted, {len(graded)} graded (i >= 35 deg), {len(jn)} joined rows,'
      f' exact AGC overlap {RES["numbers"]["frd1"]["n_exact_agc"]}')
    P(f'   join resolution quoted by QW4_A4: {RES["numbers"]["frd1"]["resolution_2sigma"]} dex at 2 sigma'
      ' against a 0.10 dex line -> a join could not have decided G10c')
    P(f'   FRD1 ten-object table: graded set {", ".join(graded)}')

    # ---------------------------------------------------------------- C6 SLACS is different
    P('')
    P('== C6 · is a SLACS failure a different test? (A1 table, per footing)')
    slacs = parse_slacs()
    RES['numbers']['slacs'] = slacs
    for f in C.FOOTS:
        for imf in ('Chabrier', 'Salpeter'):
            R = slacs[f'{imf}|{f}']
            d = math.log10(R)
            P(f'   [{f}] SLACS inside R_E, {imf}: R = {R:.3f} -> log10 R = {d:+.4f} dex of'
              f' missing central acceleration; a repair shifts Delta by {-d:+.4f}')
    chk('C6_direction', all(math.log10(v) > 0 for v in slacs.values()), n=len(slacs))
    # the algebra: Delta = log10(g_obs/g_pred); g_pred -> R g_pred gives Delta -> Delta - log10 R
    shift_can = -math.log10(slacs['Chabrier|canonical'])
    P(f'   canonical Chabrier repair would move the HUD median {median["canonical"]:+.4f}'
      f' -> {median["canonical"] + shift_can:+.4f} (away from the %.2f line)' % C.LINE)
    RES['numbers']['slacs_shift_can'] = shift_can
    chk('C6_algebra', abs((median['canonical'] + shift_can) - (median['canonical'] - math.log10(slacs['Chabrier|canonical']))) < 1e-15,
        shift_can=round(shift_can, 4))
    P('   statistic: G10c = median and upper 95% endpoint of a per-object log residual vs -0.10;')
    P('   SLACS = a central mass ratio inside one radius; sample: 105 gas-rich HUDs vs massive')
    P('   ellipticals inside R_E; sign: adding central acceleration LOWERS Delta at fixed')
    P('   measured velocity, so a SLACS repair moves G10c the wrong way. They are different tests.')

    ok = all(v['ok'] for v in RES['checks'].values())
    RES['verdict'] = 'VERIFIED' if ok else 'CONTRADICTED'
    RES['wall_s'] = round(time.time() - t0, 1)
    P('')
    P(f'TEST 1 (G10c): {RES["verdict"]} — {sum(v["ok"] for v in RES["checks"].values())}/'
      f'{len(RES["checks"])} checks PASS')
    return RES


def replay_trials(x, sig):
    """seeded.py's own trial generator, reproduced here independently of the subprocess."""
    rng = np.random.default_rng(11)
    counts = []
    for _ in range(4000):
        ix = rng.integers(0, 105, 105)
        below = x[ix] + .00005000001 + rng.normal(0, 1, 105) * sig[ix] < C.LINE
        counts.append(np.bincount(ix[below], minlength=105))
    return np.array(counts)


def parse_slacs():
    """Read the SLACS rows from A1's committed table; never transcribe a number by hand."""
    text = C.QG.read_text()
    out = {}
    for line in text.splitlines():
        if 'SLACS inside the Einstein radius' in line:
            cells = [c.strip() for c in line.strip().strip('|').split('|')]
            imf = 'Chabrier' if 'Chabrier' in cells[0] else 'Salpeter'
            m = re.search(r'([0-9.]+)\s*/\s*([0-9.]+)', cells[1])
            out[f'{imf}|canonical'] = float(m.group(1))
            out[f'{imf}|alt'] = float(m.group(2))
    return out


if __name__ == '__main__':
    res = main()
    (C.LANE / 'QW6GS_G10C.out').write_text('\n'.join(OUT) + '\n' + C.TERM + '\n')
    jf = C.LANE / 'QW6_GATE_SCOPE_results.json'
    old = C.jload(jf) if jf.exists() else {}
    old['g10c'] = res
    old['lane'] = 'QW6_GATE_SCOPE'
    old['termination'] = C.TERM
    jf.write_text(json.dumps(old, indent=1, allow_nan=False) + '\n')
    print(C.TERM)
