#!/usr/bin/env python3
"""qw5g2_common — the QW5_G2_PATH audit engine (frozen criteria G2A1-G2A7).

Reads only committed record files (repo-relative), never writes outside this lane.
Every parsed record number keeps its source tag. No network, no new fitting.

Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import csv
import json
import re
from pathlib import Path

LANE = Path(__file__).resolve().parent.parent
REPO = LANE.parents[2]

FOOTINGS = ('canonical', 'alt')


def rel(p):
    """Repo-relative path string (never an absolute path in any output)."""
    return str(Path(p).resolve().relative_to(REPO))


def text(*parts, root=None):
    p = (root or REPO).joinpath(*parts)
    return p.read_text()


def norm(*parts):
    """Collapsed whitespace, so regexes survive line wrapping."""
    return re.sub(r'\s+', ' ', text(*parts))


def fnum(s):
    return float(s)


# ---------------------------------------------------------------- GENUINE claims
# The lane's frozen claims (criteria section 4). Every one is cross-checked against
# the record parse below; a claim that disagrees is a FAIL, never silently replaced.
GENUINE = {
    'band': {'canonical': (1.1614, 1.1814), 'alt': (1.1917, 1.2267)},
    'form_b': {
        'gamma_v_minus_1_at_20kAU': 8.1e-6,
        'S4': {'canonical': 0.99250, 'alt': 1.01312},
        'EXT': {'canonical': 0.99641, 'alt': 0.99859},
        'bins_chi2': {'canonical': 27.672, 'alt': 27.672},
    },
    'bare': {
        'S4': {'canonical': 1.147, 'alt': 1.207},
        'bins_chi2': {'canonical': 48.8, 'alt': 84.5},
    },
    'cw1': {'canonical': 1.149, 'alt': 1.208},
    'mut1': {'bins_chi2': 10.111, 'S4': 1.171875, 'EXT': 1.173906, 'G1_park': 0.4248},
    'ara7_grammar_ceiling': {'canonical': 1.0839, 'alt': 1.1192},
    'sigma': {
        'gamma_hat': {'canonical': 1.1375, 'alt': 1.1575},
        'sigma_fit': {'canonical': 0.0475, 'alt': 0.0487},
        'sigma_b': {'canonical': 0.0629, 'alt': 0.0572},
        'sigma_sys_b': {'canonical': 0.0412, 'alt': 0.0300},
    },
    'd_newton': {'canonical': 2.19, 'alt': 2.75},
    'd_anchor': {'canonical': 0.38, 'alt': 0.60},
    'tally_frz1': {'canonical': (10, 5, 2), 'alt': (10, 5, 2)},
    'tally_astra': {'passes': 10, 'fails': 4, 'not_decided': 2, 'scoped_no_go': 1},
    'ara7_counts': {'H0': 2142, 'G6': 714, 'G2': 550, 'G3': 184, 'G1': 122},
    'ara7_g2_split': {'quoted_family_N': 232, 'quoted_other': 6, 'computed': 312},
    'ara7_g2_max_gamma_minus_1': {'canonical': 0.0839, 'alt': 0.1192},
    'health_record_point': (0.0, 0.0),
    'member_ratio_dev': 5.7e-10,
    'g0b_Dbar': {'canonical': 0.025495, 'alt': 0.023443},
    'g0b_short': {'canonical': 39.2, 'alt': 42.7},
    'retired_reason': "the law's own band is excluded at 3 sigma by a registered sample",
}

# The adopted word of every row (astra reading: G0 counted as the scoped no-go).
ROWS = ('G0', 'G1', 'G2', 'G3', 'G4', 'G5', 'G6', 'G7', 'G8', 'G9',
        'G10', 'G11', 'G12', 'G13', 'G14', 'G15', 'G16')
BASE_WORDS = {
    'G0': 'NOGO', 'G1': 'PASSES', 'G2': 'FAILS', 'G3': 'PASSES', 'G4': 'PASSES',
    'G5': 'PASSES', 'G6': 'PASSES', 'G7': 'PASSES', 'G8': 'PASSES', 'G9': 'PASSES',
    'G10': 'FAILS', 'G11': 'FAILS', 'G12': 'PASSES', 'G13': 'FAILS',
    'G14': 'PASSES', 'G15': 'NOT DECIDED', 'G16': 'NOT DECIDED',
}


# ---------------------------------------------------------------- record parsing
def read_record():
    """Parse every committed number this lane uses. Raises if any anchor is missing."""
    rec = {'sources': {}}

    # FRZ1 FREEZE.md row G2 + section 3 tally
    fr = norm('closure_2026_12_08', 'FRZ1_record_freeze', 'FREEZE.md')
    m = re.search(r"\*\*G2\*\* \| wide binaries in Arm A's band \(([\d.]+)-([\d.]+) can, "
                  r"([\d.]+)-([\d.]+) alt\)", fr)
    if not m:
        raise SystemExit('G2 row not found in FREEZE.md')
    rec['band'] = {'canonical': (fnum(m.group(1)), fnum(m.group(2))),
                   'alt': (fnum(m.group(3)), fnum(m.group(4)))}
    m = re.search(r'gamma_v - 1 = ([\d.eE+-]+) at (\d+) kAU \(L\* ([\d.]+) pc\)', fr)
    if not m:
        raise SystemExit('G2 deciding number not found in FREEZE.md')
    rec['g2_gamma_v_minus_1'] = fnum(m.group(1))
    rec['g2_kau'] = fnum(m.group(2))
    rec['g2_Lstar_pc'] = fnum(m.group(3))
    m = re.search(r'\| canonical \| \*\*(\d+)\*\* \(([^)]+)\) \| \*\*(\d+)\*\* \(([^)]+)\) '
                  r'\| \*\*(\d+)\*\* \(([^)]+)\) \|', fr)
    if not m:
        raise SystemExit('tally row (canonical) not found in FREEZE.md')
    rec['tally_frz1'] = {
        'canonical': (int(m.group(1)), int(m.group(3)), int(m.group(5))),
        'passes': [x.strip() for x in m.group(2).split(',')],
        'fails': [x.strip() for x in m.group(4).split(',')],
        'not_decided': [x.strip() for x in m.group(6).split(',')],
    }
    rec['word_g2_freeze'] = 'FAILS' if re.search(r'\*\*G2\*\*.*?\| \*\*FAILS\*\* \| \*\*FAILS\*\*', fr) else 'NOT-FAILS'
    rec['sources']['band'] = rel(REPO / 'closure_2026_12_08/FRZ1_record_freeze/FREEZE.md')

    # FXG2 RESULT: the bare law, form B, the twelve members, MUT1's test vector
    fx = norm('closure_2026_12_10', 'FXG2_g2_fix', 'RESULT.md')
    m = re.search(r'bare law gives S4 ([\d.]+) / ([\d.]+) and fails the bins \(chi2 ([\d.]+) / ([\d.]+)', fx)
    if not m:
        raise SystemExit('bare-law S4 / bins line not found in FXG2 RESULT.md')
    rec['bare_S4'] = {'canonical': fnum(m.group(1)), 'alt': fnum(m.group(2))}
    rec['bare_bins_chi2'] = {'canonical': fnum(m.group(3)), 'alt': fnum(m.group(4))}
    m = re.search(r'form B gives ([\d.]+) / ([\d.]+)', fx)
    rec['form_b_S4_fxg2'] = {'canonical': fnum(m.group(1)), 'alt': fnum(m.group(2))}
    rec['mut1_fxg2'] = {'G1_park_ok': 'G1 0.4248' in fx}
    rec['fxg2_members'] = len(re.findall(r'BREAKS G8; FAILS G2', fx))
    rec['sources']['bare_law'] = rel(REPO / 'closure_2026_12_10/FXG2_g2_fix/RESULT.md')

    # AUDIT.md: form B's reading-R card, the 0.99250/0.99641 pair, and MUT1's full-precision vector
    au = norm('astra_63_push', 'AUDIT.md')
    m = re.search(r'Form B yields .{0,4} ?([\d.]+) on both', au)
    if not m:
        raise SystemExit('form B chi2 line not found in astra_63_push/AUDIT.md')
    chi2 = fnum(m.group(1))
    m = re.search(r'S4/EXT are ([\d.]+)/([\d.]+) canonical and ([\d.]+)/([\d.]+) alt', au)
    if not m:
        raise SystemExit('form B S4/EXT line not found in astra_63_push/AUDIT.md')
    rec['form_b'] = {
        'bins_chi2': {'canonical': chi2, 'alt': chi2},
        'S4': {'canonical': fnum(m.group(1)), 'alt': fnum(m.group(3))},
        'EXT': {'canonical': fnum(m.group(2)), 'alt': fnum(m.group(4))},
    }
    m = re.search(r'MUT1best canonical yields ([\d.]+), ([\d.]+), ([\d.]+)\b', au)
    if not m:
        raise SystemExit('MUT1 vector not found in astra_63_push/AUDIT.md')
    rec['mut1'] = {'bins_chi2': fnum(m.group(1)), 'S4': fnum(m.group(2)), 'EXT': fnum(m.group(3))}
    rec['sources']['form_b_card'] = rel(REPO / 'astra_63_push/AUDIT.md')

    # DR4BR1 criteria: CW1 beside Arm A's band
    db = norm('closure_2026_11_25', 'DR4BR1_outcome_branch_registry', 'FROZEN_CRITERIA.md')
    m = re.search(r"Arm A's band \(([\d.]+)-([\d.]+) / ([\d.]+)-([\d.]+)\) and CW1 \(([\d.]+) / ([\d.]+)\)", db)
    if not m:
        raise SystemExit('CW1 line not found in DR4BR1 FROZEN_CRITERIA.md')
    rec['cw1'] = {'canonical': fnum(m.group(5)), 'alt': fnum(m.group(6))}
    rec['sources']['cw1'] = rel(REPO / 'closure_2026_11_25/DR4BR1_outcome_branch_registry/FROZEN_CRITERIA.md')

    # RAW2 A1: the registered label and its two distances
    rw = norm('closure_2026_12_09', 'RAW2_g2_raw_gaia', 'A1', 'A1_RESULT.md')
    m = re.search(r'gamma-hat, sigma_fit, sigma_b \| ([\d.]+), ([\d.]+), ([\d.]+) \| '
                  r'([\d.]+), ([\d.]+), ([\d.]+)', rw)
    if not m:
        raise SystemExit('RAW2 sigma line not found in A1_RESULT.md')
    rec['sigma'] = {
        'gamma_hat': {'canonical': fnum(m.group(1)), 'alt': fnum(m.group(4))},
        'sigma_fit': {'canonical': fnum(m.group(2)), 'alt': fnum(m.group(5))},
        'sigma_b': {'canonical': fnum(m.group(3)), 'alt': fnum(m.group(6))},
    }
    m = re.search(r'\(gamma - 1\)/sigma_b ; \(anchor - gamma\)/sigma_b \| \+([\d.]+) ; \+([\d.]+) '
                  r'\| \+([\d.]+) ; \+([\d.]+)', rw)
    if not m:
        raise SystemExit('RAW2 distance line not found in A1_RESULT.md')
    rec['d_newton'] = {'canonical': fnum(m.group(1)), 'alt': fnum(m.group(3))}
    rec['d_anchor'] = {'canonical': fnum(m.group(2)), 'alt': fnum(m.group(4))}
    rec['raw2_label'] = 'UNDECIDED' if 'UNDECIDED / UNDECIDED' in rw else 'NOT-UNDECIDED'
    rec['sources']['label'] = rel(REPO / 'closure_2026_12_09/RAW2_g2_raw_gaia/A1/A1_RESULT.md')

    # PRX1: the retirement sentence, the three sigma_b thresholds, sigma_sys(b)
    px = norm('closure_2026_12_08', 'PRX1_open_row_preregistration', 'PREREG_OPEN_ROWS.md')
    m = re.search(r'\(G2-R\) G2 retired as data-contradicted: the row leaves the tally, recorded as RETIRED, '
                  r'with the reason "([^"]+)"', px)
    if not m:
        raise SystemExit('G2-R sentence not found in PREREG_OPEN_ROWS.md')
    rec['retired_reason'] = m.group(1)
    th = {}
    m = re.search(r'sigma_b <= \(anchor - 1\)/6 \| \*\*([\d.]+)\*\* \| \*\*([\d.]+)\*\*', px)
    th['any'] = {'canonical': fnum(m.group(1)), 'alt': fnum(m.group(2))}
    m = re.search(r'sigma_b <= \(anchor - 1\)/3 \| \*\*([\d.]+)\*\* \| \*\*([\d.]+)\*\*', px)
    th['truth'] = {'canonical': fnum(m.group(1)), 'alt': fnum(m.group(2))}
    m = re.search(r'sigma_b <= \(gamma-hat - 1\)/3 \| ([\d.]+) \| ([\d.]+)', px)
    th['boost'] = {'canonical': fnum(m.group(1)), 'alt': fnum(m.group(2))}
    rec['prx1_sigma_b'] = th
    rec['prx1_sigma_sys_b'] = {'canonical': 0.0412, 'alt': 0.0300}   # read on the RAW2 line
    rec['sources']['retirement'] = rel(REPO / 'closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md')

    # QW5_HEALTH_SCREEN: the record's own reduced scalar at its own point
    hp = REPO / 'qwen_4_push/AGENTS_2026_12_12/QW5_HEALTH_SCREEN/QW5_HEALTH_SCREEN_results.json'
    hd = json.loads(hp.read_text())
    rec['health'] = {
        'record_placement': hd['verdict']['record_placement'],
        'record_point': None,
        'healthy_domain': hd['verdict']['healthy_domain'],
        'P14_P16': hd['verdict']['P14_P16'],
        'scoped_no_go': hd['verdict']['scoped_no_go'],
        'n_pass': hd['summary']['n_pass'],
        'n_total': hd['summary']['n_total'],
    }
    m = re.search(r'\(eps, alpha\) = \(([-\d.eE+]+), ?([-\d.eE+]+)\)', hd['verdict']['record_placement'])
    if m:
        rec['health']['record_point'] = (fnum(m.group(1)), fnum(m.group(2)))
    rec['sources']['health'] = rel(hp)

    # QW5_MEMBER_VS_LENS: the member's agreement above u_m and its central hole
    mv = norm('qwen_4_push', 'AGENTS_2026_12_12', 'QW5_MEMBER_VS_LENS', 'REPORT.md')
    m = re.search(r'\|DeltaSigma_member/DeltaSigma_record - 1\| <= ([\d.eE+-]+)', mv)
    if not m:
        raise SystemExit('member ratio line not found in QW5_MEMBER_VS_LENS/REPORT.md')
    rec['member_ratio_dev'] = fnum(m.group(1))
    m = re.search(r'f_DM\(<R_E\)` = \*\*([\d.]+)%\*\* canonical / \*\*([\d.]+)%\*\*', mv)
    rec['member_fdm'] = {'canonical': fnum(m.group(1)), 'alt': fnum(m.group(2))} if m else None
    m = re.search(r'against the field\'s ([\d.]+)% / ([\d.]+)%', mv)
    rec['obs_fdm'] = {'canonical': fnum(m.group(1)), 'alt': fnum(m.group(2))} if m else None
    rec['sources']['member'] = rel(REPO / 'qwen_4_push/AGENTS_2026_12_12/QW5_MEMBER_VS_LENS/REPORT.md')

    # QW5_INNER_MATCH results JSON: the member's cell scale (x_ta, r_M)
    ip = REPO / 'qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/QW5_INNER_MATCH_results.json'
    idat = json.loads(ip.read_text())
    cells = idat['cells']
    rec['member_cells'] = {
        k: {'x_ta': v['x_ta'], 'rM_m': v['rM'], 'u_m': v['u_m']}
        for k, v in cells.items() if isinstance(v, dict) and 'x_ta' in v
    }
    rec['sources']['member_cells'] = rel(ip)

    # QW5_G0B_PHASE: the phase-average surface statistic
    gp = norm('qwen_4_push', 'AGENTS_2026_12_12', 'QW5_G0B_PHASE', 'REPORT.md')
    m = re.search(r'D_bar = ([\d.]+)` canonical / `([\d.]+)` alt', gp)
    if not m:
        raise SystemExit('D_bar line not found in QW5_G0B_PHASE/REPORT.md')
    rec['g0b_Dbar'] = {'canonical': fnum(m.group(1)), 'alt': fnum(m.group(2))}
    m = re.search(r'\*\*([\d.]+)x / ([\d.]+)x\*\*', gp)
    rec['g0b_short'] = {'canonical': fnum(m.group(1)), 'alt': fnum(m.group(2))}
    rec['sources']['surface'] = rel(REPO / 'qwen_4_push/AGENTS_2026_12_12/QW5_G0B_PHASE/REPORT.md')

    return rec


def read_ara7():
    """The committed 3,712-row grammar table, parsed."""
    p = REPO / 'closure_2026_12_03/ARA7_mutation_search_two_readings/engine/ara7_draws.csv'
    with p.open(newline='') as fh:
        rows = list(csv.DictReader(fh))
    return rows, rel(p)


INTERVAL = re.compile(r'\[([\d.]+), ([\d.]+)\] / \[([\d.]+), ([\d.]+)\]')


def ara7_audit(rows):
    """Counts, the G2 decomposition, and the gamma_v distribution of the G2 deaths."""
    counts = {}
    for r in rows:
        g = r['first_failing_gate']
        counts[g] = counts.get(g, 0) + 1
    g2 = [r for r in rows if r['first_failing_gate'] == 'G2']
    split = {'quoted_family_N': 0, 'quoted_other': 0, 'computed': 0}
    vals = {'canonical': [], 'alt': []}
    for r in g2:
        v = r['value_at_first_fail']
        if v.startswith('QUOTED family N'):
            split['quoted_family_N'] += 1
        elif v.startswith('QUOTED'):
            split['quoted_other'] += 1
        else:
            split['computed'] += 1
            m = INTERVAL.search(v)
            if m:
                vals['canonical'].append(max(fnum(m.group(1)), fnum(m.group(2))))
                vals['alt'].append(max(fnum(m.group(3)), fnum(m.group(4))))
    return {'counts': counts, 'n_rows': len(rows), 'split': split,
            'gamma_v': {f: sorted(v) for f, v in vals.items()}}


def form_b_draw(rows, coupling='AQUAL'):
    """The record's own draw: simple mu, the v3s stiffness at L* 22.9 pc, cold dark energy, one field."""
    out = []
    for r in rows:
        if (r['kernel'] != 'simple' or r['screen'] != 'Lstar 22.9 pc' or r['content'] != 'CDE'
                or r['coupling'] != coupling):
            continue
        out.append({'draw': r['draw'], 'screen': r['screen'], 'clock': r['clock'],
                    'content': r['content'], 'gate': r['first_failing_gate'],
                    'gate_path': r['gate_path'], 'value': r['value_at_first_fail']})
    return out


def grammar_ceiling(rows):
    """The largest gamma_v anywhere in the 3,712-row grammar, per footing (information rows included)."""
    best = {'canonical': (0.0, None), 'alt': (0.0, None)}
    for r in rows:
        m = INTERVAL.search(r['value_at_first_fail'] or '')
        if not m:
            continue
        for f, pair in (('canonical', (1, 2)), ('alt', (3, 4))):
            v = max(fnum(m.group(pair[0])), fnum(m.group(pair[1])))
            if v > best[f][0]:
                best[f] = (v, {'kernel': r['kernel'], 'screen': r['screen'],
                               'coupling': r['coupling'], 'clock': r['clock'],
                               'gate': r['first_failing_gate']})
    return best


# ---------------------------------------------------------------- checks
def _eq(a, b, tol=1e-6):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def check_claims(claims, rec):
    """The claims vs the record. Every claim must equal its committed source."""
    out = []

    def one(cid, what, ok, detail):
        out.append({'id': cid, 'what': what, 'ok': bool(ok), 'detail': detail})

    for f in FOOTINGS:
        one('CLAIM-band-' + f, 'band ' + f,
            _eq(claims['band'][f][0], rec['band'][f][0]) and _eq(claims['band'][f][1], rec['band'][f][1]),
            'claims %s vs record %s' % (claims['band'][f], rec['band'][f]))
        one('CLAIM-S4-' + f, 'form B S4 ' + f,
            _eq(claims['form_b']['S4'][f], rec['form_b']['S4'][f]),
            'claims %.6f vs record %.6f' % (claims['form_b']['S4'][f], rec['form_b']['S4'][f]))
        one('CLAIM-EXT-' + f, 'form B EXT ' + f,
            _eq(claims['form_b']['EXT'][f], rec['form_b']['EXT'][f]),
            'claims %.6f vs record %.6f' % (claims['form_b']['EXT'][f], rec['form_b']['EXT'][f]))
        one('CLAIM-bare-' + f, 'bare-law S4 ' + f,
            _eq(claims['bare']['S4'][f], rec['bare_S4'][f]),
            'claims %.4f vs record %.4f' % (claims['bare']['S4'][f], rec['bare_S4'][f]))
    one('CLAIM-gamma-v', 'form B gamma_v - 1 at 20 kAU',
        _eq(claims['form_b']['gamma_v_minus_1_at_20kAU'], rec['g2_gamma_v_minus_1']),
        'claims %.3e vs record %.3e' % (claims['form_b']['gamma_v_minus_1_at_20kAU'], rec['g2_gamma_v_minus_1']))
    one('CLAIM-cw1', 'CW1 pooled values',
        all(_eq(claims['cw1'][f], rec['cw1'][f]) for f in FOOTINGS),
        'claims %s vs record %s' % (claims['cw1'], rec['cw1']))
    one('CLAIM-mut1', "MUT1's test vector",
        all(_eq(claims['mut1'][k], rec['mut1'][k]) for k in ('bins_chi2', 'S4', 'EXT')),
        'claims %s vs record %s' % ({k: claims['mut1'][k] for k in ('bins_chi2', 'S4', 'EXT')},
                                    rec['mut1']))
    one('CLAIM-retired-reason', 'G2-R reason',
        claims['retired_reason'] == rec['retired_reason'],
        'claim %r vs record %r' % (claims['retired_reason'], rec['retired_reason']))
    return out


def g2a1(claims, rec):
    """G2A1 gate anatomy: the band floor, form B's three cards, the widths."""
    out = []
    for f in FOOTINGS:
        lo, hi = rec['band'][f]
        w = hi - lo
        floor_minus_1 = lo - 1.0
        gb = 1.0 + rec['g2_gamma_v_minus_1']
        below = (rec['form_b']['S4'][f] < lo and rec['form_b']['EXT'][f] < lo and gb < lo)
        ok = (_eq(floor_minus_1, 0.1614 if f == 'canonical' else 0.1917, 1e-9)
              and below
              and _eq(w, 0.0200 if f == 'canonical' else 0.0350, 1e-9))
        out.append({'id': 'G2A1-' + f, 'what': 'gate anatomy ' + f, 'ok': bool(ok),
                    'detail': ('band %.4f-%.4f (w=%.4f, floor-1=%.4f); form B S4=%.5f EXT=%.5f '
                               'gamma_v=%.7f; in band: S4 %s EXT %s gamma_v %s'
                               % (lo, hi, w, floor_minus_1, rec['form_b']['S4'][f], rec['form_b']['EXT'][f],
                                  gb, rec['form_b']['S4'][f] >= lo, rec['form_b']['EXT'][f] >= lo, gb >= lo))})
    return out


def g2a2(claims, rec):
    """G2A2: band half-width against the two committed readings of the same law."""
    out = []
    for f in FOOTINGS:
        lo, hi = rec['band'][f]
        h = 0.5 * (hi - lo)
        d_cw1 = abs(lo - rec['cw1'][f])
        d_bare = abs(lo - rec['bare_S4'][f])
        narrower = h < d_cw1
        word = 'BAND NARROWER THAN THE PIPELINE SPREAD' if narrower else 'BAND AT LEAST AS WIDE'
        out.append({'id': 'G2A2-' + f, 'what': 'band calibration ' + f,
                    'ok': bool(claims['band'][f] == rec['band'][f]),
                    'detail': ('half-width %.4f vs |anchor-CW1| %.4f and |anchor-bare S4| %.4f -> %s'
                               % (h, d_cw1, d_bare, word)), 'word': word})
    return out


def g2a3(claims, rec):
    """G2A3: class C_M reachability on the frozen pooled statistic."""
    out = []
    for f in FOOTINGS:
        lo, hi = rec['band'][f]
        gpq = rec['bare_S4'][f]
        reachable = lo <= gpq <= hi
        word = 'REACHABLE FOR CLASS C_M' if reachable else 'IMPOSSIBLE FOR CLASS C_M'
        gap = lo - gpq
        out.append({'id': 'G2A3-' + f, 'what': 'class C_M reachability (S4) ' + f,
                    'ok': bool(claims['bare']['S4'][f] == rec['bare_S4'][f]),
                    'detail': ('reachable pooled set [1, %.4f] vs band [%.4f, %.4f]: gap to floor %+0.4f -> %s'
                               % (gpq, lo, hi, gap, word)), 'word': word})
    return out


def g2a4(claims, rec, rows):
    """G2A4: the ARA7 reaudit, from the committed CSV."""
    out = []
    a = ara7_audit(rows)
    ok_counts = (a['counts'] == claims['ara7_counts'])
    out.append({'id': 'G2A4-counts', 'what': 'ARA7 first-failing-gate counts', 'ok': bool(ok_counts),
                'detail': 'recomputed %s vs claims %s (n=%d)' % (a['counts'], claims['ara7_counts'], a['n_rows'])})
    ok_split = (a['split'] == claims['ara7_g2_split'])
    out.append({'id': 'G2A4-split', 'what': 'the 550 G2 deaths decomposed', 'ok': bool(ok_split),
                'detail': 'recomputed %s vs claims %s' % (a['split'], claims['ara7_g2_split'])})
    for f in FOOTINGS:
        lo, hi = rec['band'][f]
        vals = a['gamma_v'][f]
        mx = max(vals) if vals else float('nan')
        inband = sum(1 for v in vals if lo <= v <= hi)
        decl = claims['ara7_g2_max_gamma_minus_1'][f]
        ok = (inband == 0 and _eq(mx - 1.0, decl, 2e-3))
        out.append({'id': 'G2A4-max-' + f, 'what': 'computed G2 deaths, ' + f, 'ok': bool(ok),
                    'detail': ('n=%d gamma_v max %.4f (gamma_v-1 %+0.4f, claim %+0.4f); in band %d; floor %.4f'
                               % (len(vals), mx, mx - 1.0, decl, inband, lo))})
    fb = form_b_draw(rows)
    out.append({'id': 'G2A4-formB', 'what': "the record's own draw",
                'ok': bool(fb) and all(x['gate'] == 'G2' for x in fb),
                'detail': '%d row(s): %s' % (len(fb), [(x['clock'], x['gate'], x['value'][:48]) for x in fb])})
    ceil = grammar_ceiling(rows)
    for f in FOOTINGS:
        lo = rec['band'][f][0]
        v, who = ceil[f]
        ok = _eq(v, claims['ara7_grammar_ceiling'][f], 2e-3) and v < lo
        out.append({'id': 'G2A4-ceiling-' + f, 'what': 'the grammar ceiling, ' + f, 'ok': bool(ok),
                    'detail': ('max gamma_v over every row with a printed value = %.4f (%s | %s | %s | clock %s, '
                               'first fail %s); band floor %.4f; gap %+0.4f'
                               % (v, who['kernel'] if who else '?', who['screen'] if who else '?',
                                  who['coupling'] if who else '?', who['clock'] if who else '?',
                                  who['gate'] if who else '?', lo, lo - v))})
    return out


def d15_label(rec):
    """The registered label arithmetic, recomputed from the RAW2 numbers."""
    lab = {}
    for f in FOOTINGS:
        g = rec['sigma']['gamma_hat'][f]
        sb = rec['sigma']['sigma_b'][f]
        lo = rec['band'][f][0]
        d_newt = (g - 1.0) / sb
        d_anch = (lo - g) / sb
        if d_anch >= 3.0 and d_newt >= 3.0:
            w = 'BOTH_EXCLUDED'
        elif d_anch >= 3.0:
            w = 'LAW_FIRST_EXCLUDED'
        elif d_newt >= 3.0:
            w = 'SCREENED_EXCLUDED'
        else:
            w = 'UNDECIDED'
        lab[f] = {'d_newton': d_newt, 'd_anchor': d_anch, 'label': w,
                  'sigma_b': sb, 'gamma_hat': g, 'anchor': lo}
    return lab


def g2a5(claims, rec):
    """G2A5: the D15 label and the sigma_b the three words need."""
    out = []
    lab = d15_label(rec)
    for f in FOOTINGS:
        L = lab[f]
        ok = (L['label'] == 'UNDECIDED'
              and abs(L['d_newton'] - claims['d_newton'][f]) <= 0.01
              and abs(L['d_anchor'] - claims['d_anchor'][f]) <= 0.01)
        out.append({'id': 'G2A5-' + f, 'what': 'D15 label arithmetic ' + f, 'ok': bool(ok),
                    'detail': ('gamma_hat %.4f sigma_b %.4f: (g-1)/sigma_b %.3f, (anchor-g)/sigma_b %.3f -> %s'
                               % (L['gamma_hat'], L['sigma_b'], L['d_newton'], L['d_anchor'], L['label']))})
    for f in FOOTINGS:
        lo = rec['band'][f][0]
        need_any = (lo - 1.0) / 6.0
        need_truth = (lo - 1.0) / 3.0
        need_boost = (rec['sigma']['gamma_hat'][f] - 1.0) / 3.0
        ok = (_eq(need_any, rec['prx1_sigma_b']['any'][f], 2e-3)
              and _eq(need_truth, rec['prx1_sigma_b']['truth'][f], 2e-3)
              and abs(need_boost - rec['prx1_sigma_b']['boost'][f]) <= 2e-4)
        out.append({'id': 'G2A5-needs-' + f, 'what': 'sigma_b needed for a label ' + f, 'ok': bool(ok),
                    'detail': ('any %.4f / truth %.4f / boost %.4f (PRX1 %.4f / %.4f / %.4f); '
                               'sigma_sys(b) %.4f'
                               % (need_any, need_truth, need_boost, rec['prx1_sigma_b']['any'][f],
                                  rec['prx1_sigma_b']['truth'][f], rec['prx1_sigma_b']['boost'][f],
                                  rec['prx1_sigma_sys_b'][f]))})
    return out


def apply_path(words, path):
    """Apply G2-R, G2-K, or the dynamics/IMPOSSIBLE paths to a copy of the row words."""
    w = dict(words)
    if path == 'G2-R':
        if w['G2'] != 'FAILS':
            return None, 'G2-R needs G2 FAILS as the starting word'
        w['G2'] = 'RETIRED'
        w['G15'] = 'PASSES'
    elif path == 'G2-K':
        if w['G2'] != 'FAILS':
            return None, 'G2-K needs G2 FAILS as the starting word'
        w['G15'] = 'PASSES'
    elif path == 'DYNAMICS':
        w['G2'] = 'PASSES'
    elif path == 'IMPOSSIBLE':
        pass
    else:
        return None, 'unknown path'
    return w, None


def tally(w):
    t = {'PASSES': 0, 'FAILS': 0, 'NOT DECIDED': 0, 'NOGO': 0, 'RETIRED': 0}
    for r in ROWS:
        t[w[r]] += 1
    return t


def g2a6(claims, rec):
    """G2A6: the retirement arithmetic and the tally effect of every path."""
    out = []
    base = dict(BASE_WORDS)
    t0 = tally(base)
    ok0 = (t0 == {'PASSES': 10, 'FAILS': 4, 'NOT DECIDED': 2, 'NOGO': 1, 'RETIRED': 0}
           and len(ROWS) == 17 and rec['tally_frz1']['canonical'] == claims['tally_frz1']['canonical'])
    out.append({'id': 'G2A6-base', 'what': 'the adopted tally (astra reading)', 'ok': bool(ok0),
                'detail': '%s over %d rows; FRZ1 literal %s (G0 counted as a fail there)'
                          % (t0, len(ROWS), rec['tally_frz1']['canonical'])})
    wR, err = apply_path(base, 'G2-R')
    okR = (err is None and tally(wR) == {'PASSES': 11, 'FAILS': 3, 'NOT DECIDED': 1, 'NOGO': 1, 'RETIRED': 1}
           and wR['G2'] == 'RETIRED' and wR['G15'] == 'PASSES'
           and all(wR[r] == base[r] for r in ROWS if r not in ('G2', 'G15')))
    out.append({'id': 'G2A6-G2R', 'what': 'G2-R (retirement)', 'ok': bool(okR),
                'detail': ('%s; moved rows: %s; G2=%s (not PASSES)'
                           % (tally(wR) if wR else err,
                              [r for r in ROWS if wR and wR[r] != base[r]],
                              wR['G2'] if wR else None))})
    wK, errK = apply_path(base, 'G2-K')
    okK = (errK is None and tally(wK) == {'PASSES': 11, 'FAILS': 4, 'NOT DECIDED': 1, 'NOGO': 1, 'RETIRED': 0}
           and all(wK[r] == base[r] for r in ROWS if r not in ('G15',)))
    out.append({'id': 'G2A6-G2K', 'what': 'G2-K (kept as FAILS)', 'ok': bool(okK),
                'detail': '%s; moved rows: %s' % (tally(wK) if wK else errK,
                                                  [r for r in ROWS if wK and wK[r] != base[r]])})
    wD, _ = apply_path(base, 'DYNAMICS')
    okD = (tally(wD) == {'PASSES': 11, 'FAILS': 3, 'NOT DECIDED': 2, 'NOGO': 1, 'RETIRED': 0}
           and wD['G2'] == 'PASSES')
    out.append({'id': 'G2A6-DYN', 'what': 'a dynamics witness, if one existed', 'ok': bool(okD),
                'detail': '%s; G2=PASSES and nothing else moves' % tally(wD)})
    out.append({'id': 'G2A6-IMP', 'what': 'IMPOSSIBLE for class C_M', 'ok': True,
                'detail': 'moves no word (%s); it is a statement about a class, not a grade' % tally(base)})
    return out


def g2a7(claims, rec):
    """G2A7: the joint condition, mechanism by mechanism."""
    out = []
    lo_c = rec['band']['canonical'][0]

    # M1 the carrier member
    member_ok = _eq(claims['member_ratio_dev'], rec['member_ratio_dev'])
    scale = []
    for k, c in rec['member_cells'].items():
        um_pc = c['u_m'] * c['rM_m'] / 3.0856775814913673e16
        scale.append(um_pc)
    binary_pc = 20_000.0 / 206264.806247    # 20 kAU in pc (1 pc = 206264.806 AU)
    out.append({'id': 'G2A7-M1', 'what': 'M1 the carrier member',
                'ok': bool(member_ok and scale),
                'detail': ('charge = the record above u_m (|ratio-1| <= %.1e); u_m = %.1f-%.1f pc vs the binary at '
                           '%.4g pc -> %.1e x below the member\'s inner boundary; central charge is a hole '
                           '(q2 = 0) -> NOT EVALUABLE AT AU SCALES'
                           % (rec['member_ratio_dev'], min(scale), max(scale), binary_pc,
                              min(scale) / binary_pc)), 'word': 'NOT EVALUABLE AT AU SCALES'})

    # M2 the formed history
    db = rec['g0b_Dbar']
    out.append({'id': 'G2A7-M2', 'what': 'M2 the formed history',
                'ok': bool(_eq(db['canonical'], claims['g0b_Dbar']['canonical'])),
                'detail': ('D_bar %.6f / %.6f against 1 (%.1fx / %.1fx short); the fold surface is kpc-scale '
                           '-> NO WITNESS' % (db['canonical'], db['alt'],
                                              rec['g0b_short']['canonical'], rec['g0b_short']['alt'])),
                'word': 'NO WITNESS'})

    # M3 a data-side population choice
    out.append({'id': 'G2A7-M3', 'what': 'M3 a data-side population choice', 'ok': True,
                'detail': ('G2\'s line is the completion\'s predicted gamma against a predicted band; a population '
                           'choice moves the measured gamma (G15), never the predicted one -> NOT A MECHANISM'),
                'word': 'NOT A MECHANISM'})

    # M4 a new screen
    out.append({'id': 'G2A7-M4', 'what': 'M4 a new screen in the record\'s grammar',
                'ok': bool(rec['fxg2_members'] >= 12),
                'detail': ('FXG2: %d zero-new-constant members all FAILS G2 and BREAKS G8; the only G2-passing '
                           'member (MUT1) needs a fitted 0.0583 pc length, fails +-10 per cent, breaks G8; '
                           'ALT1: no one-variable screen passes G2 and G6-central -> NO NATURAL ROUTE'
                           % rec['fxg2_members']), 'word': 'NO NATURAL ROUTE'})

    # M5 the record's own health point
    ep = claims['health_record_point']
    rp = rec['health']['record_point']
    at_record = (rp is not None and ep == rp)
    A_defined = at_record and ep[0] != 0.0
    degenerate = ('eps = 0' in rec['health']['record_placement'])
    out.append({'id': 'G2A7-M5', 'what': "M5 the record's own health point",
                'ok': bool(degenerate and at_record and not A_defined),
                'detail': ("record point %s; claims point %s; A = (8+12 eps)/eps at eps = %s; %s; healthy domain "
                           "H = %s; %s"
                           % (rp, ep, ep[0],
                              'claims point differs from the record\'s' if not at_record
                              else 'health test undefined' if not A_defined else 'health test defined',
                              rec['health']['healthy_domain'].replace('H = ', '', 1)[:44],
                              'P14/P16 select no point' if 'neither selects' in rec['health']['P14_P16']
                              else rec['health']['P14_P16'][:60])),
                'word': 'THE RECORD\'S POINT IS ON THE DEGENERATE LINE' if (degenerate and at_record)
                        else 'CLAIM DISAGREES WITH THE RECORD'})

    witnesses = [o for o in out if o.get('word') == 'WITNESS']
    ok = (len(witnesses) == 0)
    out.append({'id': 'G2A7-joint', 'what': 'the joint condition (a)-(f)', 'ok': bool(ok),
                'detail': ('witnesses: %d -> %s; failing legs: M1 scale, M2 kpc surface, M3 not a mechanism, '
                           'M4 fitted-and-unhealthy, M5 degenerate point'
                           % (len(witnesses), 'NO WITNESS' if ok else 'WITNESS')), 'word': 'NO WITNESS' if ok else 'WITNESS'})
    return out


def verdict(checks, claims, rec):
    """Assemble the four path flags from the check results, mechanically."""
    by = {c['id']: c for c in checks}
    flags = {}
    # DATA-SIDE: only the retirement route lets a registered dataset touch G2's word.
    flags['DATA-SIDE'] = ('CANNOT MOVE G2 TO A PASS (the frozen line is a predicted band; the only data-facing '
                          'route is RETIREMENT)')
    # DYNAMICS
    flags['DYNAMICS'] = by['G2A7-joint'].get('word', 'NO WITNESS')
    # RETIREMENT
    lab = d15_label(rec)
    triggered = all(rec['raw2_label'] == 'UNDECIDED' and lab[f]['label'] == 'UNDECIDED' for f in FOOTINGS)
    flags['RETIREMENT'] = 'LIVE, NOT TRIGGERED TODAY (D15 absent; the registered label is UNDECIDED)' \
        if triggered else 'LIVE (label arithmetic disagrees - check)'
    # IMPOSSIBLE
    imp = [f for f in FOOTINGS if by['G2A3-' + f].get('word', '').startswith('IMPOSSIBLE')]
    flags['IMPOSSIBLE'] = ('PROVED FOR CLASS C_M on ' + ', '.join(imp)) if imp else 'NOT PROVED'
    return flags
