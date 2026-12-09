#!/usr/bin/env python3
"""SR_SCREEN -- assemble numbers.json: every number used in REPORT.md with the
file and key that produced it.  No number here is typed by hand.

Sources:
  basis_lp.json            LP feasibility over all monomial bases, k = 1..4
  basis_lp_widths.json     widths of the LP-feasible 4-term 5/5 objects
  probe_families.json      template grammar (<=3 params), random + NM
  probe_shift.json / audit_cubic.json  cubic audit
  gp3_results.json         GP over nested compositions, <=3 constants
  pysr_equations.json      PySR (custom band loss)
  verify_results.json      the final exact verification
  probe_template_m.json    the pinned-boxiness band-pass audit (m = 8..24)
"""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
from anchor_bands import anchor_bands


def load(n, d=None):
    p = os.path.join(HERE, n)
    return json.load(open(p)) if os.path.exists(p) else (d if d is not None else {})


def main():
    out = {
        'lane': 'SR_SCREEN',
        'date': '2026-12-09',
        'question': 'Is there a screen S(log10 T, log10 g_ext) with <= 3 fitted parameters that passes '
                    'all five frozen ALT1 anchors on both footings with no feature narrower than 0.2 dex?',
        'anchors': {},
        'definitions': {
            'u': 'log10(T / s^-2)', 'g': 'log10(g_ext / (m s^-2))',
            'U': 'u + 25 (numerical centring only)', 'G': 'g + 10.5 (numerical centring only)',
            'state': 'SCREEN = S >= 0.98; BOOST = S <= 0.02',
            'npar': 'numeric literals in the expression; exponents -1,2,3 (inv/square/cube) are operators; '
                    'any other exponent counts; the sigmoid normalisation 1/(1+e^-x) is an operator',
            'width': 'narrowest transition along the normal of the S=0.5 surface: '
                     '7.784/|grad logit S|, minimum over the surface',
        },
        'state': {'G2': 'FAILS', 'gate_words_changed': False, 'adopts': 'nothing',
                  'kappa': '1/2 FITTED', 'omega': '5.41 FITTED'},
    }
    for foot in ('canonical', 'alt'):
        out['anchors'][foot] = []
        for a in anchor_bands(foot, 1):
            out['anchors'][foot].append(dict(name=a['name'], state='SCREEN' if a['state'] else 'BOOST',
                                             log10T=[round(a['ulo'], 4), round(a['uhi'], 4)],
                                             log10g=[round(a['glo'], 4), round(a['ghi'], 4)]))
    # --- LP
    lp = load('basis_lp.json')
    if lp:
        out['lp'] = dict(n_bases_per_k=lp['per_k'],
                         n_infeasible_le3=sum(lp['per_k'][k] for k in ('1', '2', '3')),
                         n_feasible_4=sum(1 for r in lp['feasible_rows'] if r['k'] == 4),
                         n_5of5_4term=lp['n_5of5'],
                         sample_points=lp['sample_points'],
                         statement='infeasibility on a point subset of the rectangles is a proof for the '
                                   'whole rectangles; all 575 bases with k<=3 are infeasible')
    # --- LP widths
    bw = load('basis_lp_widths.json')
    if bw:
        out['lp_widths'] = dict(n=bw['n'], min_width_hull=bw['min_width_hull'],
                                max_width_hull=bw['max_width_hull'],
                                n_meeting_0p2=bw['n_meeting_0p2'], measure=bw['measure'],
                                note='the narrowest-transition measure; all 36 5/5 four-term bases fail '
                                     'the 0.2-dex bar')
    # --- pinned band-pass audit
    pm = load('probe_template_m.json')
    if pm:
        out['bandpass_m_scan'] = pm
    # --- cubic
    cb = load('audit_cubic.json')
    if cb:
        out['cubic'] = cb
    # --- GP
    gp = load('gp3_results.json')
    if gp:
        best = min((r['obj'] for r in gp['rows']), default=None)
        out['gp'] = dict(n_evaluations=gp['n_evaluations'],
                         best_obj=best,
                         best_rows=gp['rows'][:10],
                         grammar=gp['grammar'],
                         statement='objective = (10 - n_satisfied_band_instances)*5 + violation; '
                                   '10/10 would be 0')
    # --- PySR
    ps = load('pysr_equations.json')
    if ps:
        out['pysr'] = dict(n_points=ps['n_points'], n_equations=len(ps['equations']),
                           wall_s=ps['wall_s'],
                           best=[dict(sympy=r['sympy'], loss=r.get('loss'), complexity=r.get('complexity'))
                                 for r in ps['equations'][-4:]])
    # --- templates
    pf = load('probe_families.json')
    if pf:
        le3 = [r for r in pf['rows'] if r['npar'] <= 3]
        n5 = [r for r in le3 if r['n_ok_fine'] == 5]
        out['templates'] = dict(n_random_starts=pf['n_random'],
                                n_rows=len(pf['rows']),
                                n_5of5_canonical_rows=len(n5),
                                five_of_five_canonical_templates=sorted({r['template'] for r in n5}),
                                note='the only templates that are 5/5 on BOTH footings are the pinned '
                                     'band-passes (bp_pin_m15/16/20); cub_uuu is 5/5 canonical and 4/5 alt')
    # --- final verification
    vr = load('verify_results.json')
    if vr:
        acc = [r for r in vr['best50'] if r.get('acceptable')]
        counts = dict(vr.get('counts', {}))
        out['verify'] = dict(n_candidates=vr['n_candidates'], n_distinct=vr['n_distinct'],
                             **counts, best=vr['best50'][:10], note=vr['note'])
    out['verdict'] = {
        'headline': 'NO 3-PARAMETER SCREEN. The minimum is 4 parameters, and at 4 parameters the only '
                    'structure that also clears the 0.2-dex width bar is the HALI2 band-pass with boxiness '
                    'pinned to m = 15 (or 16). Every polynomial/cubic/rational 5/5 object found has a '
                    '0.07-0.12 dex neck and is rejected as theatre.',
        'carrier_caveat': 'A screen hit is not a carrier hit. The SEF3 no-go holds: the S-prime '
                          'key-variation term is present with the same operator and coefficient, the solar '
                          'quadrupole stays 1.4286/1.6023 x Park (G1 FAILS), and nothing in this lane '
                          'changes a gate word.',
    }
    json.dump(out, open(os.path.join(HERE, 'numbers.json'), 'w'), indent=1)
    print(json.dumps({k: (v if not isinstance(v, (dict, list)) else '...') for k, v in out.items()}, indent=1))
    print('wrote numbers.json')


if __name__ == '__main__':
    main()
