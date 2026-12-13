#!/usr/bin/env python3
"""QW6_GATE_SCOPE · assemble the two frozen words from the committed JSONs.

Reads QW6_GATE_SCOPE_results.json (both tests), twins/QW6GS_TWINS.json and
twins/controls/QW6GS_CONTROLS.out, checks the frozen verdict mapping of FROZEN_CRITERIA.md
and prints the lane's two words with the headline numbers.

usage: python3 -B scripts/qw6gs_assemble.py
Information only; adopts nothing; changes no gate word.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(HERE))
import qw6gs_common as C

OUT = []


def P(s=''):
    print(s, flush=True)
    OUT.append(str(s))


def main():
    res = C.jload(LANE / 'QW6_GATE_SCOPE_results.json')
    tw = C.jload(LANE / 'twins' / 'QW6GS_TWINS.json')
    g10, g11 = res['g10c'], res['g11a']
    P('QW6_GATE_SCOPE · assemble (mechanical words from the committed results)')
    P('')
    c10 = g10['checks']
    P(f'Test 1 (G10c): {g10["verdict"]} — {sum(v["ok"] for v in c10.values())}/{len(c10)} checks PASS')
    P(f'   upper endpoints {g10["numbers"]["upper"]["canonical"]:.6f} /'
      f' {g10["numbers"]["upper"]["alt"]:.6f} vs -0.10 -> deficits'
      f' {g10["numbers"]["u_canonical"]:.6f} / {g10["numbers"]["u_alt"]:.6f} dex')
    P(f'   median distances {g10["numbers"]["m_canonical"]:.4f} / {g10["numbers"]["m_alt"]:.4f} dex'
      f' (NOT endpoint deficits)')
    P(f'   rescale q {100 * g10["numbers"]["q"]["canonical"]:.2f}% /'
      f' {100 * g10["numbers"]["q"]["alt"]:.2f}% of predicted g')
    P(f'   fixed-seed M {g10["numbers"]["seeded"]} all < 100')
    c11 = g11['checks']
    P(f'Test 2 (G11a): {g11["verdict"]} — {sum(v["ok"] for v in c11.values())}/{len(c11)} checks PASS')
    P(f'   aggregate F {g11["numbers"]["supply"]["canonical|0.3"]["F"]:.5f},'
      f' S {g11["numbers"]["supply"]["canonical|0.3"]["S"]:.5f},'
      f' demand {g11["numbers"]["supply"]["canonical|0.3"]["extra"]:.5f},'
      f' available {g11["numbers"]["supply"]["canonical|0.3"]["available"]:.5f}')
    P(f'   local lightest debit {100 * g11["numbers"]["local"]["0.3"]["d08"]:.2f}% (z=0.3),'
      f' {100 * g11["numbers"]["local"]["0.0"]["d08"]:.2f}% (z=0)')
    P(f'   two-host bound {g11["numbers"]["bound"]["0.3"]["cmax"]:.10f} /'
      f' {g11["numbers"]["bound"]["0.0"]["cmax"]:.10f}')
    for k, v in g11['numbers']['catalog'].items():
        if k.startswith('lattice'):
            P(f'   {k}: flow {v["flow"]}/{v["demand"]}, cells over {v["cells_over"]},'
              f' pair fails {v["pair_fails"]}')
        else:
            P(f'   {k}: deficient seeds {v["deficient_seeds"]}/{v["seeds"]},'
              f' seed 0 unsatisfied demand {v["seed0"]["unsat_dem"]:.2f} Mpc^3')

    checks = {
        'g10c_word_is_frozen_mapping': g10['verdict'] in ('VERIFIED', 'CONTRADICTED'),
        'g10c_all_checks': all(v['ok'] for v in c10.values()),
        'g11a_word_is_frozen_mapping': g11['verdict'] in ('PASS', 'NO-GO', 'CONTRADICTED'),
        'g11a_all_checks': all(v['ok'] for v in c11.values()),
        'twins_3_of_3': tw.get('all_failed_as_required') is True and len(tw['twins']) == 3,
        'controls_8_of_8': (LANE / 'twins' / 'controls' / 'QW6GS_CONTROLS.out').read_text().count(': PASS') == 8,
        'footings_separate': all(any(f in k for f in C.FOOTS) for k in g11['numbers']['catalog']),
    }
    for k, v in checks.items():
        P(f'  ASSEMBLE {k}: {"PASS" if v else "FAIL"}')
    ok = all(checks.values())
    P('')
    P(f'WORDS: Test 1 (G10c) {g10["verdict"]}; Test 2 (G11a) {g11["verdict"]}')
    P('QW6_GATE_SCOPE ASSEMBLE OK' if ok else 'QW6_GATE_SCOPE ASSEMBLE FAILED')
    return ok, checks


if __name__ == '__main__':
    ok, checks = main()
    (LANE / 'QW6GS_ASSEMBLE.out').write_text('\n'.join(OUT) + '\n' + C.TERM + '\n')
    print(C.TERM)
    sys.exit(0 if ok else 1)
