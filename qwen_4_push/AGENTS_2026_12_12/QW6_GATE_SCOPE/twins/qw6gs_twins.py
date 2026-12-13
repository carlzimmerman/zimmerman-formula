#!/usr/bin/env python3
"""QW6_GATE_SCOPE twins: three mutants of the joint allocation, each of which must FAIL on
content against the frozen criteria (G6 of FROZEN_CRITERIA.md).

T1 T-IGNORE-OVERLAP : count every host's shell inventory in full, no shared-cell cap.
T2 T-NEG-DENSITY    : let each host draw more than its accessible inventory (uniform draw).
T3 T-DROP-CAP       : remove the cell -> sink capacity (unbounded inventory).

usage: python3 -B twins/qw6gs_twins.py
Information only; adopts nothing; changes no gate word.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw6gs_common as C
import qw6gs_g11a as G

OUT = []
RES = {'lane': 'QW6_GATE_SCOPE', 'twins': {}}


def P(s=''):
    print(s, flush=True)
    OUT.append(str(s))


def verdict(name, failure, **kw):
    ok = bool(failure)
    RES['twins'][name] = dict(failed_as_required=ok, **kw)
    P(f'  {name}: {"TWIN FAILS AS REQUIRED" if ok else "TWIN PASSES — CRITERIA WRONG"} '
      + ' '.join(f'{k}={v}' for k, v in kw.items()))
    return ok


def main():
    P('QW6_GATE_SCOPE · twins (each must FAIL on content)')
    H = G.cfg()
    comp = C.jload(G.COMP)
    F = C.jload(G.SUPPLY)['supply']['canonical|0.3']['F']
    cat = G.make_catalog(0.3, G.X_NODE['canonical'], comp, H, 'poisson', 0)

    # the true verdict on this catalog (the frozen test)
    true_pairs = G.exact_pairs(cat, F)
    true_flow = G.flow_solve(cat, F)
    P(f'  baseline (seed 0, z = 0.3): exact pair cut {true_pairs["n_pairs_fail"]},'
      f' flow {true_flow["flow"]}/{true_flow["demand"]} saturated={true_flow["saturated"]}')

    # ---------------------------------------------------------------- T1 ignore overlap
    dem = G.demands(cat, F)
    V = cat['V']
    t1_claims = bool(np.all(dem <= V * (1 + 1e-12)))          # every host "covered" by its own shell
    cover = true_flow['cover'].astype(float) / 64.0
    mult = cover.sum(axis=0)                                   # fractional multiplicity per cell
    n_over = int((mult > 1 + 1e-9).sum())
    excess = float(np.clip(mult - 1.0, 0, None).sum())
    verdict('T1_ignore_overlap', t1_claims and n_over > 0,
            twin_declares_saturated=t1_claims,
            overcovered_cells=n_over, overcovered_volume_Mpc3=round(excess * true_flow['h'] ** 3, 2),
            note='counts the shared field once per host; violates the cell cap')

    # ---------------------------------------------------------------- T2 negative density
    # each host spreads its demand uniformly over its own shell (no cell cap at all)
    load = np.zeros(true_flow['ncell'])
    for i in range(len(dem)):
        c = cover[i]
        s = c.sum()
        if s > 0:
            load += dem[i] * c / s
    rho_final = 1.0 - load                                   # cell inventory normalized to 1
    rho_final[np.abs(load) < 1e-12] = 1.0
    worst = float(rho_final.min())
    n_neg = int((rho_final < -1e-9).sum())
    verdict('T2_neg_density', n_neg > 0,
            min_final_density=round(worst, 6), cells_negative=n_neg,
            note='allows a withdrawal above the cell inventory: final density negative')

    # ---------------------------------------------------------------- T3 drop the cap
    t3 = G.flow_solve(cat, F, drop_cap=True)
    verdict('T3_drop_cap', t3['saturated'] and t3['n_over'] > 0,
            flow=t3['flow'], demand=t3['demand'], overcovered_cells=t3['n_over'],
            max_cell_over=round(t3['max_over'], 1),
            note='unbounded cell capacity: saturates by overdrawing cells')

    ok = all(v['failed_as_required'] for v in RES['twins'].values())
    P(f'twins failing as required: {sum(v["failed_as_required"] for v in RES["twins"].values())}/3')
    RES['all_failed_as_required'] = ok
    return RES


if __name__ == '__main__':
    res = main()
    (LANE / 'QW6GS_TWINS.out').write_text('\n'.join(OUT) + '\n' + C.TERM + '\n')
    res['termination'] = C.TERM
    (HERE / 'QW6GS_TWINS.json').write_text(json.dumps(res, indent=1, allow_nan=False) + '\n')
    print(C.TERM)
    sys.exit(0 if res['all_failed_as_required'] else 1)
