#!/usr/bin/env python3
"""SR_SCREEN -- PySR with a custom elementwise loss on the frozen ALT1 anchor bands.

The anchors are BAND constraints, not point targets.  They are encoded as a hard
elementwise loss: for a point that must be Newton (target 1) the loss is
relu(0.98 - S)^2; for a point that must be law (target 0) it is relu(S - 0.02)^2.
Points are sampled on a grid over every anchor rectangle of BOTH footings, so a
candidate that satisfies the sample must still be re-scored exactly -- which
verify.py does.  PySR is a proposer here, never the judge.

Operator set: + - * / , square cube exp log sqrt abs inv tanh sigmoid.  The cube
is included deliberately: a cubic in log10 T is the cheapest nested composition
whose level set can cross three times.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault('PYTHON_JULIACALL_HANDLE_SIGNALS', 'yes')

LOSS_JL = r"""
function anchorloss(pred, targ, w)
    # hard band loss PLUS a [0,1] barrier (S is a screen; outside [0,1] is not a screen)
    up = max.(pred .- 1.0, 0.0) .+ max.(-pred, 0.0)
    v = ifelse.(targ .> 0.5, max.(0.98 .- pred, 0.0), max.(pred .- 0.02, 0.0)) .+ up
    return w .* v .^ 2
end
"""


def training_set(nu=11, ng=5):
    from anchor_bands import anchor_bands
    rows = []
    for foot in ('canonical', 'alt'):
        for a in anchor_bands(foot, 1):
            us = np.linspace(a['ulo'], a['uhi'], nu)
            gs = np.linspace(a['glo'], a['ghi'], ng) if a['ghi'] > a['glo'] else np.array([a['glo']])
            for u in us:
                for g in gs:
                    # corners get extra weight: band extrema usually sit there
                    corner = (u == us[0] or u == us[-1]) and (len(gs) == 1 or g == gs[0] or g == gs[-1])
                    rows.append((u + 25.0, g + 10.5, float(a['state']), 4.0 if corner else 1.0))
    X = np.array([[r[0], r[1]] for r in rows])
    y = np.array([r[2] for r in rows])
    w = np.array([r[3] for r in rows])
    return X, y, w


def main():
    from pysr import PySRRegressor
    quick = '--quick' in sys.argv
    X, y, w = training_set(nu=7 if quick else 11, ng=3 if quick else 5)
    print(f"[pysr] {len(y)} anchor points (both footings), {int((y > 0.5).sum())} screen / "
          f"{int((y < 0.5).sum())} boost", flush=True)
    t0 = time.time()
    model = PySRRegressor(
        niterations=8 if quick else 100,
        populations=8 if quick else 24,
        population_size=40 if quick else 90,
        binary_operators=["+", "-", "*", "/"],
        unary_operators=["exp", "log", "square", "cube", "sqrt", "abs", "inv", "tanh",
                         "sigmoid(x) = 1 / (1 + exp(-x))"],
        extra_sympy_mappings={"sigmoid": lambda z: 1 / (1 + __import__('sympy').exp(-z))},
        elementwise_loss=LOSS_JL,
        maxsize=22,
        parsimony=0.0,
        model_selection='best',
        deterministic=True,
        random_state=42,
        temp_equation_file=True,
        parallelism='serial',
        verbosity=1,
    )
    model.fit(X, y, weights=w, variable_names=['U', 'G'])
    eq = model.equations_
    print(f"[pysr] done in {time.time()-t0:.1f}s; {len(eq)} equations on the front", flush=True)
    rows = []
    for i in range(len(eq)):
        try:
            expr = str(model.sympy(i))
        except Exception as e:
            expr = f'<no sympy: {e}>'
        row = eq.iloc[i].to_dict()
        row = {k: (float(v) if isinstance(v, (int, float, np.floating)) else str(v)) for k, v in row.items()}
        row['sympy'] = expr
        rows.append(row)
        print(f"  {i:3d} loss={row.get('loss', float('nan')):.3e} cplx={row.get('complexity')}  {expr}",
              flush=True)
    json.dump(dict(n_points=len(y), equations=rows, wall_s=round(time.time() - t0, 1)),
              open(os.path.join(HERE, 'pysr_equations.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
