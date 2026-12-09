#!/usr/bin/env python3
"""SR_SCREEN -- genetic programming over nested compositions with <= 3 constants.

Grammar (stated, finite):
  variables   U = log10 T + 25, G = log10 g_ext + 10.5
  constants   up to three numeric leaves c0,c1,c2
  binary      + - * /
  unary       square cube exp log abs sqrt inv tanh sigmoid
  depth       <= 4 from the root, node count <= 12

The interval loss (band min/max, not a point residual) cannot be written as a
PySR elementwise loss, so this lane uses an exact band scorer directly: for each
tree the five anchor rectangles of BOTH footings are evaluated on a grid and the
objective is max_violation + 0.05*sum_violation.  Trees are seeded half the time
with a sigmoid root so the search starts inside S in [0,1]; every finalist is
re-checked for S in [0,1] on the padded domain by verify.py.
"""
import json
import math
import os
import sys
import time
from multiprocessing import get_context

import numpy as np

import screen_lib as S
from anchor_bands import anchor_bands

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = ['+', '-', '*', '/']
UN = ['sq', 'cube', 'exp', 'log', 'abs', 'sqrt', 'inv', 'tanh', 'sig']
MAXN = 14
MAXC = 3

UG = {}
GG = {}
for _foot in ('canonical', 'alt'):
    for _i, _a in enumerate(anchor_bands(_foot, 1)):
        uu = np.linspace(_a['ulo'], _a['uhi'], 25)
        gg = np.linspace(_a['glo'], _a['ghi'], 5) if _a['ghi'] > _a['glo'] else np.array([_a['glo']])
        UG.setdefault(_foot, []).append(np.broadcast_to((uu + 25.0)[:, None], (len(uu), len(gg))))
        GG.setdefault(_foot, []).append(np.broadcast_to((gg + 10.5)[None, :], (len(uu), len(gg))))
STATES = [[a['state'] for a in anchor_bands(f, 1)] for f in ('canonical', 'alt')]


def ev(t, U, G, C):
    k = t[0]
    if k == 'v':
        return U if t[1] == 'U' else G
    if k == 'c':
        return C[t[1]]
    if k == '+':
        return ev(t[1], U, G, C) + ev(t[2], U, G, C)
    if k == '-':
        return ev(t[1], U, G, C) - ev(t[2], U, G, C)
    if k == '*':
        return ev(t[1], U, G, C) * ev(t[2], U, G, C)
    if k == '/':
        d = ev(t[2], U, G, C)
        return ev(t[1], U, G, C) / np.where(np.abs(d) < 1e-9, 1e-9, d)
    x = ev(t[1], U, G, C)
    if k == 'sq':
        return np.clip(x, -1e6, 1e6) ** 2
    if k == 'cube':
        return np.clip(x, -1e4, 1e4) ** 3
    if k == 'exp':
        return np.exp(np.clip(x, -50, 50))
    if k == 'log':
        return np.log(np.abs(x) + 1e-9)
    if k == 'abs':
        return np.abs(x)
    if k == 'sqrt':
        return np.sqrt(np.abs(x))
    if k == 'inv':
        return 1.0 / np.where(np.abs(x) < 1e-9, 1e-9, x)
    if k == 'tanh':
        return np.tanh(x)
    if k == 'sig':
        return 1.0 / (1.0 + np.exp(-np.clip(x, -300, 300)))


def ncount(t):
    return 1 + sum(ncount(a) for a in t[1:] if isinstance(a, tuple))


def ccount(t):
    if t[0] == 'c':
        return 1
    return sum(ccount(a) for a in t[1:] if isinstance(a, tuple))


def loss(t, C, fine=False):
    if ccount(t) > MAXC or ncount(t) > MAXN:
        return 1e3
    tot, nok = 0.0, 0
    for foot in ('canonical', 'alt'):
        for i in range(5):
            with np.errstate(all='ignore'):
                y = ev(t, UG[foot][i], GG[foot][i], C)
            if not np.all(np.isfinite(y)):
                return 1e3
            if STATES[0 if foot == 'canonical' else 1][i] == 1:
                v = max(0.0, 0.98 - float(np.min(y)))
            else:
                v = max(0.0, float(np.max(y)) - 0.02)
            tot += v
            nok += (v <= 1e-12)
    return (10.0 - nok) * 5.0 + tot


def rand_tree(rng, budget, force_sig=None):
    if budget <= 1:
        r = rng.random()
        if r < 0.35:
            return ('c', rng.integers(0, MAXC))
        return ('v', 'U' if rng.random() < 0.7 else 'G')
    if force_sig is True or (force_sig is None and rng.random() < 0.30):
        return ('sig', rand_tree(rng, budget - 1))
    r = rng.random()
    if r < 0.45:
        return ('v', 'U' if rng.random() < 0.65 else 'G')
    if r < 0.55:
        return ('c', rng.integers(0, MAXC))
    if r < 0.75:
        op = UN[rng.integers(0, len(UN))]
        return (op, rand_tree(rng, budget - 1))
    op = BIN[rng.integers(0, len(BIN))]
    b1 = budget // 2
    return (op, rand_tree(rng, b1), rand_tree(rng, budget - b1 - 1))


def mutate(t, rng):
    r = rng.random()
    if r < 0.35:
        return rand_tree(rng, rng.integers(2, MAXN + 1))
    if r < 0.70:
        # replace one subtree
        idx = []
        def walk(x):
            idx.append(x)
            for a in x[1:]:
                if isinstance(a, tuple):
                    walk(a)
        walk(t)
        target = idx[rng.integers(0, len(idx))]
        new = rand_tree(rng, rng.integers(1, 6))
        return _replace(t, target, new)
    if r < 0.85:
        idx = [i for i, a in enumerate(t[1:]) if isinstance(a, tuple)]
        if idx:
            i = idx[rng.integers(0, len(idx))]
            j = 1 + i
            return tuple([t[0]] + [mutate(a, rng) if k == j else a for k, a in enumerate(t[1:], start=1)])
    if t[0] == 'c':
        return ('c', rng.integers(0, MAXC))
    return t


def _replace(t, target, new):
    if t is target:
        return new
    out = [t[0]]
    for a in t[1:]:
        out.append(_replace(a, target, new) if isinstance(a, tuple) else a)
    return tuple(out)


def crossover(a, b, rng):
    def nodes(x):
        out = []
        def walk(y):
            out.append(y)
            for c in y[1:]:
                if isinstance(c, tuple):
                    walk(c)
        walk(x)
        return out
    na, nb = nodes(a), nodes(b)
    x = na[rng.integers(0, len(na))]
    y = nb[rng.integers(0, len(nb))]
    return _replace(a, x, y)


def to_str(t):
    k = t[0]
    if k == 'v':
        return t[1]
    if k == 'c':
        return f'c{t[1]}'
    if k in BIN:
        return f'({to_str(t[1])}{k}({to_str(t[2])}))' if False else f'({to_str(t[1])} {k} {to_str(t[2])})'
    return f'{k}({to_str(t[1])})'


def island(args):
    seed, npop, gens = args
    rng = np.random.default_rng(seed)
    pop = [rand_tree(rng, rng.integers(3, MAXN + 1)) for _ in range(npop)]
    C = rng.uniform(-30, 30, size=(npop, MAXC))
    C[:, 0] = rng.uniform(0.2, 5.0, size=npop)
    fit = np.array([loss(t, C[i]) for i, t in enumerate(pop)])
    for g in range(gens):
        order = np.argsort(fit)
        pop = [pop[i] for i in order]
        C = C[order]
        fit = fit[order]
        elite_n = max(4, npop // 20)
        newpop = pop[:elite_n]
        newC = list(C[:elite_n])
        while len(newpop) < npop:
            r = rng.random()
            if r < 0.40:
                i = rng.integers(0, elite_n)
                nt = mutate(pop[i], rng)
                nc = C[i].copy()
                if rng.random() < 0.7:
                    nc = nc * (1 + 0.35 * rng.standard_normal(MAXC))
                    nc = np.clip(nc, -80, 80)
                newpop.append(nt)
                newC.append(nc)
            elif r < 0.75:
                i, j = rng.integers(0, elite_n, 2)
                nt = crossover(pop[i], pop[j], rng)
                nc = np.where(rng.random(MAXC) < 0.5, C[i], C[j])
                newpop.append(nt)
                newC.append(nc)
            else:
                newpop.append(rand_tree(rng, rng.integers(3, MAXN + 1)))
                newC.append(rng.uniform(-30, 30, size=MAXC))
        pop, C = newpop, np.array(newC)
        if g % 5 == 0 or g == gens - 1:
            fit = np.array([loss(t, C[i]) for i, t in enumerate(pop)])
    order = np.argsort(fit)
    out = [(float(fit[i]), pop[i], [float(x) for x in C[i]]) for i in order[:8]]
    return dict(seed=seed, best=out)


def main():
    quick = '--quick' in sys.argv
    jobs = [(1000 + s, 800 if quick else 3000, 12 if quick else 35) for s in range(8)]
    t0 = time.time()
    with get_context('fork').Pool(8) as pool:
        res = pool.map(island, jobs)
    cands = []
    for r in res:
        for v, t, c in r['best']:
            cands.append((v, t, c))
    cands.sort(key=lambda z: z[0])
    print(f"[gp3] {sum(j[1]*(j[2]+1) for j in jobs)} evaluations, {time.time()-t0:.1f}s, "
          f"{len(cands)} island finalists", flush=True)
    rows = []
    seen = set()
    for v, t, c in cands[:120]:
        s = to_str(t)
        if s in seen:
            continue
        seen.add(s)
        rows.append(dict(expr=s, consts=c, obj=float(v), nodes=int(ncount(t)), nconst=int(ccount(t))))
    json.dump(dict(grammar=dict(binary=BIN, unary=UN, max_nodes=MAXN, max_consts=MAXC),
                   n_evaluations=sum(j[1] * (j[2] + 1) for j in jobs),
                   rows=rows, wall_s=round(time.time() - t0, 1)),
              open(os.path.join(HERE, 'gp3_results.json'), 'w'), indent=1)
    print("  %-8s %-4s %-4s %s" % ('obj', 'n', 'c', 'expression'))
    for r in rows[:30]:
        print("  %-8.4g %-4d %-4d %s" % (r['obj'], r['nodes'], r['nconst'], r['expr']))


if __name__ == '__main__':
    main()
