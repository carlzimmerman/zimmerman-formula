#!/usr/bin/env python3
"""Make a seeded click-engine island: for each key of a source run, the population is replaced
by mutations of the key's best-score hall formula (click-closeness score, not search chi2).
Everything else (nulls, hof, split/shuffle, gen counter) is carried over from the source state.

Usage: python3 make_seeded_island.py SRC_RUN NEW_RUN SEED
(writes <LAB>/click_runs_v3/<NEW_RUN>/state.pkl; run it with the same CLICK_TARGETS as SRC)."""
import os
import pickle
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import click_engine_v3 as E  # noqa: E402

RUNSDIR = os.environ.get('CLICK_RUNS_V3', os.path.join(E.LAB, 'click_runs_v3'))
UN = {'neg', 'log', 'exp', 'sqrt', 'tanh', 'sq'}
BI = {'add', 'sub', 'mul', 'div', 'min', 'max'}


def parse_show(s):
    """Parse the engine's show() text back into a tree."""
    s = s.strip()

    def go(i):
        if s[i] == '(':
            depth, j = 0, i
            while True:
                depth += ('(' == s[j]) - (')' == s[j]); j += 1
                if depth == 0: break
            return go(i + 1), j + 1
        # name(args) or literal / var
        j = i
        while j < len(s) and (s[j].isalnum() or s[j] in '_.+-'):
            j += 1
        tok = s[i:j]
        if j < len(s) and s[j] == '(':
            args, k = [], j + 1
            while True:
                a, k = go(k); args.append(a)
                if s[k] == ',': k += 2; continue
                assert s[k] == ')', s[i:k + 5]
                k += 1; break
            if len(args) == 1:
                return ('u', tok, args[0]), k
            if len(args) == 2 and tok in BI:
                return ('b', tok, args[0], args[1]), k
            if len(args) == 1 and tok in UN:
                return ('u', tok, args[0]), k
            raise ValueError(tok)
        if tok == '-' and i + 1 < len(s):
            v, k = go(i + 1); return ('u', 'neg', v), k
        try:
            return ('c', float(tok)), j
        except ValueError:
            if tok in E.VARS:
                return ('v', tok), j
            raise ValueError(tok)

    t, k = go(0)
    assert k == len(s), (k, len(s))
    return t


def score(e):
    return max(e['sealed'] / e['family_means'], e['sealed'] / e['law_alone'],
               e['sealed'] / (0.8 * e['null_sealed']),
               max(abs(v) for v in e['family_z'].values()) / 2)


def main():
    src, dst, seed = sys.argv[1], sys.argv[2], int(sys.argv[3])
    st = pickle.load(open(os.path.join(RUNSDIR, src, 'state.pkl'), 'rb'))
    rng = random.Random(seed)
    print(f"source {src}: gen {st['gen']} evals {st['evals']}; seed {seed}")
    for key in list(st['pops']):
        h = st['hof'][key]
        best = min(h, key=score)
        tree = parse_show(best['formula'])
        assert E.show(tree) == best['formula'], (E.show(tree), best['formula'])
        pop = []
        for _ in range(len(st['pops'][key])):
            t = tree
            for _ in range(rng.choice([1, 1, 2, 2, 3, 4])):
                t = E.mutate(rng, t)
            pop.append(t)
        st['pops'][key] = pop
        print(f"  {key}: seeded {len(pop)} mutants of gen-{best['gen']} formula (score {score(best):.3f}): {best['formula'][:90]}")
    st['rng'] = rng.getstate()
    os.makedirs(os.path.join(RUNSDIR, dst), exist_ok=True)
    pickle.dump(st, open(os.path.join(RUNSDIR, dst, 'state.pkl'), 'wb'))
    print(f"wrote {RUNSDIR}/{dst}/state.pkl; hof {[len(v) for v in st['hof'].values()]}")


if __name__ == '__main__':
    main()
