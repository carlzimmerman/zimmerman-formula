#!/usr/bin/env python3
"""
SR_KAPPA / part 3 -- how big is the grammar, and how many hits does it *have* to contain?

The enumerator (`sr_kappa_enum.py`) is exhaustive to complexity 7.  Above that the number of
syntactically distinct expressions in this grammar grows by a factor ~10 per node, so the
grammar cannot be enumerated.  This script does two things that together turn that into a
quantitative statement rather than an apology:

  (1) EXACT COUNT.  T(c) = number of syntactically distinct expression trees of node-cost c
      over the atom set and operator set of the grammar.  T(c) is computed exactly by the
      recursion
          T(1) = n_atoms
          T(c) = n_unary * T(c-1) + n_binary * sum_{c1+c2=c-1} T(c1) T(c2)
      (ordered arguments, so +/* duplicates are counted twice: T is an upper bound on the
      number of distinct expressions, which is the conservative direction for a no-go claim
      about "how many hits exist").

  (2) MONTE-CARLO DENSITY.  Draw expression trees *uniformly at random by cost* (the sampler
      below is exactly uniform over trees of cost c, by the same recursion), evaluate, and
      measure the fraction landing in a wide window around the target.  The local density
      d = count / (N * window) then gives

          P(|f - t| <= 1e-6 | uniform tree of cost c)  ~  2e-6 * d
          expected number of hits at cost c             ~  T(c) * P

      That product is the numerology floor: if it is >> 1, an expression "within 1e-6" is
      guaranteed to exist and finding one is not evidence of anything.

The wide window is used because the density is smooth at that scale and the count is
statistically resolvable; the 1e-6 factor is the brief's tolerance.

No network.
"""
import json
import math
import os
import random
import sys
import time

from sr_kappa_enum import (
    ATOMS, UNARY_FUNCS, UNARY_POW, B1_CAN, TARGETS, atom_table, to_str, kind_of, leaves,
    node_json,
)

HERE = os.path.dirname(os.path.abspath(__file__))
N_UNARY = len(UNARY_FUNCS) + len(UNARY_POW)
N_BINARY = 4


def atom_count(b1=B1_CAN):
    return len(atom_table(b1))


def tree_counts(cmax, n_atoms):
    """Exact number of syntactically distinct trees of node cost exactly c."""
    T = {1: n_atoms}
    for c in range(2, cmax + 1):
        s = N_UNARY * T[c - 1]
        for c1 in range(1, c - 1):
            c2 = c - 1 - c1
            s += N_BINARY * T[c1] * T[c2]
        T[c] = s
    return T


def shape_options(c, T):
    """(kind, weight, payload) decompositions of a tree of cost exactly c."""
    opts = []
    if c == 1:
        return opts
    opts.append(("unary", N_UNARY * T[c - 1], None))
    for c1 in range(1, c - 1):
        c2 = c - 1 - c1
        w = N_BINARY * T[c1] * T[c2]
        if w:
            opts.append(("binary", w, (c1, c2)))
    return opts


def sample_tree(c, T, rng, atoms, cum_cache):
    """Uniform random tree of node cost exactly c."""
    if c == 1:
        return ("leaf", atoms[rng.randrange(len(atoms))][0])
    opts = cum_cache[c]
    tot = opts[-1][1]
    r = rng.random() * tot
    pick = opts[-1]
    for o in opts:
        if r < o[1]:
            pick = o
            break
    if pick[0] == "unary":
        child = sample_tree(c - 1, T, rng, atoms, cum_cache)
        if rng.random() < len(UNARY_FUNCS) / N_UNARY:
            f = UNARY_FUNCS[rng.randrange(len(UNARY_FUNCS))]
            return (f, child)
        n = UNARY_POW[rng.randrange(len(UNARY_POW))]
        return ("pow", child, n)
    else:
        c1, c2 = pick[2]
        a = sample_tree(c1, T, rng, atoms, cum_cache)
        b = sample_tree(c2, T, rng, atoms, cum_cache)
        op = ("+", "-", "*", "/")[rng.randrange(4)]
        return (op, a, b)


def evaluate(node, val):
    t = node[0]
    if t == "leaf":
        return val[node[1]]
    if t == "pow":
        v = evaluate(node[1], val)
        if v is None or v == 0:
            return None
        try:
            return v ** node[2]
        except (OverflowError, ZeroDivisionError):
            return None
    if t in ("sqrt", "log", "exp"):
        v = evaluate(node[1], val)
        if v is None:
            return None
        try:
            if t == "sqrt":
                return math.sqrt(v) if v >= 0 else None
            if t == "log":
                return math.log(v) if v > 0 else None
            return math.exp(v) if -700 < v < 700 else None
        except (ValueError, OverflowError):
            return None
    a = evaluate(node[1], val)
    if a is None:
        return None
    b = evaluate(node[2], val)
    if b is None:
        return None
    try:
        if t == "+":
            return a + b
        if t == "-":
            return a - b
        if t == "*":
            return a * b
        if b == 0:
            return None
        return a / b
    except (OverflowError, ZeroDivisionError):
        return None


def main():
    cmax = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    ndraw = int(sys.argv[2]) if len(sys.argv) > 2 else 200000
    rng = random.Random(20261209)

    atoms = atom_table(B1_CAN)
    val = {n: v for n, v, _ in atoms}
    natoms = len(atoms)
    T = tree_counts(cmax, natoms)
    print("=" * 100)
    print("SR_KAPPA grammar size and numerology floor  (cmax=%d, %d draws/complexity)" % (cmax, ndraw))
    print("=" * 100)
    print("  n_atoms=%d  n_unary=%d  n_binary=%d" % (natoms, N_UNARY, N_BINARY))
    print("\n  exact number of syntactically distinct trees T(c):")
    for c in range(1, cmax + 1):
        print("    c=%2d  T=%s" % (c, "{:,}".format(T[c])))

    cum_cache = {}
    for c in range(2, cmax + 1):
        opts = shape_options(c, T)
        acc = []
        s = 0
        for o in opts:
            s += o[1]
            acc.append((o[0], s, o[2]))
        cum_cache[c] = acc

    windows = [(0.45, 0.55), (0.40, 0.60), (0.30, 0.70)]
    out = dict(cmax=cmax, ndraw=ndraw, n_atoms=natoms, n_unary=N_UNARY, n_binary=N_BINARY,
               tree_counts={str(c): T[c] for c in T}, density={}, hits=[])
    print("\n  Monte-Carlo: fraction of uniform trees of cost c whose value lands in a window")
    for c in range(6, cmax + 1):
        t0 = time.time()
        counts = [0] * len(windows)
        nvalid = 0
        best = None
        best_node = None
        hits = []
        for _ in range(ndraw):
            tr = sample_tree(c, T, rng, atoms, cum_cache)
            v = evaluate(tr, val)
            if v is None or not math.isfinite(v) or v == 0:
                continue
            nvalid += 1
            for i, (lo, hi) in enumerate(windows):
                if lo <= v <= hi:
                    counts[i] += 1
            for tn, tv in TARGETS.items():
                if abs(v - tv) <= 1e-6:
                    hits.append(dict(target=tn, value=v, abs_err=abs(v - tv),
                                     complexity=c, expr=to_str(tr), node=node_json(tr),
                                     kind=kind_of(tr, {n: k for n, _, k in atoms}),
                                     leaves=leaves(tr)))
            if best is None or abs(v - 0.4606588659617806) < best:
                best = abs(v - 0.4606588659617806)
                best_node = tr
        # density per unit from the widest window, and the implied hits
        row = dict(nvalid=nvalid,
                   counts={("%.2f-%.2f" % w): n for w, n in zip(windows, counts)},
                   seconds=time.time() - t0, closest=best,
                   closest_expr=to_str(best_node) if best_node else None,
                   n_hits_exact=len(hits))
        dens = []
        for (lo, hi), n in zip(windows, counts):
            dens.append(n / (max(nvalid, 1) * (hi - lo)))
        row["density_per_unit"] = {"%.2f-%.2f" % w: d for w, d in zip(windows, dens)}
        d = max(dens)          # the most conservative (largest) local density estimate
        row["density_used"] = d
        row["P_hit_1e-6"] = 2e-6 * d
        row["expected_hits"] = T[c] * 2e-6 * d
        out["density"][str(c)] = row
        out["hits"].extend(hits)
        print("    c=%2d  valid=%7d  in[.45,.55]=%6d  in[.4,.6]=%6d  d=%.3e  P(1e-6)=%.2e  E[hits]=%.3e  %.0fs"
              % (c, nvalid, counts[0], counts[1], d, 2e-6 * d, T[c] * 2e-6 * d,
                 row["seconds"]))
        sys.stdout.flush()

    out["hits"].sort(key=lambda h: h["complexity"])
    print("\n  random-sample hits within 1e-6: %d" % len(out["hits"]))
    for h in out["hits"][:40]:
        print("    c=%2d %-10s %-46s = %.15g err %.2e"
              % (h["complexity"], h["target"], h["expr"], h["value"], h["abs_err"]))
    path = os.path.join(HERE, "sampler_results.json")
    json.dump(out, open(path, "w"), indent=1)
    print("\n  wrote %s" % path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
