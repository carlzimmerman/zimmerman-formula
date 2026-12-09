#!/usr/bin/env python3
"""
SR_KAPPA / part 1 -- exhaustive enumerative grammar search for

        kappa = 1/2                    (the law's coefficient, FITTED)
        kappa = 0.4606588659617806     (the Gibbons-Hawking / de Sitter thermal coefficient)

This is the deep companion of HALI2's constant combinator.  The combinator searched only
*monomials* in integer exponents of the named constants (a multiplicative lattice).  Here the
grammar is closed under + - * /, integer powers x^n (|n| = 2..4), sqrt, log and exp, i.e. the
full grammar the Wave-5 brief names, with complexity = expression-tree node count <= 12.

DIMENSIONAL REDUCTION (proof in REPORT.md section 2, reproduced numerically here)
----------------------------------------------------------------------------------
The named constants split into a dimensionless set and five dimensionful ones
(H0, c, G, rho_DE, hbar).  Five constants in a 3-dimensional dimension space leave exactly a
2-dimensional space of dimensionless monomials, spanned by

        b1 = G rho_DE / H0^2          = 0.0817
        b2 = H0^4 hbar / (c^5 rho_DE) = 1.70e-121

A sum requires every term to carry the same dimension vector, so every dimensionally
consistent expression is

        (a unit) x F(pure numbers, b1, b2).

The target is a dimensionless O(1) number, so the unit factor must be 1.  b2^h with h != 0 is
O(1) only if b1 is raised to |g| ~ 111|h| (since log10 b1 = -1.0876, log10 b2 = -120.77),
which is far outside complexity 12.  Hence the target-relevant grammar is exactly
F(pure numbers, b1), and the enumeration below is complete over it at its stated Cmax.

The seven named "pure" constants reduce to four algebraically independent values
{2, pi, e, Z} (8pi/3 = Z^2/4, 32pi/3 = Z^2, 4pi = 2^2 pi).  They are kept as separate atoms
because the brief names them; value-deduplication removes the duplicates automatically, which
only makes the search *cheaper* (a hit that needs 8pi/3 is found at cost 1 instead of 3), so
the no-go is not weakened.

NO NETWORK.  Every number below is computed in this file from the committed constants.
"""
import argparse
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))

# ------------------------------------------------------------------ committed constants
G = 6.674e-11            # m^3 kg^-1 s^-2
C = 2.998e8              # m/s
MPC = 3.0857e22          # m
HBAR = 1.054571817e-34   # J s
A0_CAN = 9.3603e-11      # m/s^2 canonical footing
A0_ALT = 1.1312e-10      # m/s^2 alt footing
H0_PLANCK = 67.4e3 / MPC
H0_SH0ES = 73.0e3 / MPC
OMEGA_L = 0.685
RHO_CAN = 4 * A0_CAN ** 2 / (C ** 2 * G)      # canonical: law at kappa=1/2 inverted
RHO_ALT = 8.532892e-27                        # alt (rho_crit), KAPPA_CLOSURE numbers.json

PI = math.pi
E = math.e
Z = math.sqrt(32 * PI / 3)

B1_CAN = G * RHO_CAN / H0_PLANCK ** 2
B1_ALT = G * RHO_ALT / H0_PLANCK ** 2
B2_CAN = H0_PLANCK ** 4 * HBAR / (C ** 5 * RHO_CAN)

TARGETS = {
    "kappa_law": 0.5,
    "kappa_2pi": math.sqrt(8 * PI / 3) / (2 * PI),   # = Z/(4 pi) = 0.4606588659617806
}
TOL = 1e-6        # the brief's hit criterion, absolute

# ------------------------------------------------------------------ grammar
# atoms: (display name, value, kind).  kind 'pure' = coefficient-free; 'measured' = a
# measured quantity (Omega_L, b1) => any expression containing one is not coefficient-free.
ATOMS = [
    ("2", 2.0, "pure"),
    ("pi", PI, "pure"),
    ("e", E, "pure"),
    ("Z", Z, "pure"),
    ("8pi/3", 8 * PI / 3, "pure"),
    ("32pi/3", 32 * PI / 3, "pure"),
    ("4pi", 4 * PI, "pure"),
    ("1", 1.0, "pure"),
    ("Omega_L", OMEGA_L, "measured"),
    ("b1", B1_CAN, "measured"),
]
OMEGA_L_ONE_ALIAS = ("Omega_L=1", 1.0)   # the second value the brief names; == atom "1"


def atom_table(b1_value):
    out = []
    for name, val, kind in ATOMS:
        if name == "b1":
            val = b1_value
        out.append((name, val, kind))
    return out


KIND = {n: k for n, _, k in ATOMS}   # default; main() overrides with the b1 variant

UNARY_POW = (-4, -3, -2, -1, 2, 3, 4)
UNARY_FUNCS = ("sqrt", "log", "exp")


def op_unary(kind, v):
    try:
        if kind == "sqrt":
            if v < 0:
                return None
            return math.sqrt(v)
        if kind == "log":
            if v <= 0:
                return None
            return math.log(v)
        if kind == "exp":
            if v > 700 or v < -700:
                return None
            return math.exp(v)
    except (ValueError, OverflowError):
        return None
    return None


def op_binary(kind, a, b):
    try:
        if kind == "+":
            return a + b
        if kind == "-":
            return a - b
        if kind == "*":
            return a * b
        if kind == "/":
            if b == 0:
                return None
            return a / b
    except ZeroDivisionError:
        return None
    return None


def op_pow(v, n):
    if v == 0:
        return None
    try:
        return v ** n
    except (OverflowError, ZeroDivisionError):
        return None


# ------------------------------------------------------------------ expression trees
# a node is a tuple: ('leaf', name), ('+', a, b), ('-', a, b), ('*', a, b), ('/', a, b),
# ('sqrt', a), ('log', a), ('exp', a), ('pow', a, n)
def to_str(node):
    t = node[0]
    if t == "leaf":
        return node[1]
    if t in ("+", "-", "*", "/"):
        return "(%s %s %s)" % (to_str(node[1]), t, to_str(node[2]))
    if t == "pow":
        n = node[2]
        s = to_str(node[1])
        if n == -1:
            return "(1/%s)" % s
        if n < 0:
            return "(1/%s^%d)" % (s, -n)
        return "(%s^%d)" % (s, n)
    return "%s(%s)" % (t, to_str(node[1]))


def leaves(node, acc=None):
    if acc is None:
        acc = []
    t = node[0]
    if t == "leaf":
        acc.append(node[1])
    elif t == "pow":
        leaves(node[1], acc)
    elif t in ("sqrt", "log", "exp"):
        leaves(node[1], acc)
    else:
        leaves(node[1], acc)
        leaves(node[2], acc)
    return acc


def kind_of(node, atom_kind):
    ks = {atom_kind.get(n, "?") for n in leaves(node)}
    if "measured" in ks:
        return "measured"
    return "pure"


# ------------------------------------------------------------------ enumeration
# value -> (expr node, cost); one representative per value bucket (cheapest).  Buckets are
# 1e-10 absolute, i.e. 100x finer than the 1e-6 hit tolerance.
SCALE = 1e10
VMAX = 1e7
VMIN = 1e-7


def bucket(v):
    if v != v or v in (float("inf"), float("-inf")):
        return None
    if v == 0.0:
        return 0
    av = abs(v)
    if av > VMAX or av < VMIN:
        return None
    return int(round(v * SCALE))


def generate(cmax, b1_value, verbose=True):
    """Exhaustive enumeration of every distinct value reachable at tree cost <= cmax."""
    atoms = atom_table(b1_value)
    atom_kind = {n: k for n, _, k in atoms}
    levels = {}
    # cost 1
    lvl = {}
    for name, val, kind in atoms:
        k = bucket(val)
        if k is not None and k not in lvl:
            lvl[k] = (("leaf", name), 1)
    levels[1] = lvl
    if verbose:
        print("  cost  1: %8d distinct values" % len(lvl))

    dropped = 0
    for c in range(2, cmax + 1):
        cur = {}
        t0 = time.time()

        def add(k, node):
            nonlocal dropped
            if k is None:
                dropped += 1
                return
            if k not in cur and k not in seen_lower:
                cur[k] = (node, c)

        # values already available at a lower cost must not be re-added (we keep the cheapest)
        seen_lower = set()
        for cc in range(1, c):
            seen_lower.update(levels[cc].keys())

        # unary on exactly cost c-1
        prev = levels[c - 1]
        for k, (node, cost) in prev.items():
            v = k / SCALE
            for f in UNARY_FUNCS:
                r = op_unary(f, v)
                if r is not None:
                    add(bucket(r), (f, node))
            for n in UNARY_POW:
                r = op_pow(v, n)
                if r is not None:
                    add(bucket(r), ("pow", node, n))

        # binary: split c = 1 + c1 + c2
        for c1 in range(1, c - 1):
            c2 = c - 1 - c1
            if c1 > c2:
                continue
            if c1 < c2:
                A = list(levels[c1].items())
                B = list(levels[c2].items())
                for ka, (na, _) in A:
                    va = ka / SCALE
                    for kb, (mb, _) in B:
                        vb = kb / SCALE
                        add(bucket(va + vb), ("+", na, mb))
                        add(bucket(va - vb), ("-", na, mb))
                        add(bucket(va * vb), ("*", na, mb))
                        if vb != 0:
                            add(bucket(va / vb), ("/", na, mb))
                        add(bucket(vb - va), ("-", mb, na))
                        if va != 0:
                            add(bucket(vb / va), ("/", mb, na))
            else:
                items = list(levels[c1].items())
                n = len(items)
                for i in range(n):
                    ka, (na, _) = items[i]
                    va = ka / SCALE
                    for j in range(i, n):
                        kb, (mb, _) = items[j]
                        vb = kb / SCALE
                        add(bucket(va + vb), ("+", na, mb))
                        add(bucket(va * vb), ("*", na, mb))
                        if i != j:
                            add(bucket(va - vb), ("-", na, mb))
                            if vb != 0:
                                add(bucket(va / vb), ("/", na, mb))
                            add(bucket(vb - va), ("-", mb, na))
                            if va != 0:
                                add(bucket(vb / va), ("/", mb, na))
        levels[c] = cur
        if verbose:
            dt = time.time() - t0
            print("  cost %2d: %8d distinct values  (%6.1fs, total %d)"
                  % (c, len(cur), dt, sum(len(levels[cc]) for cc in levels)))
            sys.stdout.flush()
    return levels


def node_json(node):
    """Serialise an expression node to nested lists (JSON-safe)."""
    if node[0] == "leaf":
        return ["leaf", node[1]]
    if node[0] == "pow":
        return ["pow", node_json(node[1]), node[2]]
    if node[0] in ("sqrt", "log", "exp"):
        return [node[0], node_json(node[1])]
    return [node[0], node_json(node[1]), node_json(node[2])]


def build_sorted(levels):
    import numpy as np
    return {c: np.sort(np.fromiter(levels[c].keys(), dtype=np.int64, count=len(levels[c])))
            for c in sorted(levels)}


def scan_hits_fast(levels, sorted_keys, targets, tol=TOL):
    """All distinct values within tol of each target, by level, using sorted key arrays."""
    import numpy as np
    hits = []
    for c in sorted(levels):
        keys = sorted_keys[c]
        for tname, t in targets.items():
            lo = int(round((t - tol) * SCALE))
            hi = int(round((t + tol) * SCALE))
            i0 = int(np.searchsorted(keys, lo, side="left"))
            i1 = int(np.searchsorted(keys, hi, side="right"))
            for k in keys[i0:i1]:
                node, cost = levels[c][int(k)]
                v = int(k) / SCALE
                hits.append(dict(target=tname, target_value=t, value=v,
                                 abs_err=abs(v - t), rel_err=abs(v / t - 1),
                                 complexity=cost, expr=to_str(node), node=node_json(node),
                                 kind=kind_of(node, KIND), leaves=leaves(node)))
    hits.sort(key=lambda h: (h["target"], h["complexity"], h["abs_err"]))
    return hits


def window_counts(sorted_keys, t, windows):
    """Count distinct values in each window width about t, per level."""
    import numpy as np
    out = {}
    for c in sorted(sorted_keys):
        keys = sorted_keys[c]
        row = {}
        for w in windows:
            lo = int(round((t - w) * SCALE))
            hi = int(round((t + w) * SCALE))
            row["%.0e" % w] = int(np.searchsorted(keys, hi, side="right")
                                  - np.searchsorted(keys, lo, side="left"))
        out[str(c)] = row
    return out


def simplest(levels, sorted_keys, t, tol=TOL):
    """Simplest expression (lowest complexity) with |value - t| <= tol."""
    import numpy as np
    for c in sorted(sorted_keys):
        keys = sorted_keys[c]
        lo = int(round((t - tol) * SCALE))
        hi = int(round((t + tol) * SCALE))
        i0 = int(np.searchsorted(keys, lo, side="left"))
        i1 = int(np.searchsorted(keys, hi, side="right"))
        if i0 < i1:
            best = min((int(k) for k in keys[i0:i1]), key=lambda k: abs(k / SCALE - t))
            node, cost = levels[c][best]
            return dict(found=True, complexity=cost, expr=to_str(node), node=node_json(node),
                        value=best / SCALE, abs_err=abs(best / SCALE - t),
                        kind=kind_of(node, KIND), leaves=leaves(node))
    return dict(found=False)


def null_model(sorted_keys, tol=TOL, n_targets=200, lo=0.2, hi=0.8, seed=20261209):
    """The numerology floor: the same grammar counted against random targets."""
    import numpy as np
    rng = np.random.default_rng(seed)
    # log-uniform in [lo, hi] so that the density is sampled the way the combinator did
    rand = np.exp(rng.uniform(math.log(lo), math.log(hi), n_targets))
    counts = {str(c): [] for c in sorted(sorted_keys)}
    for c in sorted(sorted_keys):
        keys = sorted_keys[c]
        for t in rand:
            a = int(round((t - tol) * SCALE))
            b = int(round((t + tol) * SCALE))
            counts[str(c)].append(int(np.searchsorted(keys, b, side="right")
                                      - np.searchsorted(keys, a, side="left")))
    agg = {}
    for c, v in counts.items():
        a = np.array(v)
        agg[c] = dict(mean=float(a.mean()), median=float(np.median(a)), p90=float(np.percentile(a, 90)),
                      max=int(a.max()), frac_zero=float((a == 0).mean()))
    # cumulative
    cum = {}
    for C in sorted(int(k) for k in counts):
        v = np.array([sum(counts[str(c)][i] for c in range(1, C + 1)) for i in range(n_targets)])
        cum[str(C)] = dict(mean=float(v.mean()), median=float(np.median(v)),
                           p90=float(np.percentile(v, 90)), max=int(v.max()))
    return dict(n_targets=n_targets, range=[lo, hi], tol=tol, per_complexity=agg, cumulative=cum,
                random_targets=[float(x) for x in rand])


# ---------------------------------------------------------------------------------------------
# Z COLLISION IN THE RECORD -- load-bearing for reading any formula in this lane.
# The Wave-5 brief lists  Z = sqrt(32 pi/3) = 5.788810  (this is HALI2's Z; used in this file).
# KAPPA_HORIZON section 2 defines  Z = sqrt(8 pi/3) = 2.894405, and KAPPA_CLOSURE's table L8 uses
# the same Z = sqrt(8 pi/3).  The two differ by exactly 2:
#         Z_brief = 2 Z_horizon.
# Both are in the record, under the same letter.  kappa_GHY = Z_brief/(4 pi) = Z_horizon/(2 pi).
# Using the wrong Z in that formula divides kappa by 2 (0.2303 instead of 0.4607) -- the same
# factor-2 slip KAPPA_CLOSURE section 8 flags in the horizon hand-off.  Kept explicit here.
Z_BRIEF = Z                      # sqrt(32 pi/3) = 5.788810
Z_HORIZON = math.sqrt(8 * PI / 3)  # 2.894405 = Z_brief / 2

# numbers the record's kappa ledger names (KAPPA_CLOSURE table 3, KAPPA_HORIZON section 6,
# KAPPA_ACTION section 9).  The census asks: at what complexity does *this* grammar reach each?
RECORD_CENSUS = [
    ("kappa_law (S1' R*=sqrt(8pi/Lambda), Tangherlini)", 0.5),
    ("kappa_GHY = Z_brief/(4 pi) = sqrt(8pi/3)/(2pi) (S1, P-T)", 0.4606588659617806),
    ("kappa_alt footing = 1/(2 sqrt(Omega_L))", 1.0 / (2 * math.sqrt(OMEGA_L))),
    ("kappa = 1 (perfect-fluid channel count)", 1.0),
    ("Verlinde Z_h/6 (dS horizon 1/6) = Z_brief/12", Z_HORIZON / 6),
    ("Verlinde published H0 form = Z_h/(6 sqrt(Omega_L))", Z_HORIZON / (6 * math.sqrt(OMEGA_L))),
    ("Tangherlini at r=L (N=1/2) = Z_h/2 = Z_brief/4", Z_HORIZON / 2),
    ("quarter equipartition (N=1/4) = Z_h/4", Z_HORIZON / 4),
    ("Newtonian ball at R* (4 pi/3)", 4 * PI / 3),
    ("null fluid c_B=1 (3/5)", 0.6),
    ("null fluid c_B=2 (3/7)", 3.0 / 7.0),
    ("DEC-saturating c_B=2 (3/11)", 3.0 / 11.0),
    ("2 pi G rho_DE/H0^2 = 3 Omega_L/4", 3 * OMEGA_L / 4),
    ("the Z-collision slip: kappa_GHY with Z_horizon/(4 pi)", Z_HORIZON / (4 * PI)),
    ("D = 64 pi (the D-language target)", 64 * PI),
    ("32 pi (Lambda l0^2 at kappa=1/2)", 32 * PI),
    ("24 pi^2 (D implied by S1)", 24 * PI * PI),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cmax", type=int, default=7)
    ap.add_argument("--b1", type=float, default=B1_CAN)
    ap.add_argument("--out", default=None)
    ap.add_argument("--no-null", action="store_true")
    args = ap.parse_args()

    global KIND
    KIND = {n: k for n, _, k in atom_table(args.b1)}

    print("=" * 100)
    print("SR_KAPPA enumerative grammar  (cmax=%d, b1=%.10f)" % (args.cmax, args.b1))
    print("=" * 100)
    print("  atoms:")
    for n, v, k in atom_table(args.b1):
        print("    %-12s = %.12g   [%s]" % (n, v, k))
    print("  targets: " + ", ".join("%s=%.15g" % (k, v) for k, v in TARGETS.items()))
    print("  tolerance %.1e absolute; complexity = tree node count" % TOL)

    t0 = time.time()
    levels = generate(args.cmax, args.b1)
    elapsed = time.time() - t0
    sorted_keys = build_sorted(levels)
    hits = scan_hits_fast(levels, sorted_keys, TARGETS)

    sizes = {str(c): len(levels[c]) for c in sorted(levels)}
    total = sum(len(v) for v in levels.values())
    print("\n  value counts by complexity: " + json.dumps(sizes))
    print("  total distinct values: %d   (%.1fs)" % (total, elapsed))
    print("\n  HITS within %.1e: %d" % (TOL, len(hits)))
    for h in hits[:60]:
        print("    C=%-2d %-14s %-46s = %.15g  err %.2e  [%s] leaves=%s"
              % (h["complexity"], h["target"], h["expr"], h["value"], h["abs_err"],
                 h["kind"], ",".join(h["leaves"])))
    if len(hits) > 60:
        print("    ... %d more (all in the JSON)" % (len(hits) - 60))

    # ---- local density about each target: how many distinct values sit within w
    windows = [1e-6, 1e-4, 1e-3, 1e-2]
    dens = {}
    for tn, tv in TARGETS.items():
        dens[tn] = window_counts(sorted_keys, tv, windows)
        print("\n  distinct values within w of %s (%.17g):" % (tn, tv))
        print("    C : " + "".join("%12s" % ("w=%.0e" % w) for w in windows))
        for c in sorted(levels):
            print("    %2d: " % c + "".join("%12d" % dens[tn][str(c)]["%.0e" % w] for w in windows))

    # ---- census: the simplest expression this grammar finds for each number in the record
    census = []
    print("\n  RECORD CENSUS -- simplest expression in this grammar for each named kappa:")
    for label, t in RECORD_CENSUS:
        r = simplest(levels, sorted_keys, t)
        r.update(label=label, target=t)
        census.append(r)
        if r["found"]:
            print("    %-52s %-10.6g  C=%-2d %s" % (label[:52], t, r["complexity"], r["expr"]))
        else:
            print("    %-52s %-10.6g  NOT FOUND <= C%d" % (label[:52], t, args.cmax))

    # ---- census counts: how many distinct values within 1e-6 of each named kappa, per level.
    # This is the fair null for "my target got N hits": every one of these numbers is *also*
    # expressible in the grammar, so it gets the same corridor.  A target that is not
    # expressible gets nothing (see the random-target null below).
    census_counts = {}
    for label, t in RECORD_CENSUS:
        census_counts[label] = window_counts(sorted_keys, t, [TOL])
    out_cc = census_counts

    # ---- null
    null = None
    if not args.no_null:
        null = null_model(sorted_keys)
        print("\n  NULL (200 random targets in [0.2,0.8], same tolerance): hits at complexity <= C")
        print("    C :  " + "".join("%10d" % int(c) for c in range(1, args.cmax + 1)))
        print("    mean " + "".join("%10.2f" % null["cumulative"][str(c)]["mean"]
                                    for c in range(1, args.cmax + 1)))
        print("    p90  " + "".join("%10.1f" % null["cumulative"][str(c)]["p90"]
                                    for c in range(1, args.cmax + 1)))
        print("    max  " + "".join("%10d" % null["cumulative"][str(c)]["max"]
                                    for c in range(1, args.cmax + 1)))
        true_counts = {tn: sum(1 for h in hits if h["target"] == tn) for tn in TARGETS}
        print("    true " + "".join("%10s" % ("%s=%d" % (tn[:6], n)) for tn, n in true_counts.items()))

    out = dict(
        cmax=args.cmax, b1=args.b1, tol=TOL,
        atoms=[dict(name=n, value=v, kind=k) for n, v, k in atom_table(args.b1)],
        targets=TARGETS,
        value_counts_by_complexity=sizes,
        n_distinct_values=total,
        elapsed_s=elapsed,
        hits=hits,
        density=dens,
        census=census,
        census_counts=out_cc,
        null=null,
    )
    path = args.out or os.path.join(HERE, "enum_cmax%d.json" % args.cmax)
    json.dump(out, open(path, "w"), indent=1)
    print("\n  wrote %s" % path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
