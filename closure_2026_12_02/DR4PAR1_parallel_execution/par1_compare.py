#!/usr/bin/env python3
"""DR4PAR1: leaf-by-leaf comparison of two JSON outputs (criteria FROZEN_CRITERIA.md E1 / E2). NEW CODE, read-only on its inputs.

  python3 -B par1_compare.py --ref REF.json --new NEW.json [--measured REGEX ...] [--label TEXT]
Every leaf of both files is flattened to a path (/a/b/0/c). Numeric leaves (int, float, bool) must be EQUAL (Python ==, NaN equal to
NaN at the same path); string leaves are listed where they differ. Paths matching a --measured pattern are machine measurements
(wall times, RSS, timestamps, nice) that differ between any two runs, serial or not: they are counted and listed, never compared.
Exit 0 only if the two path sets are equal and no compared numeric leaf differs.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, math, re


def leaves(x, p=""):
    if isinstance(x, dict):
        for k, v in x.items():
            yield from leaves(v, p + "/" + str(k))
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from leaves(v, p + "/" + str(i))
    else:
        yield p, x


def is_num(v):
    return isinstance(v, (int, float)) and v is not None


def same(a, b):
    if isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b):
        return True
    if isinstance(a, bool) != isinstance(b, bool):
        return False
    return a == b


def compare(ref, new, measured):
    R, N = dict(leaves(ref)), dict(leaves(new))
    meas = [re.compile(m) for m in measured]
    is_meas = lambda k: any(m.search(k) for m in meas)
    only_r, only_n = sorted(set(R) - set(N)), sorted(set(N) - set(R))
    num = [k for k in R if k in N and (is_num(R[k]) or is_num(N[k])) and not is_meas(k)]
    nulls = [k for k in R if k in N and R[k] is None and N[k] is None]
    diff = [k for k in num if not same(R[k], N[k])]
    sdiff = [k for k in R if k in N and isinstance(R[k], str) and not is_meas(k) and R[k] != N[k]]
    mk = [k for k in R if k in N and is_meas(k)]
    return dict(n_ref=len(R), n_new=len(N), n_numeric_compared=len(num), n_numeric_equal=len(num) - len(diff), numeric_differ=diff, n_null_both=len(nulls),
                n_string=sum(1 for k in R if isinstance(R[k], str)), string_differ=sdiff, measured_not_compared=mk, only_in_ref=only_r, only_in_new=only_n,
                identical=(not diff and not only_r and not only_n)), R, N


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True); ap.add_argument("--new", required=True)
    ap.add_argument("--measured", action="append", default=[]); ap.add_argument("--label", default="")
    ap.add_argument("--expected", action="append", default=[], help="numeric leaves that differ BY DESIGN of the route (e.g. a cache-hit count): printed, not counted as a failure")
    ap.add_argument("--extra-ok", action="append", default=[], help="paths present only in the new file for a reason outside the route (e.g. a pinned-file list that grew): printed, not a failure")
    ap.add_argument("--show", type=int, default=40)
    a = ap.parse_args()
    res, R, N = compare(json.load(open(a.ref)), json.load(open(a.new)), a.measured)
    exp = [re.compile(x) for x in a.expected]
    by_design = [k for k in res["numeric_differ"] if any(e.search(k) for e in exp)]
    for k in by_design:
        print(f"   BY DESIGN {k}: ref {R[k]!r} new {N[k]!r}")
    res["numeric_differ"] = [k for k in res["numeric_differ"] if k not in by_design]
    res["n_numeric_equal"] = res["n_numeric_compared"] - len(res["numeric_differ"]) - len(by_design)
    xo = [re.compile(x) for x in a.extra_ok]
    extra_ok = [k for k in res["only_in_new"] if any(e.search(k) for e in xo)]
    for k in extra_ok:
        print(f"   EXTRA PATH (outside the route) {k}")
    res["only_in_new"] = [k for k in res["only_in_new"] if k not in extra_ok]
    res["identical"] = not res["numeric_differ"] and not res["only_in_ref"] and not res["only_in_new"]
    print(f"{a.label}: {res['n_numeric_compared']} numeric leaves compared, {res['n_numeric_equal']} equal, {len(res['numeric_differ'])} differ, {len(by_design)} differ by design of the route; "
          f"paths only in reference {len(res['only_in_ref'])}, only in new {len(res['only_in_new'])}; measured leaves not compared {len(res['measured_not_compared'])}; "
          f"string leaves differing {len(res['string_differ'])} -> {'IDENTICAL' if res['identical'] else 'NOT IDENTICAL'}")
    for k in res["numeric_differ"][:a.show]:
        print(f"   DIFFER {k}: ref {R[k]!r} new {N[k]!r}")
    for k in res["only_in_ref"][:a.show]:
        print(f"   ONLY IN REF {k}")
    for k in res["only_in_new"][:a.show]:
        print(f"   ONLY IN NEW {k}")
    pats = {}
    for k in res["string_differ"]:
        pats.setdefault(re.sub(r"/\d+", "/<i>", k), []).append(k)
    for p, ks in pats.items():
        print(f"   string differs at {len(ks)} path(s) {p}: e.g. ref {R[ks[0]]!r:.100} new {N[ks[0]]!r:.100}")
    mp = sorted({re.sub(r"/\d+", "/<i>", k) for k in res["measured_not_compared"]})
    if mp:
        print(f"   measured (not compared): {mp}")
    return 0 if res["identical"] else 1


if __name__ == "__main__":
    sys.exit(main())
