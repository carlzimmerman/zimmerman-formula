#!/usr/bin/env python3
"""WRD1: checks written so that they cannot fail: the condition is the bare word True, or compares an expression with itself.
    python3 -I wrd1_selfcheck.py > wrd1_selfcheck.out
Reads every lane program in closure_2026_1*. A True may stand in a branch that is reached only if the test went right; those are listed too. Information only; adopts nothing; moves no gate word."""
import ast, collections, multiprocessing, os, subprocess, sys
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../.."); NAMES = {"check", "chk", "ck", "test", "ok", "gate", "assert_", "line", "verify", "expect"}; REL = {"rel", "isclose", "allclose", "close", "relerr", "reldiff", "rdiff"}
name = lambda c: getattr(c.func, "id", getattr(c.func, "attr", "")); same = lambda a, b: ast.dump(a) == ast.dump(b) and not isinstance(a, ast.Constant)
def always(n):
    if isinstance(n, ast.Constant) and n.value is True: return "the bare word True"
    if isinstance(n, ast.Compare) and len(n.ops) == 1:
        a, b = n.left, n.comparators[0]
        if isinstance(n.ops[0], (ast.Eq, ast.LtE, ast.GtE, ast.Is)) and same(a, b): return "a == a"
        for y in [*ast.walk(a), *ast.walk(b)]:
            if isinstance(y, ast.BinOp) and isinstance(y.op, ast.Sub) and same(y.left, y.right): return "a - a"
            if isinstance(y, ast.Call) and len(y.args) >= 2 and name(y) in REL and same(*y.args[:2]): return "rel(a, a)"
    if isinstance(n, ast.BoolOp) and (all if isinstance(n.op, ast.And) else any)(always(v) for v in n.values): return "every way round"
def read(f):
    try: T = ast.parse(open(os.path.join(R, f), errors="replace").read())
    except Exception: return f, 0, None
    n, hit = 0, []
    for c in ast.walk(T):
        if isinstance(c, ast.Call) and name(c) in NAMES and len(c.args) >= 2:
            n += 1; s = next((s for s in map(always, c.args[1:3]) if s), None)
        elif isinstance(c, ast.Assert): s = always(c.test)
        else: continue
        if s: hit.append(f"{c.lineno}: {s} | {ast.unparse(c)[:150]}")
    return f, n, hit
if __name__ == "__main__":
    F = [f for f in subprocess.run(["git", "-C", R, "ls-files", "closure_2026_1*/*.py"], capture_output=True, text=True).stdout.split("\n") if f]
    with multiprocessing.Pool(4) as P: X = P.map(read, F, 40)
    h = [(f, v) for f, _, v in X if v]; print(f"{len(F)} programs, {sum(v is None for *_, v in X)} not readable, {sum(n for _, n, _ in X)} checks looked at; {sum(len(v) for _, v in h)} cannot fail as written, in {len(h)} programs")
    for f, v in sorted(h): print(f, *v, sep="\n    ")
