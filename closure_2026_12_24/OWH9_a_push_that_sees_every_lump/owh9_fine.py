"""OWH9, after the vote: two falls of each ending once more with smaller cubes and half of every step (FROZEN_CRITERIA.md, section 3; DEPARTURES.md, D10).

    python3 -B owh9_fine.py list            which falls, from the graded vote (owh9.out)
    python3 -B owh9_fine.py run [WORKERS]   runs them; go on from their saves if they were stopped
    python3 -B owh9_fine.py read            writes owh9_fine.out

Which: on each footing and for each ending (on the law, off) the two falls with a reading whose worst miss lies nearest to the line of 0.10 dex. Those nearest run first.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; alpha set by hand; footings never pooled."""
import os
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import owh9
import saves

LINE = .10


def done(n):
    p = os.path.join(owh9.RUNS, n + ".txt")
    return os.path.exists(p) and "\nRUN" in open(p).read()


def chosen():
    s = open(os.path.join(owh9.HERE, "owh9.out")).read()
    V = [(m[1], m[2], float(m[3])) for m in re.finditer(r"^  ((?:canonical|alt)_1e1[01]_\w+) +(on the law|OFF) (\S+) at .*$", s, re.M) if "NO READING" not in m[0]]
    assert len(V) + s.count("; NO READING: ") == 32, "the vote is not all graded"
    out = []
    for f in owh9.A0:
        for end in ("on the law", "OFF"):
            out += sorted((v for v in V if v[0].startswith(f + "_") and v[1] == end), key=lambda v: abs(abs(v[2]) - LINE))[:2]
    return sorted(out, key=lambda v: abs(abs(v[2]) - LINE))


def one(v):
    n = "size_" + v[0]
    if not done("fine_" + n):
        saves.run("owh9", owh9.jobs("size")[n] + owh9.FINE, os.path.join(owh9.RUNS, "fine_" + n))
        print(time.strftime("%H:%M"), "fine_" + n, "in", flush=True)


def read():
    O = ["OWH9 after the vote: smaller cubes and half of every step. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; alpha set by hand; footings never pooled"]
    for f in owh9.A0:
        turned, open_ = 0, 0
        for n, end, miss in chosen():
            if not n.startswith(f + "_"):
                continue
            r = owh9.read("fine_size_" + n)
            other = r and bool(r["ok"]) != (end == "on the law")
            none = r and (r["stray"] >= .05 or r["knots"] >= owh9.owh8k.SHARE)
            w = "not in" if not r else "NO READING, but over the line: counts as turned" if none and other else "NO READING" if none else "TURNED" if other else "stays"
            turned += bool(other)
            open_ += not other and w in ("not in", "NO READING")
            O.append("  %-30s %s %+.3f; finer: %s%s" % (n, end, miss, w, " (%+.4f at %.0f, strays %.4f, knots %.3f)" % (r["worst"], r["at"], r["stray"], r["knots"]) if r else ""))
        O.append("WORD, %s: %s" % (f, "FRAGILE" if turned else "%d without a word" % open_ if open_ else "no fall turned"))
    print("\n".join(O)); open(os.path.join(owh9.HERE, "owh9_fine.out"), "w").write("\n".join(O) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "list":
        for v in chosen():
            print("%-30s %-10s %+.3f" % v)
    elif sys.argv[1] == "run":
        with ThreadPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 2) as p:
            list(p.map(one, chosen()))
        print("all in" if all(done("fine_size_" + v[0]) for v in chosen()) else "NOT all in", flush=True)
    else:
        read()
