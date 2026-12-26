"""OWH10, after the vote: two falls of each ending once more with smaller cubes and half of every step (FROZEN_CRITERIA.md, section 5; DEPARTURES.md, D6).

    python3 -B owh10_fine.py list            which falls, from the runs that voted
    python3 -B owh10_fine.py run [WORKERS]   runs them; go on from their saves if they were stopped
    python3 -B owh10_fine.py read            writes owh10_fine.out

Which two is fixed here: on each footing and for each ending (on the law, off) the two whose worst miss lies nearest to the line of 0.10 dex, so those most likely to turn. Head-on falls count like the others.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; B set by hand; footings never pooled."""
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import owh10
from owh10 import owh9, saves

LINE = .10


KEPT = []


def done(n):
    return any(os.path.exists(q) and "\nRUN" in open(q).read() for q in (os.path.join(owh10.RUNS, n + s) for s in (".txt", "_half.txt")))


def chosen():
    if KEPT:  # reading a fall takes seconds: once is enough
        return KEPT
    J = {**owh10.jobs("head_on"), **owh10.jobs("others")}
    out = [n for n in J if not done(n)]
    assert not out, "not all in: " + ", ".join(out)
    with ProcessPoolExecutor(4) as p:
        R = dict(zip(J, p.map(owh10.read, J)))
    out = []
    for f in owh10.A0:
        for end in (True, False):
            L = sorted((n for n in J if n.startswith("vol_%s_" % f) and R[n]["stray"] < .05 and bool(R[n]["ok"]) == end), key=lambda n: abs(abs(R[n]["worst"]) - LINE))
            out += [(n, J[n] + owh9.FINE, R[n]) for n in L[:2]]
    KEPT[:] = out
    return out


def one(j):
    n, a, _ = j
    p = os.path.join(owh10.RUNS, "fine_" + n)
    if not done("fine_" + n):
        saves.run("owh10", a, p)
        print(time.strftime("%H:%M"), "fine_" + n, "in", flush=True)


def read():
    O = ["OWH10 after the vote: smaller cubes and half of every step. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; B set by hand; footings never pooled"]
    for f in owh10.A0:
        turned, open_ = 0, 0
        for n, _, old in chosen():
            if not n.startswith("vol_%s_" % f):
                continue
            r = owh10.read("fine_" + n)
            w = "not in" if not r else "NO READING" if r["stray"] >= .05 or r["knots"] >= owh10.owh8k.SHARE else "TURNED" if bool(r["ok"]) != bool(old["ok"]) else "stays"
            turned += w == "TURNED"; open_ += w in ("not in", "NO READING")
            O.append("  %-36s %s %+.3f at %.0f; finer: %s%s" % (n, "on the law" if old["ok"] else "OFF", old["worst"], old["at"], w, " (%+.3f at %.0f, strays %.4f, knots %.3f)" % (r["worst"], r["at"], r["stray"], r["knots"]) if r else ""))
        O.append("WORD, %s: %s" % (f, "FRAGILE" if turned else "%d without a word" % open_ if open_ else "no fall turned"))
    print("\n".join(O)); open(os.path.join(owh10.HERE, "owh10_fine.out"), "w").write("\n".join(O) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "list":
        for n, a, r in chosen():
            print("%-36s %+.4f | %s" % (n, r["worst"], a))
    elif sys.argv[1] == "run":
        with ThreadPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 2) as p:
            list(p.map(one, chosen()))
        print("all in", flush=True)
    else:
        read()
