"""OWH9, departure D6: the older merger falls (OWH3, OWH5, OWH7) once more with their places kept, and a look for calm charge packed tighter than the law allows.

    python3 -B owh9_older.py build
    python3 -B owh9_older.py run [WORKERS]
    python3 -B owh9_older.py grade          writes owh9_older.out

Each program is built from the commit its votes were run with, plus one line that writes out where all bits are at every printed time. If the printed text comes out the same byte for byte as the stored run, it is that run. Knots are read by OWH8's owh8k.py (its departure D11): balls of 1.5 to 20 kpc, 30 bits or more, middle over 10 kpc from both galaxies, own pull over 1.5 a0.
Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
for d in ("OWH3_a_real_collision", "OWH5_only_motion_pays", "OWH7_a_small_halo_falls_in", "OWH8_the_bigger_halo_lies_lower"):
    sys.path.insert(0, os.path.join(HERE, "..", d))
import owh3
import owh5
import owh7
import owh8k

X = os.path.join(HERE, "..", "..", "_external_data")
D = os.path.join(X, "owh9", "older")
INC = os.path.join(HERE, "..", "..", "closure_2026_12_23", "GWP14B_blind_drag_and_breaking")
O3, O7 = "closure_2026_12_24/OWH3_a_real_collision/owh3.c", "closure_2026_12_24/OWH7_a_small_halo_falls_in/owh7.c"
SRC = {"owh3": ("b18a41b06b", O3), "owh5": ("4e5b69b503", O3), "owh7": ("831e46d068", O7), "owh7g": ("0ae6f993f8", O7)}
SETS = [("owh7", "P"), ("owh7g", "Pg"), ("owh3", "vote"), ("owh7", "M"), ("owh5", "vote")]
SAY = {"owh7_P": "OWH7, the pair pays (its good word: 1e11)", "owh7g_Pg": "OWH7's row, warmth of grown halos", "owh3_vote": "OWH3, equal halos", "owh7_M": "OWH7, only motion pays", "owh5_vote": "OWH5, equal halos, only motion pays"}
MOD = {"owh3": owh3, "owh5": owh5, "owh7": owh7, "owh7g": owh7}


def build():
    for e, (h, p) in SRC.items():
        s = subprocess.run(["git", "show", h + ":" + p], cwd=HERE, capture_output=True, text=True, check=True).stdout
        assert s.count("if(show){books(o);") == 1, e
        s = s.replace("if(show){books(o);", owh8k.DUMP)
        if "anc[" not in s.replace(owh8k.DUMP, ""):
            s = s.replace("(double)anc[1],(double)anc[2]", "0.,0.")
        c = os.path.join(D, e + ".c")
        open(c, "w").write(s)
        subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-w", "-I", INC, "-o", os.path.join(D, e), c, "-lm"], check=True)


def names():
    J = [(e, s, n, a) for e, s in SETS for n, a in MOD[e].jobs(s).items()]
    return sorted(J, key=lambda j: (SETS.index((j[0], j[1])), "1e10" in j[2]))


def stored(e, n):
    return os.path.join(X, e.replace("g", ""), "runs", n + ".txt")


def one(j):
    e, s, n, a = j
    p = os.path.join(D, e + "_" + n)
    if os.path.exists(p + ".txt") and "\nRUN" in open(p + ".txt").read():
        return
    with open(p + ".txt", "w") as f:
        subprocess.run([os.path.join(D, e)] + a.split(), stdout=f, stderr=subprocess.STDOUT, env={**os.environ, "SNAP": p + ".snap"})
    print(time.strftime("%H:%M"), e, n, "in", flush=True)


def grade():
    import numpy as np
    owh8k.D = D
    O = []
    say = lambda s: (O.append(s), print(s, flush=True))
    say("OWH9, D6: the older falls with their places kept; is calm charge packed tighter than the law allows? After the fact. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled")
    for e, s in SETS:
        say(SAY[e + "_" + s])
        for f, a0 in owh3.FT.items():
            for M in ("1e11", "1e10"):
                bad = same = seen = 0
                for q in owh3.ORB:
                    n = "%s_%s_%s_%s" % (s, f, M, q)
                    p = os.path.join(D, e + "_" + n)
                    if not os.path.exists(p + ".txt") or "\nRUN" not in open(p + ".txt").read():
                        say("  %-9s %s %-8s not in" % (f, M, q))
                        continue
                    r = owh8k.read(e + "_" + n, float(a0))
                    K = [(h[0],) + owh8k.knots(h, z, float(a0)) for h, z in owh8k.frames(e + "_" + n)]
                    t = open(p + ".txt").read() == open(stored(e, n)).read()
                    b = r["knots"] >= owh8k.SHARE
                    seen, bad, same = seen + 1, bad + b, same + t
                    when = [k[0] for k in K if k[1] >= owh8k.SHARE]
                    say("  %-9s %s %-8s %s, worst %+.3f; share in forbidden balls %.3f in the last billion years, at most %.3f%s; own pull at most %.2f a0; strays %.4f; %s"
                        % (f, M, q, "KNOTS" if b else "clean", r["worst"], r["knots"], r["ever"], " (over .05 from %.2f to %.2f)" % (when[0], when[-1]) if when else "", r["top"], r["stray"], "the stored run, byte for byte" if t else "NOT the stored text"))
                say("  %-9s %s: %d of %d clean, %d of %d the stored run" % (f, M, seen - bad, seen, same, seen))
    open(os.path.join(HERE, "owh9_older.out"), "w").write("\n".join(O) + "\n")


if __name__ == "__main__":
    os.makedirs(D, exist_ok=True)
    if sys.argv[1] == "build":
        build()
    elif sys.argv[1] == "run":
        os.nice(10)
        with ThreadPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 3) as p:
            list(p.map(one, names()))
        print("all in", flush=True)
    else:
        grade()
