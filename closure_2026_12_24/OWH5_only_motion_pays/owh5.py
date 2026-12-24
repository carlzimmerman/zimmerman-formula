"""OWH5: only the motion of a real collision pays for going over; stored warmth never does. FROZEN_CRITERIA.md.

    python3 -B owh5.py build
    python3 -B owh5.py run SETS [WORKERS]     SETS: vote, touch (the row: no line of rest between halos)
    python3 -B owh5.py grade                  writes owh5.out

The program is OWH3's (owh3.c, motion=1), its starts, seeds and reading too. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "OWH3_a_real_collision"))
import owh3

E = os.path.join(HERE, "..", "..", "_external_data", "owh5")
RUNS = os.path.join(E, "runs")
EXE = os.path.join(E, "owh5")
SETS = {"vote": " motion=1", "touch": " motion=1 rest=0"}
FINE = {"1e10": "", "1e11": " resp=1"}  # OWH3, D10


def jobs(s):
    return {n.replace("vote", s, 1): a + FINE[n.split("_")[2]] + SETS[s] for n, a in owh3.jobs("vote").items()}


def one(j):
    p = os.path.join(RUNS, j[0] + ".txt")
    if os.path.exists(p) and "\nRUN" in open(p).read():
        return
    with open(p, "w") as g:
        subprocess.run([EXE] + j[1].split(), stdout=g, stderr=subprocess.STDOUT)
    print(j[0], "in", flush=True)


def load(n):
    owh3.RUNS = RUNS
    r = owh3.load(n)
    if r:
        s = open(os.path.join(RUNS, n + ".txt")).read()
        for k in ("owed", "owmax", "poor", "fell", "lent"):
            r[k] = float(re.search(r"\b%s=(\S+)" % k, s)[1])
    return r


def grade():
    O = []
    say = lambda s: (O.append(s), print(s))
    say("OWH5: only the motion of a real collision pays for one halo. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled")
    say("controls, touches, slopes and sabotage: OWH3's, see its owh3.out")
    for f in owh3.FT:
        W = {}
        for s in SETS:
            h, bad, full, off, own = {}, 0, True, 0, 0
            for m in owh3.MASS:
                k, T = 0, []
                for q in owh3.ORB:
                    r = load("%s_%s_%s_%s" % (s, f, m, q))
                    if not r:
                        full = False
                        T.append(q + ": not run")
                        continue
                    k += r["ok"]
                    o = r["others"][r["lm"].index(r["worst"])]
                    if not r["ok"]:
                        off += 1
                        own += o > .5 * abs(r["worst"])
                    b = r["stray"] >= .05 or r["fell"] > 0 or abs(r["owed"]) >= .01
                    bad += b
                    T.append("%s %+.3f at %.0f%s (others %+.3f, edge %+.2f, left %s/%s, strays %.4f, owed at most %.4f, bits cooled %d, touches too poor %.0e)%s"
                             % (q, r["worst"], r["at"], "" if r["ok"] else " OFF", o, r["edge"], *r["left"], r["stray"], r["owmax"], r["fell"], r["poor"], " KNOWN ANSWER FAILS" if b else ""))
                h[m] = k >= 3
                say("%-9s %-5s %s  %d of 4 on the law  %s" % (f, s, m, k, "; ".join(T)))
            w = "MOTION ALONE MAKES ONE HALO" if all(h.values()) else "IT DOES NOT" if not any(h.values()) else "ONE MASS ONLY (%s)" % [m for m in h if h[m]][0]
            W[s] = "not all run" if not full else "NO WORD (%d runs fail a known answer; without that: %s)" % (bad, w) if bad else w
            say("%-9s %-5s off the law %d, in %d of them more than half of the worst miss is weight of bits that never went over" % (f, s, off, own))
        say("WORD %s: %s; row, bits at rest touch too: %s; one program" % (f, W["vote"], W["touch"]))
    open(os.path.join(HERE, "owh5.out"), "w").write("\n".join(O) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "build":
        os.makedirs(RUNS, exist_ok=True)
        subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-w", "-I", os.path.join(HERE, "..", "..", "closure_2026_12_23", "GWP14B_blind_drag_and_breaking"), "-o", EXE, os.path.join(HERE, "..", "OWH3_a_real_collision", "owh3.c"), "-lm"], check=True)
    elif sys.argv[1] == "run":
        J = [j for s in sys.argv[2].split(",") for j in jobs(s).items()]
        with ThreadPoolExecutor(int(sys.argv[3]) if len(sys.argv) > 3 else 8) as p:
            list(p.map(one, J))
    else:
        grade()
