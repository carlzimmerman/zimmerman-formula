"""OWH10, D7: the controls of the two equal falls at 0.2 of R, 1e11 Msun, once more with smaller cubes and half of every step. No vote.

    python3 -B owh10_fine_controls.py run     one after the other; go on from their saves if they were stopped
    python3 -B owh10_fine_controls.py read    writes owh10_fine_controls.out

Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os
import sys
import time

import owh10
from owh10 import owh9, saves
from owh10_fine import done

NAMES = ["%s_1e11_equal_fifth" % f for f in ("canonical", "alt")]


def run():
    J = owh9.jobs("joint")
    for n in NAMES:
        if not done("fine_joint_" + n):
            saves.run("owh9", J["joint_" + n] + owh9.FINE, os.path.join(owh10.RUNS, "fine_joint_" + n))
            print(time.strftime("%H:%M"), "fine_joint_" + n, "in", flush=True)


def read():
    O = ["OWH10, D7: finer controls. No vote. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"]
    for n in NAMES:
        for w, k in (("fall", "fine_vol_"), ("control", "fine_joint_")):
            r = owh10.read(k + n)
            O.append("  %-28s %-8s %s" % (n, w, "%+.4f at %.0f, edge %+.3f, strays %.4f, knots %.3f" % (r["worst"], r["at"], r["edge"], r["stray"], r["knots"]) if r else "not in"))
    print("\n".join(O)); open(os.path.join(owh10.HERE, "owh10_fine_controls.out"), "w").write("\n".join(O) + "\n")


if __name__ == "__main__":
    run() if sys.argv[1] == "run" else read()
