"""LBL2, rows without a vote (DEPARTURES.md, D1): the same falls with the sixth of the rule put to a third and to a twelfth, another draw, and halves that pass each other.

    python3 -B lbl2_rows.py build | same | list | run [WORKERS] | run2 [WORKERS] | table

The program is lbl2.m with one more number, six = (1/share)^2, in the two places where the sixth stands (the halos at rest against each other; a bit at rest in its own). six=36 is lbl2.m itself: `same` compares.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
import lbl2
from lbl2 import E, HERE, ROOT, SET, rep

EXE = os.path.join(E, "lbl2_rows")
BASE = "tr=.1 mb=1e10" + SET + " rule=1 wb=750"
ROWS = {
    "1e10_equal_third": BASE + " six=9",
    "1e10_equal_twelfth": BASE + " six=144",
    "1e10_small_third": BASE + " f=.15 six=9",
    "1e10_small_twelfth": BASE + " f=.15 six=144",
    "1e10_equal_draw2": BASE.replace("seed=1", "seed=2") + " six=36",
    "1e10_equal_tenth": BASE.replace("rp=0", "rp=.1") + " six=36",
    "1e10_small_tenth": BASE.replace("rp=0", "rp=.1") + " f=.15 six=36",
    "1e10_equal_fifth": BASE.replace("rp=0", "rp=.2") + " six=36",
}
BIG = BASE.replace("mb=1e10", "mb=1e11 resp=1") + " six=36"
ROWS2 = {                                                         # DEPARTURES.md, D3
    "1e11_equal_draw2": BIG.replace("seed=1", "seed=2"),
    "1e11_equal_900": BIG.replace("wb=750", "wb=900"),
}


def build():
    s = open(os.path.join(HERE, "lbl2.m")).read()
    s = rep(rep(s, "36*sq3(", "SIX*sq3(", 4), "static int RULE=0,YOK=0;", "static double SIX=36;static int RULE=0,YOK=0;")
    s = rep(s, 'P_("rule",RULE)', 'P_("rule",RULE)P_("six",SIX)')
    c = os.path.join(E, "lbl2_rows.m")
    open(c, "w").write(s)
    subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-fobjc-arc", "-w", "-I", os.path.join(ROOT, "closure_2026_12_23", "GWP14B_blind_drag_and_breaking"), "-framework", "Metal", "-framework", "Foundation", "-o", EXE, c], check=True)


if __name__ == "__main__":
    lbl2.EXE, w = EXE, sys.argv[1]
    if w == "build":
        build()
    elif w == "same":
        a = BASE.replace("tend=4", "tend=.06").replace("tr=.1", "tr=.03")
        x, y = (subprocess.run([e] + a.split(), capture_output=True, text=True, env={**os.environ, "SNAP": "/dev/null"}).stdout for e in (EXE, os.path.join(E, "lbl2")))
        print("six=36 against lbl2.m: %s (%d letters)" % ("the same, letter for letter" if x == y and len(x) > 50 else "NOT THE SAME", len(x)))
    elif w == "list":
        for n, a in {**ROWS, **ROWS2}.items():
            print(n, "|", a)
    elif w in ("run", "run2"):
        with ThreadPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 2) as p:
            list(p.map(lbl2.one, (ROWS if w == "run" else ROWS2).items()))
        print("all in", flush=True)
    else:
        O = ["LBL2, rows without a vote: what hangs on the sixth, on the draw, on a fall past each other and on the speed at which bits break. Alt, 4 billion years. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"]
        for n in {**ROWS, **ROWS2}:
            r = lbl2.read(n) if os.path.exists(os.path.join(lbl2.RUNS, n + ".txt")) else None
            O.append("  %-20s %s" % (n, "not in" if r is None else "%s%s, worst %+.3f at %.0f kpc; smaller kind %.3f of the calm bits (0.05 at t = %s); calm %.3f of the start; galaxies %.1f kpc apart; energy strays %.4f" % (
                "on the law" if r["ok"] else "OFF", "" if r["stray"] < .05 else " (no reading: energy)", r["worst"], r["at"], r["share"], r["when"], r["calm"], r["apart"], r["stray"])))
        print("\n".join(O))
        open(os.path.join(HERE, "lbl2_rows.out"), "w").write("\n".join(O) + "\n")
