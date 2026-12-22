#!/usr/bin/env python3
"""SYN3: CFF1's word again, now with both of its layouts and with X-COP's full line (mean and scatter), and with each correction left out in turn.
CFF1's scores through LSC1's evaluator at zero shear shift (LSC1's own KA4: the same to 4e-16).   python3 -B syn3_cff1_full.py -> syn3_cff1_full.out, .json"""
import json, os, sys, math
import numpy as np
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
import syn3_lsc1 as T; F = T.F; HS = T.HS; OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
C6 = T.L("CLD06_which_shear_scale"); KF = {"G-IN-Mall": .60, "G-OUT-M1": .54, "G-OUT-M2": .62, "G-OUT-M3": .92}
KN = {"G-IN-Mall": ("KiDS inner, all", .056), "G-MID-T1": ("KiDS middle band, cool", .141), "G-MID-T2": ("KiDS middle band, mid", .093), "G-MID-T3": ("KiDS middle band, hot", .060), "G-OUT-M1": ("KiDS outer, light", .392), "G-OUT-M2": ("KiDS outer, middle", .148), "G-OUT-M3": ("KiDS outer, heavy", .041)}
class K(T.M):
    own = False; kids = ()
    def raw4(s, v):
        r = super().raw4(v)
        for (n, q), i in s.idx.items():
            k = q.split(" ")[0]
            if n == "KiDS" and k in KN:
                h = "0.672" if "0.672" in q else "0.686"; f = KF.get(k, 1.) if s.own else 1.; r[i] = r[i] / f + sum(c[KN[k][0]][h][0] for c in s.kids if KN[k][0] in c) / (KN[k][1] * f)
        return r
A, B, C, Z = T.C3, T.no(T.C10, "XXL"), T.GAS, T.add
CASES = [("unmodified copy", {}, False, ()), ("every supported correction", Z(A, B, C), True, (C6, T.C7)), ("  without CLD03 (XXL, eFEDS)", Z(T.C10, C), True, (C6, T.C7)), ("  without CLD07 (gas)", Z(A, B), True, (C6,)),
         ("  without CLD06 (hidden sources)", Z(A, B, C), True, (T.C7,)), ("  without CLD10 (X-COP, HSC, CCCP, KiDS errors)", Z(A, C), False, (C6, T.C7)), ("  without KiDS's own-error correction", Z(A, B, C), False, (C6, T.C7))]
def job(a):
    nm, fix, own, kids, lay, c, full = a; m = K(lay, zero=True, full=full); m.fix = fix; m.own = own; m.kids = kids; t, v = F.minimax4(m, c, 10 if c == "A" else 5); return t, [round(float(x), 2) for x in v[:F.NK]], F.show(m, v)
if __name__ == "__main__":
    todo = [(*q, l, c, f) for q in CASES for l in (1, 2) for c in ("A", "C") for f in (False, True)]
    with ProcessPoolExecutor(2) as ex: R = dict(zip([(q[0], *q[4:]) for q in todo], ex.map(job, todo)))
    P(f"{'smallest possible largest score (line 2)':52s} any function: layout 1 / 2, then with X-COP's scatter line | only adds, never rises: the same")
    for q in CASES: P(f"{q[0]:52s} " + " | ".join(" ; ".join(f"{R[q[0], 1, c, f][0]:.2f} / {R[q[0], 2, c, f][0]:.2f}" for f in (False, True)) for c in ("A", "C")))
    b = R["every supported correction", 1, "A", False]; P(f"every correction, layout 1, any function: lam {b[1]}\n  {b[2]}")
    u = [R["unmodified copy", 1, c, False][0] for c in "AC"]; ok = abs(u[0] - 2.20) < .03 and abs(u[1] - 3.27) < .03; P(f"known answer (CFF1 2.20 and 3.27): {u[0]:.2f}, {u[1]:.2f}: {'PASS' if ok else 'FAIL'}")
    json.dump({"|".join(map(str, k)): v for k, v in R.items()}, open(os.path.join(HERE, "syn3_cff1_full.json"), "w"), indent=1); open(os.path.join(HERE, "syn3_cff1_full.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if ok else 1)
