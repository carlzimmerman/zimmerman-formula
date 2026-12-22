#!/usr/bin/env python3
"""GAP1 post hoc: why do the DESI and WIDE samples differ at log M* 11.3 to 11.5? Sets no word. python3 -B gap1_whydiffer.py -> gap1_whydiffer.out. Adopts nothing. kappa = 1/2 FITTED."""
import os, sys; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE, "gap1_posthoc.py")).read(); src = src[:src.index('P(f"sample')]; L0 = []; import numpy as np
def load(w):
    sys.argv = ["x"] + (["wide"] if w else []); g = {"__file__": os.path.join(HERE, "gap1_posthoc.py")}; exec(compile(src, "ph", "exec"), g); g["Z"] = g["g"]["Z"]; return g
def P(s): print(s, flush=True); L0.append(s)
D, W = load(False), load(True)
def A(g, sel, mass=None): s = g["Samp"](sel, mass=mass); a = g["amp"](s, "canonical"); return a[0], g["je"](a[1:]), int(sel.sum())
f = lambda t: f"A {t[0]:.2f} +- {t[1]:.2f} (n {t[2]})"
d, w = D["Z"], W["Z"]; K, Dm, m, z = d["mK"], d["mD"], d["mid"], d["z"]; Kw, mw, zw = w["mid"], w["mid"], w["z"]
P("DESI-matched lenses (measured redshifts), binned on different star masses; the law's prediction uses the same mass that is binned on")
for lo, hi in ((11.1, 11.3), (11.3, 11.5)): P(f"  {lo}-{hi}: mean of the two " + f(A(D, (m >= lo) & (m < hi))) + " | KiDS mass only " + f(A(D, (K >= lo) & (K < hi), K)) + " | DESI mass only " + f(A(D, (Dm >= lo) & (Dm < hi), Dm)) + " | WIDE " + f(A(W, (mw >= lo) & (mw < hi))))
P("DESI-matched, KiDS mass 11.1 to 11.3, split by how much heavier DESI finds them"); q = (K >= 11.1) & (K < 11.3); md = np.median((Dm - K)[q]); P(f"  DESI above its median offset ({md:+.2f} dex) " + f(A(D, q & (Dm - K > md), K)) + " | below " + f(A(D, q & (Dm - K <= md), K)))
P("WIDE by redshift at 11.3 to 11.5 (DESI lenses there have median z %.2f, WIDE %.2f)" % (np.median(z[(m >= 11.3) & (m < 11.5)]), np.median(zw[(mw >= 11.3) & (mw < 11.5)])))
b = (mw >= 11.3) & (mw < 11.5)
for lo, hi in ((.1, .3), (.3, .36), (.36, .42), (.42, .5)): t = b & (zw >= lo) & (zw < hi); P(f"  z {lo}-{hi}: " + (f(A(W, t)) if t.sum() >= 40 else f"n {t.sum()}"))
P("DESI by redshift at 11.3 to 11.5"); b2 = (m >= 11.3) & (m < 11.5)
for lo, hi in ((.05, .3), (.3, .36), (.36, .45)): t = b2 & (z >= lo) & (z < hi); P(f"  z {lo}-{hi}: " + (f(A(D, t)) if t.sum() >= 40 else f"n {t.sum()}"))
P("WIDE north against south at 11.3 to 11.5: " + f(A(W, b & (w["patch"] < 20))) + " | " + f(A(W, b & (w["patch"] >= 20))))
open(os.path.join(HERE, "gap1_whydiffer.out"), "w").write("\n".join(L0) + "\nPost hoc: sets no word.\n")
