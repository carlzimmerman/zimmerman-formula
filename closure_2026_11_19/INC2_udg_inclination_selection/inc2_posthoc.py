#!/usr/bin/env python3
"""INC2 post-hoc (NOT in the frozen criteria; reported only): (a) corrected residual of the HUDs SDSS calls flat
(b/a < 0.5), which cannot be near face-on unless the b/a is wrong; (b) binomial test of the required-beta
population against the Durbala fraction b/a > 0.7; (c) the b/a noise needed to hide the required-beta population.
Run: python3 inc2_posthoc.py -> inc2_posthoc.out.  Adopts nothing.  kappa = 1/2 FITTED; not theory closed."""
import os, sys, math
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import warnings; warnings.filterwarnings("ignore", category=RuntimeWarning)
import numpy as np
from scipy.stats import binom
import inc2 as I
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
H = I.H
ba = np.array([h["ba"] for h in H.HUD])
for lab, nm, beta, ub in (("central T35 beta_SB b/a", "T35", I.BETA_SB, True), ("favourable O20 beta_SB pop", "O20", I.BETA_SB, False),
                          ("required-zero T35 beta 6.49 pop", "T35", 6.49, False)):
    r = I.run(nm, beta, use_ba=ub, laws=("B", "N", "M"), feet=("canonical",))
    for lo, hi in ((0, 0.5), (0.5, 0.7), (0.7, 1.01)):
        s = (ba >= lo) & (ba < hi)
        f = lambda k: float(np.median(np.array(r[(k, "canonical")]["rows"])[s]))
        P(f"(a) {lab:34s} b/a [{lo:.1f},{min(hi,1):.1f}) n {s.sum():3d}: B {f('B'):+.3f}  N {f('N'):+.3f}  MOND {f('M'):+.3f}")
n, k = len(ba), int(np.sum(ba > 0.7))
mm = I.MC["T35"]; rng = np.random.default_rng(5)
for beta in (I.BETA_SB, 4.97, 6.49):
    w = mm["S"] ** beta
    for sba in (0.0, 0.15, 0.25, 0.35, 0.5):
        b = np.abs(mm["ba"] + rng.normal(0, sba, len(w)) if sba else mm["ba"]); b = np.where(b > 1, 2 - b, b)
        p = float(np.sum(w * (b > 0.7)) / w.sum())
        P(f"(b,c) beta {beta:5.2f} sigma_ba {sba:.2f}: model P(b/a > 0.7) {p:.3f}; Durbala {k}/{n}; "
          f"binomial P(<= {k}) {binom.cdf(k, n, p):.1e}")
open(os.path.join(HERE, "inc2_posthoc.out"), "w").write("\n".join(OUT) + "\n")
