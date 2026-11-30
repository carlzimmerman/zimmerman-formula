#!/usr/bin/env python3
# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA2 POST HOC readings (AMENDMENTS.md A1), decided after seeing pa2.out; nothing graded rests on them.
(1) the galaxy side inside G3's own m window (does the G3 window also keep SPARC fully condensed, KiDS, groups?);
(2) how cold the early medium must be for the thermal (ideal-gas) part to meet the dust-like line.
    nice -n 10 python3 pa2_posthoc.py   -> pa2_posthoc.json / .out
kappa = 1/2 and 5.41 FITTED; footings never pooled. 1 thread."""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import pa2 as A

OUT = []; RES = dict(banner=A.BANNER, lane="PA2 POST HOC", note="decided after seeing pa2.out; not graded; adopts nothing", per_foot={})
def P(s=""): print(s, flush=True); OUT.append(str(s))
P(A.BANNER)
P("PA2 POST HOC (not graded). kappa = 1/2 and 5.41 FITTED; footings never pooled.")
main = json.load(open(os.path.join(HERE, "pa2.json")))
for f in A.FEET:
    E = RES["per_foot"][f] = {}
    Pt = A.build(f); S = A.sparc_build(f)
    (lo, hi), = main["per_foot"][f]["P1_mA"]["per_gate"]["G3"]
    rows = []
    for m in (lo * 1.0001, math.sqrt(lo * hi), hi / 1.0001):
        g = A.gates(Pt, A.layout(Pt, m)); s = A.g1(S, f, lambda it: m < it["mA"])
        nsp = sum(int((m >= it["mA"]).sum()) for it in S); ngal = sum(int((m >= it["mA"]).any()) for it in S)
        r = dict(m=m, SPARC_points_normal=nsp, SPARC_galaxies_touched=ngal, G1=s, G3_D=g["G3_D"], X=[g["X_mean"], g["X_rms"]], groups=[g["G_fst1"], g["G_fst0"]],
                 G5=g["G5"], C2=g["C2_raw"] - A.Q.BASE[f][0], frac_EL=g["frac_cond_EL"]); rows.append(r)
        P(f"[{f}] inside G3's window, m {m:.4g} eV: SPARC normal points {nsp} in {ngal} galaxies; G1 {s['rms']:.4f}@{s['U']:.2f} {'P' if s['line'] else 'F'}; "
          f"G3 {g['G3_D']:+.3f} (EL cond frac {g['frac_cond_EL']:.2f}); X-COP {g['X_mean']:+.3f}/{g['X_rms']:.3f}; groups [{g['G_fst1']:+.3f},{g['G_fst0']:+.3f}] {'P' if g['G5'] else 'F'}; C2 {r['C2']:+.3f}")
    E["G3_window_galaxy_side"] = rows
    # (2) thermal dust-like line: the largest cosmic sigma whose isothermal Jeans length meets 0.42/h at each z
    cold = {}
    for z in (10, 100, 1089):
        sig_line = 1.0 * A.JLINE / A.lamJ(z, 1.0)            # lamJ is linear in the sound speed
        cold[z] = dict(sigma_line_kms=sig_line, sigma_today_equiv_kms=sig_line / (1 + z))
        P(f"[{f}] thermal dust-like line at z {z}: sigma_cosmic <= {sig_line:.4g} km/s (that is <= {sig_line/(1+z):.3g} km/s today if sigma ~ a^-1)")
    E["thermal_dust_line"] = cold
json.dump(RES, open(os.path.join(HERE, "pa2_posthoc.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "pa2_posthoc.out"), "w").write("\n".join(OUT) + "\n")
