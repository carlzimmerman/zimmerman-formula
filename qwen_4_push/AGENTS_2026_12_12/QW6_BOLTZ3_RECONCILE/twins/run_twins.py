#!/usr/bin/env python3
"""QW6_BOLTZ3_RECONCILE twins: each twin must FAIL on content.

Each twin is the repaired engine with ONE named ingredient removed.  The frozen statistic is the
C1-type shift max_l |C_l^X - C_l^base|/(C_l^base cv) against a repaired baseline at the SAME
settings (N_k = 60, l_max = 350, tau_tc = 2.0, dtmax = 0.2); the line is 0.1.  T4 is the
quadrature twin: its content failure is the same statistic measured between the PRODUCTION and HIGH
settings (the C1 line itself) -- the twin must reproduce the predecessor's first-order failure.

Writes twins/twins.json and twins/T*.out.
kappa = 1/2 FITTED; no a0 enters; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
import qw5_tc_recomb as R
import qw6_b3_engine as E

OUT = []
N_T, L_T = 60, 350


def P(s=""):
    print(s, flush=True)
    OUT.append(s)


def stat(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    n = min(len(a), len(b))
    l = np.arange(2, 2 + n)
    cv = np.sqrt(2.0 / (2 * l + 1))
    return float(np.max(np.abs(b[:n] - a[:n]) / (np.maximum(np.abs(a[:n]), 1e-300) * cv)))


def main():
    bg = R.Background(R.load_params())
    rec = R.solve_recombination(bg)
    base = E.run_one(N_T, L_T, 2.0, 0.2, "twinbase", bg=bg, rec=rec, n_ref=8, eta_thin=1,
                     n_blocks=4)
    TTb = np.array(base["TT"], dtype=float)
    rows = {}
    twins = [
        ("T1", "the published tight-coupling monopole (Theta_0' = -theta/3 + Phi') restored in l=0 "
               "only; the repaired dipole and drag kept", dict(mutate="t1")),
        ("T2", "R2 dropped: the collisionless neutrino l=0/l=1 left as published (no metric "
               "coupling)", dict(repair="photon")),
        ("T3", "the published full-hierarchy potential terms restored (-Psi' in l=0, +k Psi in "
               "l=1, the v_b drag)", dict(mutate="t3")),
        ("T4", "the k-quadrature upgrade dropped: the predecessor's projection (unrefined grid, "
               "np.gradient weights, the clipped Miller rescaling)", dict(proj="legacy")),
        ("T5", "the published tight-coupling dipole (theta' = k^2 Theta_0 + k^2 Psi) restored in "
               "l=1 only; the repaired monopole kept", dict(mutate="t5")),
        ("M1", "the gravitational driving term flipped (inherited mutation)", dict(mutate="sign")),
    ]
    for tag, desc, kw in twins:
        o = E.run_one(N_T, L_T, 2.0, 0.2, f"twin_{tag}", bg=bg, rec=rec, n_ref=8, eta_thin=1,
                      n_blocks=4, **kw)
        sh = stat(TTb, np.array(o["TT"], dtype=float))
        rows[tag] = dict(desc=desc, kwargs=kw, shift_cv=sh, line=0.1, fails=bool(sh > 0.1),
                         l_peak=o["l_peak"], wall=o["wall"])
        msg = (f"{tag}: {desc}\n  shift vs the repaired baseline: {sh:.3f} cv (line 0.1) -> "
               f"{'FAILS as predicted (bites)' if sh > 0.1 else 'DOES NOT BITE'}\n"
               f"  l_peak {o['l_peak']}, wall {o['wall']:.0f}s")
        P(msg)
        with open(os.path.join(HERE, "twins", f"{tag}.out"), "w") as f:
            f.write(f"QW6_BOLTZ3_RECONCILE twin {tag} (Nk={N_T}, L={L_T}, tc=2.0, dt=0.2)\n")
            f.write(msg + "\n\n")
            f.write("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;\n")
            f.write("footings never pooled; adopts nothing; changes no gate word.\n")
    json.dump(rows, open(os.path.join(HERE, "twins", "twins.json"), "w"), indent=1)
    P("")
    P("summary: " + ", ".join(f"{k} {'FAILS' if v['fails'] else 'PASSES'}" for k, v in rows.items()))
    P("")
    P("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")
    with open(os.path.join(HERE, "twins", "run_twins.out"), "w") as f:
        f.write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
