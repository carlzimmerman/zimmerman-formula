#!/usr/bin/env python3
"""K2B1 unit test on SYNTHETIC clusters (no data): K2's identity f(r_ta) = X Mbt, root uniqueness, footing independence, and the
model-only size of K2 against the record's zn1_fn (M3D at 1 Mpc). Run before freezing. Not graded."""
import math, numpy as np, k2_core as K
F = K.load_F(); NS, NZ, RM, MSUN, MPC = F.NS, F.NZ, F.RM, F.MSUN, F.MPC
base = NZ["zn1_fn"]; k2 = K.make_k2(F); k2m = K.make_k2(F, 0.5)
for Mg, R5, z in ((1e13, 0.7, 0.1), (3e13, 0.9, 0.2), (8e13, 1.2, 0.2), (1.5e14, 1.4, 0.3), (5e13, 1.0, 0.5)):
    for fs in (0.034, 0.0615):
        NS["FSTAR_INJ"] = fs; Mb, Mbt = NS["_gc2_ext"](Mg, R5, z, Mg * MSUN * (1 + fs) * 3.0); rta = NS["r_ta_com"](Mbt) / (1 + z)
        pp = dict(Mb=Mb, rta=rta, Mfair=NS["NAT_RRAT"] * Mbt, R500=R5)
        fb = base("canonical", "A_c2b_refit", pp, z); fk = k2("canonical", "A_c2b_refit", pp, z); fa = k2("alt", "A_c2b_refit", pp, z); fm = k2m("canonical", "A_c2b_refit", pp, z)
        r = np.array([R5 * MPC, 1.0 * MPC, 2.5 * MPC, rta]); mb = np.interp(r, RM, Mb)
        tb = (mb + fb(r)); tk = (mb + fk(r)); tm = mb + fm(r)
        print(f"Mg {Mg:.0e} z {z} f* {fs}: rta {rta/MPC:.2f} Mpc; id |fk(rta)/Mfair-1| {abs(fk(np.array([rta]))[0]/pp['Mfair']-1):.1e}; alt-can {np.max(np.abs(fa(RM)-fk(RM))):.1e}; "
              f"log10 Mtot K2/base at R500, 1, 2.5 Mpc, rta: " + " ".join(f"{v:+.3f}" for v in np.log10(tk / tb)) + "; MUT/K2 at R500: %+.3f" % np.log10(tm[0] / tk[0]))
print(K.k2_summary())
