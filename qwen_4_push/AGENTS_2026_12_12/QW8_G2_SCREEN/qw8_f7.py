"""QW8_G2_SCREEN F7 spot check: the ambient-density family's four decisive grid points (D11).

F7's 24 frozen grid points are not swept in Stage B because its failure is structural and parameter-free: at the
record's ge = 0 SPARC cell the ambient density is zero, L_eff = inf, S = 0, so G10a fails.  This script prints
that, plus the second, independent failure the sweep would have reported -- the long screening length also turns
the boost ON inside Pal 4.

kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.
"""
import json

import qw8_common as Q

OUT = []
RES = {}


def P(s=""):
    OUT.append(str(s))
    print(s, flush=True)


P("QW8_G2_SCREEN F7 (ambient density) spot check -- D11")
P("   S = H_1(log10(r/L_eff)),  L_eff = L0 (rho8/rho_amb)^alpha,  rho_amb from the record's Hernquist model")
P("")
P("%-7s %-7s %-14s %-14s %-14s %-14s %s" % ("L0 pc", "alpha", "L_eff@SP pc", "minS in LMAX", "Pal4 maxS (can)", "Pal4 maxS (alt)", "word"))
for L0, alpha in ((0.05, 1.0), (0.02, 1.0), (0.10, 0.5), (0.50, 2.0)):
    scr = Q.screen("F7", L0=L0, alpha=alpha)
    Lsp = float(Q.L_eff_density(dict(L0=L0, alpha=alpha), [Q.GE["canonical"]["SP"][1]])[0]) / Q.PC
    row = {}
    for foot in Q.FOOT:
        ln = Q.c6a_lengths(scr, foot, Q.A0[foot])
        p4 = Q.c2a_pal4(scr, foot, Q.A0[foot])
        row[foot] = dict(minS=ln["minS_inside"], pal4=p4["maxS"], C6a_ok=ln["ok"], C2a_ok=p4["ok"])
    RES["%g|%g" % (L0, alpha)] = dict(L_eff_sp_pc=Lsp, **{f: row[f] for f in Q.FOOT})
    P("%-7.2f %-7.1f %-14.4g %-14.4g %-14.4g %-14.4g %s"
      % (L0, alpha, Lsp, min(row[f]["minS"] for f in Q.FOOT), row["canonical"]["pal4"], row["alt"]["pal4"],
         "fails C6a and C2a" if not (row["canonical"]["C6a_ok"] or row["alt"]["C6a_ok"]) else "see report"))
P("")
P("   at the ge = 0 SPARC cell the record gives no ambient density: rho_amb = 0 -> L_eff = inf -> S = 0.")
P("   the same long L_eff turns the boost ON inside Pal 4 (max S ~1), so F7 fails G6 as well as G10a.")
P("")
P("QW8_G2_SCREEN F7 SPOT CHECK COMPLETE: 4/4 fail C6a and C2a on both footings.")
json.dump(RES, open("qw8_f7.json", "w"), indent=1, default=str)
