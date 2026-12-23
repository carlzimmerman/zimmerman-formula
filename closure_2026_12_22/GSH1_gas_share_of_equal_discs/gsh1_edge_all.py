#!/usr/bin/env python3
"""GSH1 addendum A2, after the fact: all known corrections together. Star-mass errors of single galaxies (found missing from the rules by the blind reader), the second size, the field equation, distance in the fit. Changes no word.
python3 -B gsh1_edge_all.py   Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, math; sys.dont_write_bytecode = True
import gsh1_edge_size as Z, numpy as np      # prints its own table first; brings both sizes
Q, E, A, P, L10, fit, sh = Z.Q, Z.E, Z.A, Z.P, Z.L10, Z.fit, Z.sh; S = P.Out(); F = Q.Field(); R = {}
def star(T, e):
    """middle true star mass, given the seen one, when single galaxies' star masses carry e dex: pulled toward the usual at that hydrogen mass, as in GSH1"""
    ms, mg = L10(np.array([g["Ms"] for g in T])), L10(np.array([g["Mg"] for g in T])); d = ms - np.polyval(np.polyfit(mg, ms, 2), mg); return -e * e / np.var(d) * d
def run(T, m, a0, e, field):
    s = star(T, e); H = [dict(g, Ms=g["Ms"] * 10 ** q, st=g["st"] * 10 ** q) for g, q in zip(T, s)]; a, b = E.misses(H, m, a0)
    if field and m == "law": C = [Q.corr(F, g, a0) for g in H]; a = a - np.array([c[-1] for c in C]); b = b - np.array([np.median(c[g["i"]]) for c, g in zip(C, H)])
    return a, b
D_ = {}; g_ = {q["AWES"]: P.num(q["Dcf4-1"]) for q in P.tsv(os.path.join(P.FR, "galaxies.tsv"))}
for lab, f in (("half-light axis", lambda g: g["Rd"]), ("isophote", lambda g: g["iso"])):
    T = E.prep([dict(g, Rd=f(g), st=P.exp_v2(g["r"], g["Ms"], f(g))) for g in Z.raw]); lr = L10(np.array([g["Rd"] for g in T]))
    for m, ft in (("law", "canonical"), ("law", "alt"), ("moster", "canonical"), ("lensing", "canonical"), ("count", "canonical")):
        for e, fe in ((0.0, 0), (0.15, 0), (0.15, 1)):
            if fe and m != "law": continue
            a, b = run(T, m, P.A0[ft], e, fe); S(f"  fresh, sizes from {lab:16s} {m:8s}{ft if m == 'law' else '':10s} star-mass errors {e:.2f} taken out, {'field equation' if fe else 'formula       '}: edge {sh(*fit(a, T))}, inside {sh(*fit(b, T))}, edge minus inside {sh(*fit(a - b, T))}; with disc length in the fit {sh(*fit(a - b, T, [lr]))}")
G = E.prep(E.sparc())
for m, ft in (("law", "canonical"), ("law", "alt"), ("moster", "canonical"), ("lensing", "canonical"), ("count", "canonical")):
    for e in (0.0, 0.10): a, b = run(G, m, P.A0[ft], e, 0); S(f"  SPARC, own mass models      {m:8s}{ft if m == 'law' else '':10s} star-mass errors {e:.2f} taken out, formula       : edge {sh(*fit(a, G))}, inside {sh(*fit(b, G))}, edge minus inside {sh(*fit(a - b, G))}")
open(os.path.join(Q.HERE, "gsh1_edge_all.out"), "w").write("\n".join(S.L) + "\nAfter the fact. Adopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
