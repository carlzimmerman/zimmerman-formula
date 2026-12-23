#!/usr/bin/env python3
"""HEQ1: the card (FROZEN_CRITERIA.md section 4) on bare counted halos (the frozen case) and on tightened ones (ADDENDUM_A1.md), beside form B's card of today.
    python3 -B heq1_card.py -> heq1_card.out, .json.   Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os
H = os.path.dirname(os.path.abspath(__file__)); OUT = []; P_, F_, N_ = "PASS", "FAILS", "NOT DECIDED"; J = lambda n: json.load(open(os.path.join(H, n)))
def P(s=""): OUT.append(str(s)); print(s)
GATES = ["G0b"] + [f"G{i}" for i in range(1, 17)]; BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}
FORMB = {f: {**{g: P_ for g in ("G1", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G14")}, **{g: F_ for g in ("G0b", "G2", "G10", "G11")}, **{g: N_ for g in ("G12", "G13", "G15", "G16")}} for f in ("canonical", "alt")}; FORMB["alt"]["G12"] = F_
n = lambda c: tuple(sum(v == w for v in c.values()) for w in (P_, F_, N_)); assert n(FORMB["canonical"]) == (9, 4, 4) and n(FORMB["alt"]) == (9, 5, 3)
def word(a, b): (p, f, _), (q, g, _) = a, b; return "TRADE" if (p, f) == (q, g) else "BETTER" if p >= q and f <= g else "WORSE" if p <= q and f >= g else "TRADE"
P("HEQ1 card: one wave field, ordinary gravity, no law. Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); R = {}
for f in ("canonical", "alt"):
    b, t = J(f"heq1_rows_{f}.json"), J("heq1_tight.json")[f]; r = b["rows"]
    rows = {"bare": dict(g10a=r["G10a"]["value"], g11=r["G11a"]["value"], ok11=b["G11a"]["ok"], mw=r["MW"]["word"], ag=r["MW"]["against"], z=r["G13a"]["value"], xc=r["XCOP"]["value"]), "tight": dict(g10a=t["G10a"], g11=t["G11a"], ok11=t["G11a"] <= 73.68, mw=t["MW"], ag=t["against"], z=t["G13a"], xc=t["XCOP"])}
    for kind, q in rows.items():
        C = {"G0b": (P_, "DERIVED", "action written; slow limit is the wave equation with Newton's pull; the halos follow from it with no number per object (which galaxy sits in which halo is read off by counting both). NEEDS CARL'S SIGN-OFF, as TTG1's"),
             "G1": (P_, "CARRIED", "Newton: no quadrupole of its own, line 5.2e-27 s^-2 (LCG1, ARA2's known answer)"), "G2": (P_ if BAND[f][0] <= 1.0 <= BAND[f][1] else F_, "DERIVED", f"boost 1.000 against {BAND[f][0]} to {BAND[f][1]}"),
             "G3": (P_, "CARRIED", "general relativity; no extra pull at the planets (LCG1)"), "G4": (P_, "CARRIED", "wave speed exactly c, the field couples through the metric only (CFG288)"), "G5": (P_, "DERIVED", "one V for stars, gas and light"),
             "G6": (P_, "CARRIED", "Pal 4: Newton 0.64 against 0.88 +0.20 -0.17 km/s (OVL1), inside D10's line (LCG1)"), "G7": (P_, "READING", "the cold part is a field (reading of ALL17 and TTG1); RVL1 read the letter as FAILS for a wave field"),
             "G8": (P_, "CARRIED", "kinetic and mass terms both positive, short waves stable, signals inside the light cone (CFG288; the Klein-Gordon operator); the slow clumping by gravity itself does not count, as in TTG1"),
             "G9": (P_, "DERIVED", "no preferred frame: alpha1 = alpha2 = 0"), "G10": (F_, "RUN, CARRIED", f"G10a {q['g10a']:.4f} against 0.0660 dex, {'met' if q['g10a'] <= 0.0660 else 'NOT met'}; G10c about half a dex too fast in gas-rich diffuse discs (RVL1, LCU1) against 0.10"),
             "G11": (P_ if q["ok11"] else F_, "RUN", f"chi2 {q['g11']:.1f} against 73.68"), "G12": (F_ if q["mw"] == F_ else N_, "RUN", f"votes against: {', '.join(q['ag']) or 'none'}"),
             "G13": (F_ if max(map(abs, q["z"])) > 2 else N_, "RUN" if kind == "bare" else "CARRIED", f"cluster shear {q['z'][0]:+.2f}, {q['z'][1]:+.2f} errors against 2; X-COP {q['xc']:+.3f} against 0.05"),
             "G14": (P_, "CARRIED", "this is the standard fit of the oldest light; at 2e-20 eV and up the field's own smoothing is far below its scales (CFG288)"), "G15": (N_, "CARRIED", "waits for Gaia DR5"), "G16": (N_, "CARRIED", "waits for a new pulsar sample")}
        assert list(C) == GATES; w = {g: v[0] for g, v in C.items()}; c = n(w); B = n(FORMB[f]); P(f"\n[{f}] {'BARE counted halos (the frozen case)' if kind == 'bare' else 'TIGHTENED halos (addendum A1, not blind)'}: {c[0]} PASS / {c[1]} FAILS / {c[2]} NOT DECIDED   form B {B[0]} / {B[1]} / {B[2]}")
        for g, v in C.items(): P(f"  {g:4s} {v[0]:12s} {v[1]:13s} {v[2]}" + ("" if w[g] == FORMB[f][g] else f"   [form B: {FORMB[f][g]}]"))
        V = {}
        for nm, ch in (("as printed", {}), ("G7 by RVL1's letter", {"G7": F_}), ("no sign-off on G0b", {"G0b": F_}), ("both", {"G7": F_, "G0b": F_}), ("G13 read as form B's own cell is read", {"G13": N_}), ("that, and one of G0b, G7 lost", {"G13": N_, "G7": F_})): x = n({**w, **ch}); V[nm] = [x, word(x, B)]
        P("  against form B: " + "; ".join(f"{k}: {v[0][0]} / {v[0][1]} / {v[0][2]} {v[1]}" for k, v in V.items())); R[f"{f}|{kind}"] = dict(card=C, against=V, differs=[g for g in GATES if w[g] != FORMB[f][g]])
json.dump(R, open(os.path.join(H, "heq1_card.json"), "w"), indent=1); open(os.path.join(H, "heq1_card.out"), "w").write("\n".join(OUT) + "\n")
