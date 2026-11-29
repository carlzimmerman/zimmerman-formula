#!/usr/bin/env python3
"""DRQ1 candidate words (FROZEN_CRITERIA.md section 3) applied to drq1_spec[_MUTATE].json; record-line words carry their
citation. nice -n 19 python3 -I -B drq1_words.py [--mutate] -> drq1_words[_MUTATE].json / .out
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json
MUT = "--mutate" in sys.argv; SUF = "_MUTATE" if MUT else ""
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, f"drq1_spec{SUF}.json"))); OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
FOOTS = ("canonical", "alt"); ZS = ("0.0", "0.3"); KS = (2, 3); LO = 0.794; FLOOR = 5.41 / 59.49
P(f"DRQ1 words; criteria sha256 {J['criteria_sha256']}; {'MUTATE MU1' if MUT else 'main'}; lane spec word {J['lane_spec_word']}")
KA = J["known_answers"]; ka_ok = all(v in (True, None) for v in KA.values())
P(f"known answers {KA} -> {'PASS' if ka_ok else 'FAIL (NO VERDICT)'}")
W = {}
RAD = J["radius"]; RET = J["retention"]; R9 = J["retention_9.0"]; CON = J["concentration"]; KW = J["k_switch"]; DEF = J["deficit"]
cl4 = [RAD[f"CLA4 N2b 9.4|{f}|{z}|{k}"] for f in FOOTS for z in ZS for k in KS]
cl3 = [RAD[f"CLA3 R0 9.0 (flagged)|{f}|{z}|{k}"] for f in FOOTS for z in ZS for k in KS]
any_def = any(r["dN"] > 0 for r in cl4)
# (a1)
W["a1 DEX1 exchange scaled up in small halos"] = ("CANNOT", "conserves N: it pays an energy step at fixed charge (DEX1 RESULT.md:43; ACT2 RESULT.md:21, 24); dN is charge inside R_k, and concentrating it needs a sink of "
    f"{min(r['Esink'] for r in cl4):.1f}-{max(r['Esink'] for r in cl4):.1f} M_b v_f^2 (9.4) on top of ACT2's positive switch work 3.3-10.2, i.e. the opposite sign")
# (a2)
chi = max(r["chi_ta"] for r in cl4)
W["a2 reversed exchange: energy sink at the k-th crossing"] = ("CANNOT" if chi > 1 else "NOT EVALUABLE ON PAPER",
    f"k-crossed charge outside R_k covers dN (chi_ta max {chi:.2f} at 9.4; {max(r['chi_ta'] for r in cl3):.2f} at 9.0 flagged), so a sink could in principle pull enough in; whether it does needs a run")
# (b1)
phi_ta = max(r["phi_ta"] for r in cl4 + cl3)
W["b1 extra supply from beyond r_ta / environment"] = ("ALREADY CLOSED", f"counted once, 59.5 M_b per galaxy from its own Lagrangian sphere (closure_2026_11_10/THEORY_ASSEMBLED_2026-11-10.md:19-20); supply routes for the amount closed (closure_2026_11_20/SLR1_second_law_requirements/REQUIREMENTS.md:60-61); and not needed: dN is at most {phi_ta:.2f} of the charge already between R_k and r_ta")
# (b2)
words = {r["word"] for r in cl4}
w = "CANNOT" if "NEEDS BEYOND R_zv" in words else "CANNOT" if words == {"IN THE SHELL, NOT CROSSED"} else "NOT EVALUABLE ON PAPER"
W["b2 local draw from [R_k, R_zv] (HYF1 hybrid)"] = (w, f"radius words at 9.4: {sorted(words)} (chi_zv max {max(r['chi_zv'] for r in cl4):.2f}); 9.0 flagged: {sorted({r['word'] for r in cl3})}; the action does not pick the junction (JNC1 RESULT.md:20-25), so post-switch transport needs a run")
# (c)
q = [CON[f"{f}|z{z}|k{k}"]["q794"] for f in FOOTS for z in ZS for k in KS]; q9 = [R9[f"{f}|z{z}|k{k}"]["q794"] for f in FOOTS for z in ZS for k in KS]
W["c earlier formation for dwarfs"] = ("NOT EVALUABLE ON PAPER" if max(q) <= 3 else "CANNOT",
    f"NFW concentration must rise by q = {min(q):.2f}-{max(q):.2f} (9.4, D 0.794); 9.0 flagged {min(q9):.2f}-{max(q9):.2f} ({sum(v > 3 for v in q9)} of 8 cells > 3); sigma(M) at k ~ 1/Mpc must rise by the same factor: a new primordial ingredient beyond the CMB-fixed spectrum (KA3 sigma_8 0.835); the forest decides")
# (d)
fb = [RET[f"{f}|z{z}|k{k}"][f"halo|Fb|{t}"] for f in FOOTS for z in ZS for k in KS for t in ("1.0", "0.794")]
fb9 = [R9[f"{f}|z{z}|k{k}"]["Fb1"] for f in FOOTS for z in ZS for k in KS]
allf = fb + fb9
if any(v != v for v in allf): wd = "CANNOT"
elif all(0.01 <= v < FLOOR - 1e-9 for v in allf): wd = "CAN MEET THE SPEC (BELOW THE RECORD'S F_b FLOOR)"
elif all(FLOOR - 1e-9 <= v <= 1 for v in allf): wd = "CAN MEET THE SPEC"
else: wd = "CAN MEET THE SPEC (PARTLY BELOW THE RECORD'S F_b FLOOR)"
sig = [RET[f"{f}|z{z}|k{k}"]["halo|sig_Fb_max"] for f in FOOTS for z in ZS for k in KS]
W["d mass-dependent retention (charge per retained baryon)"] = (wd, f"F_b,req {min(fb):.4f}-{max(fb):.4f} at 9.4 (D 1 and 0.794), {min(fb9):.4f}-{max(fb9):.4f} at 9.0 flagged (D 1), against the record's floor {FLOOR:.4f} (RTN1 FROZEN_CRITERIA.md:34-35); "
    f"amends rule 5's '59.5 M_b at every mass' (THEORY_ASSEMBLED:19-20); tightness needs sigma(log F_b) <= {min(sig):.3f}-{max(sig):.3f} dex at fixed M_b")
# (e1), (e2)
mx = max(max(v.values()) for k, v in KW.items() if k.split("|")[1] == "0.0" or k.endswith("|0.0|9.0"))
mx94 = max(max(KW[f"{f}|0.0"].values()) for f in FOOTS); mx90 = max(max(KW[f"{f}|0.0|9.0"].values()) for f in FOOTS)
W["e1 mass-dependent switch count k"] = ("CANNOT" if max(mx94, mx90) < LO else "NOT EVALUABLE ON PAPER", f"D_best is flat in k: max over k = 1-3 is {mx94:.3f} at 9.4 z 0 and {mx90:.3f} at 9.0 z 0 (flagged), below 0.794 (ESW1 part A: k = 1 does not help)")
W["e2 mass-dependent stiffness mu_in"] = ("CANNOT", "stiffness at fixed N changes the state of the charge (dust part -> div P), not where it is (ACT2 RESULT.md:21-24); it moves no charge across R_k")
# (f)
W["f1 the switched core's own gravity pulling more in"] = ("CANNOT", "Gauss: rearranging charge inside R_k leaves C(<R_k) and the pull at and beyond R_k unchanged; held charge gravitates as the same mass (MBS1 REQUIREMENTS R4.3)")
W["f2 baryonic contraction"] = ("CANNOT", "the runs already carry the baryons as a central point (the most concentrated case); a real disc is less concentrated and lowers D slightly")
g90 = [DEF[f"{f}|z0.0|k{k}|9.0"]["D"]["gen"] for f in FOOTS for k in KS]
W["f3 the resolution fall being an artefact"] = ("CANNOT" if max(g90) < LO else "CAN MEET THE SPEC", f"even the rung-0 values at 9.0 are {min(g90):.3f}-{max(g90):.3f} < 0.794 (CLA3 fits, flagged)")
W["f4 later epoch / more time"] = ("CANNOT", "z 0 is the observed epoch; at 9.0 D_best is flat from z 0.3 to 0 " + ", ".join(f"({f[:3]} {DEF[f'{f}|z0.3|k2|9.0']['D']['best']:.3f} -> {DEF[f'{f}|z0.0|k2|9.0']['D']['best']:.3f})" for f in FOOTS))
W["f5 tides / environment"] = ("CANNOT", "tides strip the outer charge first; they cannot add charge inside R_k")
for k, (w, why) in W.items(): P(f"  {k}: **{w}** -- {why}")
meet = [k for k, (w, _) in W.items() if w == "CAN MEET THE SPEC"]
meet_out = [k for k, (w, _) in W.items() if w.startswith("CAN MEET THE SPEC (")]
nev = [k for k, (w, _) in W.items() if w == "NOT EVALUABLE ON PAPER"]
fal = "NO CANDIDATE MEETS THE SPEC INSIDE THE RECORD'S RANGES" if not meet else "A CANDIDATE MEETS THE SPEC INSIDE THE RECORD'S RANGES"
if not any_def: fal = "NO DEFICIT TO MEET"
P(f"\nfalsification line: {fal}; meets only outside the record's ranges: {meet_out}; open on paper: {nev}")
lane = "NO VERDICT" if not ka_ok else J["lane_spec_word"]
P(f"LANE WORDS: spec {lane}; screen {fal}")
json.dump(dict(words=W, falsification=fal, lane=lane, meet=meet, meet_outside=meet_out, not_evaluable=nev, note="Adopts nothing. kappa = 1/2 FITTED; not theory closed."),
          open(os.path.join(HERE, f"drq1_words{SUF}.json"), "w"), indent=1)
open(os.path.join(HERE, f"drq1_words{SUF}.out"), "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
