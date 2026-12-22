#!/usr/bin/env python3
"""ALL17 step 4: the card. Only G10a, G11, G12 and G13's numbers are read from this lane's outputs; every other word is typed in from the lane named beside it. FROZEN_CRITERIA.md section 4 sets the words and tags.
    python3 -B all17_card.py      -> all17_card.out
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os
H = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(s=""): OUT.append(str(s)); print(s)
J = lambda n: json.load(open(os.path.join(H, n))); P_, F_, N_ = "PASS", "FAILS", "NOT DECIDED"
P("ALL17 card. One curve per footing: the one with the least G11a (canonical: form F4, which meets G11a; alt: form F5, which does not)"); T = {}
for f in ("canonical", "alt"):
    r = J(f"all17_rows_{f}_lens.json"); R, g = r["rows"], r["G11a"]; i = 0 if f == "canonical" else 1; z = R["G13a"]["value"]; pick = lambda *a: a[i]
    T[f] = {
        "G0b": (F_, "RUN", "the cold amounts are set by hand; no equation gives them"),
        "G1": (P_, "CARRIED", f"Q2 {pick('1.69e-27', '1.78e-27')} against 5.2e-27 (SHO31)"),
        "G2": (P_, "CARRIED, SET, FRAGILE", f"boost {pick('1.163 / 1.167', '1.219 / 1.197')} in the band at 1.90e-10; {pick('1.134 / 1.135', '1.186 / 1.161')}, below it, at the Sun's measured 2.32e-10 (SHO31)"),
        "G3": (P_, "CARRIED", f"Saturn {pick('0.902', '0.988')} of its line (SHO31)"),
        "G4": (P_, "CARRIED", "wave speed exactly c (NWT9, SHO30)"),
        "G5": (P_, "CARRIED", "one potential for stars and light (NWT9); the cold part feels a different one"),
        "G6": (P_, "CARRIED, SET", f"Pal 4 p {pick('0.092', '0.082')}; the 30 pc length was chosen on it (SHO25, SHO31)"),
        "G7": (P_, "CARRIED", "the cold part is a field"),
        "G8": (N_, "NOT SHOWN", "at rest and at linear order healthy (NWT9, SHO30); the version that survives growth (SYN11A) carries the filter by hand; non-linear health not computed"),
        "G9": (P_, "CARRIED", "alpha1 -3e-11, alpha2 4e-12 (NWT9, from SHO30), with the filter carried in by hand"),
        "G10": (F_, "RUN, CARRIED", f"G10a {R['G10a']['value']:.4f} of 0.0660 dex, met; G10c about {pick('-0.65', '-0.69')} dex against -0.10 (SHO25)"),
        "G11": (P_ if g["ok"] else F_, "RUN, SET", f"chi2 {g['chi2']:.1f} against 73.68; worst group {g['worst']:.2f} sigma of 2"),
        "G12": (F_ if R["MW"]["word"] == "FAILS" else N_, "RUN", f"votes against: {', '.join(R['MW']['against'])}"),
        "G13": (N_, "RUN", f"Z {z[0]:+.2f}, {z[1]:+.2f}, inside 2, but the gate waits for a survey team's profile"),
        "G14": (N_, "NOT SHOWN", "the CMB peaks were never run for a law that reads ordinary matter only (NWT9 and SYN11A list them as not done); corrected after the review, first entered as PASS"),
        "G15": (N_, "CARRIED", "waits for Gaia DR5"), "G16": (N_, "CARRIED", "waits for a new pulsar sample")}
    assert len(T[f]) == 17; c = [sum(v[0] == w for v in T[f].values()) for w in (P_, F_, N_)]; P(f"\n[{f}] {c[0]} PASS / {c[1]} FAILS / {c[2]} NOT DECIDED" + ("   COMPLETE" if c[0] == 17 else ""))
    for k, v in T[f].items(): P(f"  {k:4s} {v[0]:12s} {v[1]:22s} {v[2]}")
done = all(v[0] == P_ for f in T for v in T[f].values()); P(f"\nLANE WORD: {'COMPLETE' if done else 'NOT COMPLETE'}")
for f in T:
    six = J(f"all17_rows_{f}_lens.json")["not_met"]; P(f"six rows at once [{f}]: {'ALL SIX AT ONCE, BY HAND' if not six else 'NOT EVEN BY HAND; not met: ' + ', '.join(six)}")
json.dump(T, open(os.path.join(H, "all17_card.json"), "w"), indent=1); open(os.path.join(H, "all17_card.out"), "w").write("\n".join(OUT) + "\n")
