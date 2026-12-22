#!/usr/bin/env python3
"""TTG1: the card of the one written theory (FROZEN_CRITERIA.md sections 3 and 4, DEPARTURES.md D8, D11 to D24), and beside it, information only, the stronger-pull theory (OVL1's first equation).
    python3 -B ttg1_card.py   -> ttg1_card.out, .json
Words of G0b, G1, G2, G3, G9 to G14 are read from this lane's outputs; the rest is carried from ALL17's reviewed card with its tag. The words of G8 and G14 are the ones the independent review gave (REVIEW below); this lane does not grade its own missed lines.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, re
H = os.path.dirname(os.path.abspath(__file__)); OUT = []; P_, F_, N_ = "PASS", "FAILS", "NOT DECIDED"
def P(s=""): OUT.append(str(s)); print(s)
J = lambda n: json.load(open(os.path.join(H, n))); T_ = lambda n: open(os.path.join(H, n)).read()
REVIEW = J("review/words.json") if os.path.exists(os.path.join(H, "review/words.json")) else None      # {"G8": {"canonical": word, "alt": word, "why": ...}, "G14": {...}}
AM = ("counted", "lowest", "best", "samemass", "least"); C17 = json.load(open(os.path.join(H, "../ALL17_one_candidate/all17_card.json")))
def one(words): return words[0] if len(set(words)) == 1 else N_                                   # D13, D20: the word all five amounts agree on
def ok(fn, name): return bool(re.search(rf"^PASS {name}\b", T_(fn), re.M))
T = {}
P("TTG1 card: one action, nothing set per galaxy, group or cluster. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED" + ("" if REVIEW else "   [DRAFT: the independent review has not given its words yet; G8 and G14 are entered as NOT DECIDED]"))
for f in ("canonical", "alt"):
    R = {a: J(f"ttg1_rows_{f}_{a}.json") for a in AM}; r = lambda k: [R[a]["rows"][k]["value"] for a in AM]; sh = lambda v, d=3: ", ".join(f"{x:+.{d}f}" if d == 3 else f"{x:.{d}f}" for x in v); i = 0 if f == "canonical" else 1; pick = lambda *a: a[i]; g2 = J(f"ttg1_g2_{f}.json"); fit = J("ttg1_fit.json"); sun = T_("ttg1_rest_sun.out")
    lens = [1 / v[0] for a in AM for k, v in R[a]["G11a"]["groups"].items() if float(k.split("-")[1]) < 0.5]
    g10a, g11, mw = r("G10a"), [R[a]["G11a"]["chi2"] for a in AM], [R[a]["rows"]["MW"]["word"] for a in AM]; z = [max(R[a]["rows"]["G13a"]["value"], key=abs) for a in AM]; xc = r("XCOP")
    q2, sat = re.search(rf"^PASS sun_{f}: .*Q2 at most ([\d.e+-]+), Saturn at most ([\d.]+)", sun, re.M).groups(); al = re.search(rf"^PASS preferred_frame_{f}: .*alpha1 = -8 W/\(1\+W\) = (\S+) .*alpha2 = -W/\(1\+W\) = (\S+) ", sun, re.M).groups(); z1 = ok("ttg1_lattice_static.out", "Z1_static_limit")
    assert z1 and float(q2) < 5.2e-27 and float(sat) < 1 and abs(float(al[0])) < 1e-4 and abs(float(al[1])) < 4e-7
    car = lambda g: (C17[f][g][0], C17[f][g][1], C17[f][g][2]); web = fit[f"box_{f}_P"]["total"] - 3732.755; rev = lambda g: (REVIEW[g][f], "RUN, REVIEWED", REVIEW[g]["why"]) if REVIEW else (N_, "RUN", "waits for the independent review")
    T[f] = {
        "G0b": (P_, "RUN", "meets this lane's frozen line: the action is written, its static limit is derived and checked against the full equations (0.16 per cent), and from about 0.25 Mpc outward the cold amounts come out of the equations. NEEDS CARL'S SIGN-OFF (PRX1:294), on two points: the gate's title asks for a LOCAL action (ARA3:38) and this filter reaches over a distance; and what comes out is a normal full halo, not form B's rule 6. If it is not given: FAILS"),
        "G1": (P_, "RUN", f"Q2 at most {q2} against 5.2e-27"),
        "G2": (g2["word"], "RUN, SET" + pick("", ", FRAGILE"), f"inside in {sum(m['inside'] for m in g2['models'].values())} of the record's five Milky Way models; central model {g2['models']['1.401']['S4']:.4f} and {g2['models']['1.401']['EXT']:.4f} against {pick('1.1614 to 1.1814', '1.1917 to 1.2267')}. ALL17 carried it as PASS, with an outside field this action does not use (D8)"),
        "G3": (P_, "RUN, SET, FRAGILE", f"Saturn {sat} of its line; over it if the Galaxy's disc is lighter ({pick('1.064', '1.101')} at 1.10e-10 m/s^2, reviewer B)"), "G4": car("G4"),
        "G5": (P_, "RUN", "one potential for stars and light: on the lattice Psi and Phi differ by 4e-5 and falling, and ordinary matter feels Newton + eta; the cold part feels Newton alone"), "G6": car("G6"), "G7": car("G7"), "G8": rev("G8"),
        "G9": (P_, "RUN", f"alpha1 {al[0]}, alpha2 {al[1]}"),
        "G10": (F_, "RUN, CARRIED", f"G10a {sh(g10a, 4)} against 0.0660 dex, met by {sum(v <= 0.0660 for v in g10a)} of 5 amounts; G10c about {pick('-0.65', '-0.69')} dex against -0.10 with the law alone (SHO25), and cold mass makes it worse, so it fails with every amount"),
        "G11": (one([P_ if R[a]["G11a"]["ok"] else F_ for a in AM]), "RUN", f"chi2 {', '.join(f'{v:.0f}' for v in g11)} against 73.68; the model bends light {min(lens):.1f} to {max(lens):.1f} times too much inside 0.45 Mpc"),
        "G12": (F_ if set(mw) == {F_} else N_, "RUN", f"V(20) {', '.join(f'''{sorted(v[1] for v in R[a]['rows']['MW']['V'])[2]:.0f}''' for a in AM)} km/s in the central model; votes against with every amount: {', '.join(sorted(set.intersection(*[set(R[a]['rows']['MW']['against']) for a in AM])))}"),
        "G13": (one([F_ if abs(b) > 2 else N_ for b in z]), "RUN", f"cluster shear {', '.join(f'{v:+.1f}' for v in z)} errors against 2; X-COP {sh(xc)} against 0.05 (D16)"),
        "G14": rev("G14"), "G15": car("G15"), "G16": car("G16")}
    assert len(T[f]) == 17; c = [sum(v[0] == w for v in T[f].values()) for w in (P_, F_, N_)]; P(f"\n[{f}] {c[0]} PASS / {c[1]} FAILS / {c[2]} NOT DECIDED" + (f"      (amounts, in this order: counted halos; lowest ratio of the boxes; best resolved box; same ordinary mass, mean; same, lowest)")); T[f + "_count"] = c
    for k, v in T[f].items(): P(f"  {k:4s} {v[0]:12s} {v[1]:22s} {v[2]}")
    P(f"  without Carl's sign-off on G0b: {c[0] - 1} PASS / {c[1] + 1} FAILS / {c[2]} NOT DECIDED")
    P(f"  beside it, no gate: raw cosmic shear (KiDS-Legacy) chi^2 +{J('ttg1_shear.json')[f]['d']:.1f} over Newton's web, EXCLUDED; CMB with the boxes' web: change {web:+.2f} at best fit, line 4, {'MISSED' if web > 4 else 'met'}; light-cone form of H3: FAILS (one global time)")
P("\nBESIDE IT, information only: OVL1's first equation, 'the stronger pull wins' (g = max(law, Newton of all), counted halos with their published squeeze). Only words its own lane or this one computed; the rest NOT DECIDED")
P("  met by its lane, one row of the gate each: G10a 0.0549 / 0.0581 (0.0660), X-COP +0.002, cluster shear -1.17, -1.34 / -1.06, -1.23 (2). Not met: G11a 171 / 148 (73.68) -> G11 FAILS. Milky Way not decided.")
P("  G4, G5, G7 as here (same clock, same one potential for light and stars, a field). G2: a scoping look only: on canonical the Sun lies where the law is off, so wide pairs would show nothing (gate wants 16 to 18 per cent); on alt 15 to 22 per cent of extra pull where the law alone gives 37 to 43. NOT DECIDED until run.")
P("  G0b, G1, G3, G6, G8, G9, G10, G12, G13, G14, G15, G16 NOT DECIDED: its field equation is written and has one solution; two of its numbers are set by hand; moving bodies, the Solar System and the CMB were never computed for it. Raw cosmic shear excludes it too, by its own lane (+170 / +218).")
json.dump(T, open(os.path.join(H, "ttg1_card.json"), "w"), indent=1); open(os.path.join(H, "ttg1_card.out"), "w").write("\n".join(OUT) + "\n")
