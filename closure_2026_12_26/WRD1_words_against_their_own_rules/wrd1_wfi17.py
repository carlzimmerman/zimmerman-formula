"""WRD1: the word of WFI17 as its frozen page asks for it, before amendment A1 put other numbers in the place of the priors.
Reads WFI17's stored .json files only; runs none of its programs and writes nothing into its folder.
python3 -B wrd1_wfi17.py -> wrd1_wfi17.out
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* are FITTED; no footing enters."""
import json, math, os
ME = os.path.dirname(os.path.abspath(__file__)); W = os.path.join(os.path.dirname(os.path.dirname(ME)), "closure_2026_12_22", "WFI17_is_the_light_too_low")
L = lambda n: json.load(open(os.path.join(W, n))); OUT = []
def say(s=""): print(s); OUT.append(s)
BI, NE, SI, AN, FA, FR = (L(f"wfi17_{n}.json") for n in ("bins_real", "near_real", "sim", "anchor_real", "far", "faults_real"))
NAME = {"both": "both, one f per class", "KiDS": "kids", "DECADE": "DECADE"}; BASE = {"both": .655, "KiDS": .654, "DECADE": .656}; EB = {"both": .030, "KiDS": .047, "DECADE": .064}
mean = lambda x: sum(x) / len(x)
sim = [(2 / (a + b), abs(1 / a - 1 / b) / 2) for a, b in ((SI[c]["NFW, smooth edge at 2.6 virial radii"][0], SI[c]["Einasto, slope 0.18"][0]) for c in "012")]
CS = (mean([x[0] for x in sim]), mean([x[1] for x in sim])); BLIND = (mean([1 / SI[c]["blind"][0] for c in "012"]), CS[1])
def cz(k, prior=True, full=True):
    """section 3.1 of the frozen page: f(M1 with prior) over f(M0); error = the fit's own joined with half the range of M1 to M3.
    full: the whole error of the fit of M1; else only what the fault adds to the error of M0 (amendment A1's reading of "own")"""
    b = {m: BI[f"{NAME[k]}|{m}|{prior}"] for m in "123"}; z = BI[f"{NAME[k]}|0|True"]; f = [b[m]["f0"] for m in "123"]
    own = b["1"]["e"] if full else math.sqrt(max(b["1"]["e"] ** 2 - z["e"] ** 2, 0)); return b["1"]["f0"] / z["f0"], math.hypot(own, (max(f) - min(f)) / 2) / z["f0"]
def near(k):
    n = NE[f"near|{k}"]; return (n["ai"] / n["a0"], n["e"] / n["a0"]) if abs(n["A"]) >= 2 * n["eA"] else (1., abs(n["slope"]) * n["eA"] / n["a0"])
def word(C, e, k):
    f0, e0 = BASE[k], EB[k]; f = f0 * C; ej = math.hypot(f * e / C, math.hypot(e0 * C, .06)); r = AN["0|main"]
    if C - 1 >= 2 * e and C >= 1.25 and abs(.93 - f) <= 2 * ej: return "THE LIGHT IS READ TOO LOW"
    if C - 1 >= 2 * e and C >= 1.07: return "A PART"
    return "THE LIGHT STANDS" if f0 * (C + 2 * e) < .81 and not r[0] + 2 * r[1] < .85 else "CANNOT TELL"
def row(lab, k="both", z=None, n=None, s=None, full=True):
    T = [z or cz(k, full=full), n or near(k), (1., 0.), (1., .03), s or CS]; C = math.prod(t[0] for t in T); e = C * math.sqrt(sum((t[1] / t[0]) ** 2 for t in T)); w = word(C, e, k)
    say(f"{lab:62s} c_z {T[0][0]:.3f} +- {T[0][1]:.3f}, c_near {T[1][0]:.3f}; C {C:.3f} +- {e:.3f}; light {BASE[k] * C:.3f}, upper end {BASE[k] * (C + 2 * e):.3f} (line 0.81): {w}"); return w
say("== control: with the c_z that amendments A1 to A3 put in its place the printed word must come back")
z = FR[f"cz|{NAME['both']}|main"]; c = row("as printed on 22 December", z=(z["cz"], z["e"])); say(f"   {'PASS' if c == L('wfi17_sum.json')['word'] == 'CANNOT TELL' else 'FAIL'}: stored word {L('wfi17_sum.json')['word']}, stored C {L('wfi17_sum.json')['C']:.3f} +- {L('wfi17_sum.json')['e']:.3f}")
b120, b60 = NE["beyond"][1], NE["near|both"]
def fragile(full):
    R = {"KiDS alone": row("KiDS alone", "KiDS", full=full), "DECADE alone": row("DECADE alone", "DECADE", full=full), "far source bins alone": row("far source bins alone (in place of c_z)", z=(FA["ratio"], FA["e"])),
         "rings beyond 120 kpc alone": row("120 to 300 kpc alone (in place of c_near)", n=(b120[0] / .655, math.sqrt(max(b120[1] ** 2 - .028 ** 2, 1e-6)) / .655), full=full), "the blind program's simulated signal": row("the blind program's simulated signal", s=BLIND, full=full),
         "c_z without priors": row("c_z without priors", z=cz("both", False, full)), "no c_near": row("no c_near", n=(1., abs(b60["slope"]) * b60["eA"] / b60["a0"]), full=full)}
    return R
for full, t in ((True, "the whole error of the fit counted as its own"), (False, "only what the fault adds to the error counted as its own")):
    say(); say(f"== the frozen page's c_z, {t}"); m = row("both surveys", full=full); R = fragile(full); o = [f"{n}: {w}" for n, w in R.items() if w != m]; say(f"WORD BY THE FROZEN PAGE: {m}" + (f", FRAGILE ({'; '.join(o)})" if o else ", no row turns it"))
say(); say("== and with OLR1's repair of 23 December (light that fades with distance is then seen at 1.8 errors, below the line of 2, so c_near = 1)"); row("both surveys, c_near 1", n=(1., abs(b60["slope"]) * b60["eA"] / b60["a0"])); say("   (the base amplitude is WFI17's; OLR1's own sum is in its folder)")
say(); say("WRD1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
open(os.path.join(ME, "wrd1_wfi17.out"), "w").write("\n".join(OUT) + "\n")
