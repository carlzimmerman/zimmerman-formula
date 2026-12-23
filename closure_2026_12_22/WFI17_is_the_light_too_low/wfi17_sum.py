"""WFI17: the factors put together and the word of the criteria. Reads the .json of the other programs only.
python3 -B wfi17_sum.py -> wfi17_sum.out, .json"""
import os, json, math, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); L = lambda n: json.load(open(os.path.join(HERE, n))); OUT = []
def P_(s=""): print(s, flush=True); OUT.append(s)
F, NE, SI, AN, BI, ME = L("wfi17_faults_real.json"), L("wfi17_near_real.json"), L("wfi17_sim.json"), L("wfi17_anchor_real.json"), L("wfi17_bins_real.json"), L("wfi17_members.json"); fm = lambda x, d=2: " ".join(f"{v:.{d}f}" for v in np.atleast_1d(x)); SK = {"both": "both, one f per class", "KiDS": "KiDS", "DECADE": "DECADE"}
BASE = {"both": (.655, .030, [.68, .69, .57]), "KiDS": (.654, .047, None), "DECADE": (.656, .064, None)}
sim = []                                                                       # right ways: my halos with WFI7's soft edge; Einasto
for c in "012": a, b = SI[c]["NFW, smooth edge at 2.6 virial radii"][0], SI[c]["Einasto, slope 0.18"][0]; sim.append((2 / (a + b), abs(1 / a - 1 / b) / 2))
sim = np.array(sim); csim = (sim[:, 0].mean(), sim[:, 1].mean()); blind = np.array([1 / SI[c]["blind"][0] for c in "012"])
def near(k): n = NE[f"near|{k}"]; on = abs(n["A"]) >= 2 * n["eA"]; return (n["ai"] / n["a0"], n["e"] / n["a0"], np.array(n["ac"]) / n["a0"]) if on else (1., abs(n["slope"]) * n["eA"] / n["a0"], np.ones(3))
def word(C, e, f0, e0, fr=True):
    f = f0 * C; ej = math.hypot(f * e / C, math.hypot(e0 * C, .06))
    if C - 1 >= 2 * e and C >= 1.25 and abs(.93 - f) <= 2 * ej: return "THE LIGHT IS READ TOO LOW"
    if C - 1 >= 2 * e and C >= 1.07: return "A PART"
    r = AN["0|main"]; return "THE LIGHT STANDS" if f0 * (C + 2 * e) < .81 and not r[0] + 2 * r[1] < .85 else "CANNOT TELL"
def row(lab, k="both", pri="main", cz=None, cn=None, cs=None, show=False):
    z = F[f"cz|{SK[k]}|{pri}"]; cz = (z["cz"], z["e"]) if cz is None else cz; cn = near(k)[:2] if cn is None else cn; cs = csim if cs is None else cs; T = [("redshifts, foreground share, shapes (c_z)", cz), ("fading with distance (c_near)", cn), ("lone lenses (c_lone)", (1., 0.)), ("shape calibration (c_cal)", (1., .03)), ("simulated signal (c_sim)", cs)]; C = float(np.prod([t[1][0] for t in T])); e = C * math.sqrt(sum((t[1][1] / t[1][0]) ** 2 for t in T)); f0, e0, _ = BASE[k]; w = word(C, e, f0, e0)
    if show: [P_(f"   {n:46s} {a:.3f} +- {b:.3f}") for n, (a, b) in T]
    P_(f"{lab:58s} C {C:.3f} +- {e:.3f}; light {f0 * C:.3f} +- {math.hypot(f0 * e, e0 * C):.3f}; {w}"); return C, e, w, f0 * C, math.hypot(f0 * e, e0 * C)
P_("== main"); M = row("both surveys", show=True)
fr = {t: BI[f"both, one f per class|{t}|False"] for t in "123"}; b0 = BI["both, one f per class|0|True"]["f0"]; ff = np.array([fr[t]["f0"] for t in "123"]); ee = np.array([fr[t]["e"] for t in "123"]); free = (ff.mean() / b0, math.hypot(ee.mean(), (ff.max() - ff.min()) / 2) / b0)
b120 = NE["beyond"][1]; b60 = NE["near|both"]; fars = L("wfi17_far.json")
P_("== rows"); R = [row("KiDS alone", "KiDS"), row("DECADE alone", "DECADE"), row("far source bins alone (in place of c_z)", cz=(fars["ratio"], fars["e"])), row("120 to 300 kpc alone (in place of c_near)", cn=(b120[0] / .655, math.sqrt(max(b120[1] ** 2 - .028 ** 2, 1e-6)) / .655)), row("the blind program's simulated signal", cs=(blind.mean(), csim[1])), row("c_z with every fault free", cz=free), row("no c_near", cn=(1., abs(b60["slope"]) * b60["eA"] / b60["a0"])) ]
P_("-- rows of A2 and further ones, not among the criteria's"); X = [row(f"faults: {p}", pri=p) for p in ("to 1 Mpc", "without published", "without z 0.3 to 0.5")] + [row("no c_near, simulated signal of WFI7 as it is", cn=(1., .05), cs=(1., .02))]
frag = sorted({r[2] for r in R if r[2] != M[2]}); P_(f"WORD: {M[2]}" + (f", FRAGILE (rows give also {', '.join(frag)})" if frag else ""))
z = F[f"cz|{SK['both']}|main"]; cn = near("both")
P_("== by star-mass class (10.6 to 10.9, 10.9 to 11.2, above 11.2)"); czc = np.array(z["byclass"]); csc = sim[:, 0]; Cc = czc * cn[0] * csc; ec = Cc * np.sqrt((z["e"] / z["cz"]) ** 2 + (cn[1] / cn[0]) ** 2 + .03 ** 2 + (sim[:, 1] / csc) ** 2); b = np.array(BASE["both"][2]); P_(f"   c_z {fm(czc)}; c_near {cn[0]:.2f} for all; c_sim {fm(csc, 3)} +- {fm(sim[:, 1], 3)}; C {fm(Cc)} +- {fm(ec)}; light {fm(b)} -> {fm(b * Cc)} +- {fm(b * ec)} (WFI7's own errors apart); speeds 1.15 1.01 0.76")
Cn = czc * csc; P_(f"   without c_near: C {fm(Cn)}; light {fm(b * Cn)}")
hi = [r[3] + 2 * r[4] for r in [M] + R]; P_(f"0.93 within two errors of the light in: main {'yes' if .93 <= M[3] + 2 * math.hypot(M[4], .06) else 'no'}; highest row {max(r[3] for r in R):.3f}"); P_(f"needed to reach 0.93: C 1.42; main C + 2 errors {M[0] + 2 * M[1]:.2f}")
json.dump(dict(C=M[0], e=M[1], word=M[2], fragile=frag, light=M[3:], byclass=Cc.tolist(), ebyclass=ec.tolist(), nonear=Cn.tolist()), open(os.path.join(HERE, "wfi17_sum.json"), "w"), indent=0); open(os.path.join(HERE, "wfi17_sum.out"), "w").write("\n".join(OUT) + "\n")
