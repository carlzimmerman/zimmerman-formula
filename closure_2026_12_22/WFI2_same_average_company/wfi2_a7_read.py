"""WFI2 addendum A7, part 1: words and numbers over six random draws at 2720 square degrees. python3 -B wfi2_a7_read.py <run folder> -> wfi2_a7_draws.out. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
import json, os, re, sys; sys.dont_write_bytecode = True
import numpy as np
from scipy.stats import chi2 as CH
R = sys.argv[1]; HERE = os.path.dirname(os.path.abspath(__file__)); C = ["ML_2720"] + [f"D{k}" for k in range(2, 7)]; Q = "repo/closure_2026_12_22/"; W, W3 = Q + "WFI2_same_average_company/", Q + "WFI3_second_yardstick/"; OUT = []
def say(t): print(t, flush=True); OUT.append(t)
J = lambda c, f: json.load(open(os.path.join(R, c, f))); T = lambda c, f: open(os.path.join(R, c, f)).read(); n1 = lambda v, d=2: " ".join(f"{x:.{d}f}" for x in v)
def word2(lo, hi, k): return "FOLLOWS THE KIND" if lo <= 0 and hi < 1 else "BETWEEN THE TWO" if lo > 0 and hi < 1 else "FOLLOWS WHAT FELL IN" if lo > 0 else "CANNOT TELL"
def word3(lo, hi, k): return "SIMBA DOES AS THE FIRST SIMULATION DID" if lo > 0 and hi > 1 else "SIMBA FITS THE SKY" if hi < 1 and lo < 0 else "BETWEEN" if lo > 0 else "CANNOT TELL"
def tell(nm, x, e, w, rule): x, e = np.array(x), np.array(e); E = np.hypot(np.median(e), x.std(ddof=1)); m = np.median(x); say(f"{nm}: x by draw {n1(x)} (own error {np.median(e):.2f}); median {m:+.2f}, error with the spread of the draws {E:.2f}; word of the median {rule(m - 2 * E, m + 2 * E, 0)}; words by draw " + "; ".join(f"{k} x{w.count(k)}" for k in dict.fromkeys(w)) + ("" if len(set(w)) == 1 else " -> HANGS ON THE DRAW"))
say("checks passed: " + "; ".join(f"{c} WFI2 {J(c, W + 'wfi2_checks.json')['ok']}, A4 {J(c, W + 'wfi2_a4_check.json')['ok']}, WFI3 {J(c, W3 + 'wfi3_check.json')['ok']}" for c in C))
for f in ("canonical", "alt"): j = [J(c, W + "wfi2.json")[f] for c in C]; tell(f"WFI2 {f}", [a["x"][0] for a in j], [a["x"][1] for a in j], [a["word"] for a in j], word2)
b = []
for c in C: j = J(c, W + "wfi2_a4_real.json")["main"]; k = min(j, key=lambda z: j[z][0]); b.append((j[k][0], k, j["0.0 0.0"][0]))
p = [CH.sf(x[0], 18) for x in b]; m = float(np.median([x[0] for x in b])); pm = CH.sf(m, 18); say("A4, best halo world by draw: " + "; ".join(f"{x[0]:.1f} (late growth {x[1]}, chance {q:.4f})" for x, q in zip(b, p)) + f"; median {m:.1f} for 18, chance {pm:.4f}: " + ("A HALO WORLD FITS" if pm >= .05 else "NO HALO WORLD TRIED FITS (weighted version)" if pm < .01 else "NOT SETTLED") + f"; plain halos (no link) {n1([x[2] for x in b], 1)}")
for f in ("canonical", "alt"): v = [re.search(rf"late-halo link 0.0, law on {f}.*best N (\S+): (\S+) for 17", T(c, W + "wfi2_a4_law.out")).groups() for c in C]; say(f"law on {f} through A4's numbers, measured from the simulated red curve: best chi-square " + " ".join(x[1] for x in v) + " for 17; N " + " ".join(x[0] for x in v) + "; lead over the best halo world " + n1([a[0] - float(x[1]) for a, x in zip(b, v)], 1))
v = [[float(z) for z in re.search(r"as observed, all samples: what fell in: f (\S+) \+- (\S+),", T(c, W + "wfi2_a3.out")).groups()] for c in C]; u = [[float(z) for z in re.search(r"put back, all samples: what fell in: f (\S+) \+- (\S+),", T(c, W + "wfi2_a3.out")).groups()] for c in C]; say(f"A3, red galaxies at equal company, pull f as observed: {n1([a[0] for a in v])} (own error {v[0][1]}); put back {n1([a[0] for a in u])}")
for n in ("g - r (main)", "star formation"): j = [J(c, W3 + "wfi3_fixed.json") for c in C]; tell(f"WFI3 {n}", [a[n + ", all 18"][0] for a in j], [a[n + ", all 18"][1] for a in j], [a[n] for a in j], word3)
g = [re.findall(r"x = (\S+) \+- (\S+)  -> (.*?) \|", T(c, "log_sp_part1.txt")) for c in C]
for i, n in enumerate(("g - r (main)", "star formation")): tell(f"WFI3 second program, {n}", [float(a[i][0]) for a in g], [float(a[i][1]) for a in g], [a[i][2] for a in g], word3)
open(os.path.join(HERE, "wfi2_a7_draws.out"), "w").write("\n".join(OUT) + "\n")
