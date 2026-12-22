"""WFI2 addendum A5, last step: reads the outputs of the four copies and applies the frozen rules. python3 -B wfi2_a5_read.py <folder of wfi2_a5_build.py> -> wfi2_a5.out. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
import json, os, re, sys; sys.dont_write_bytecode = True
import numpy as np
TOP = sys.argv[1]; HERE = os.path.dirname(os.path.abspath(__file__)); W = "repo/closure_2026_12_22/WFI2_same_average_company"; OUT = []
def say(t): print(t, flush=True); OUT.append(t)
J = lambda c, f, d=W: json.load(open(os.path.join(TOP, c, d, f)))
def places(c):
    """mean of the nine places, weights 1 / error^2, errors as printed by wfi2_a4.py; error of the mean from the same (the nine are taken as independent)"""
    t = open(os.path.join(TOP, c, W, "wfi2_a4_real.out")).read(); n = lambda s: np.array([float(x) for x in re.findall(r"[+-]?\d+\.\d+", s)]); p = n(re.search(r"places (.*)", t).group(1))[:9]; e = n(re.search(r"errors (.*)", t).group(1))[9:18]; w = 1 / e ** 2; return (p * w).sum() / w.sum(), w.sum() ** -.5
def grade(z): return "3 errors or more" if z >= 3 else "2 to 3 errors" if z >= 2 else "less than 2 errors"
say("control, largest difference from the published numbers: " + ", ".join(f"{f} {max(abs(a - b) for a, b in zip(*[[float(x) for x in re.findall(r'-?[0-9.]+(?:e-?[0-9]+)?', json.dumps(q))] for q in (json.load(open(os.path.join(HERE, f))), J('O', f))])):.1e}" for f in ("wfi2.json", "wfi2_a4_real.json")))
for c in ("O", "M", "ML", "B"):
    j = J(c, "wfi2.json"); y = np.concatenate(j["y"]); C = np.array(j["canonical"]["cov"]); v = np.linalg.solve(C, np.ones(9)); m, e = v @ y / v.sum(), v.sum() ** -.5
    say(f"{c}: mean speed offset {m:+.4f} +- {e:.4f}, {-m / e:.2f} errors below zero ({grade(-m / e)}); " + "; ".join(f"{f} {j[f]['word']}, x {j[f]['x'][0]:+.3f} +- {j[f]['x'][1]:.3f}, lower edge {j[f]['x'][0] - 2 * j[f]['x'][1]:+.3f}, upper {j[f]['x'][0] + 2 * j[f]['x'][1]:+.3f}" for f in ("canonical", "alt")))
for c in ("O", "ML"): m, e = places(c); say(f"{c}: mean place {m:+.4f} +- {e:.4f}, {m / e:.2f} errors above zero ({grade(m / e)})")
for c in ("O", "ML"): j = J(c, "wfi2_a4_real.json")["main"]; k = min(j, key=lambda z: j[z][0]); say(f"{c}: A4, best halo world {k}: chi-square {j[k][0]:.1f} for 18; speeds {j[k][1]:.1f}, places {j[k][2]:.1f}")
sp = os.path.join(TOP, "ML", W, "second_program"); t2 = open(os.path.join(sp, "a4_second.out")).read(); a = [float(x) for x in re.search(r"weighted means: speeds (\S+) \+- (\S+), places (\S+) \+- (\S+)", t2).groups()]; say(f"ML, second program: mean speed offset {a[0]:+.3f} +- {a[1]:.3f} ({grade(-a[0] / a[1])}), mean place {a[2]:+.3f} +- {a[3]:.3f} ({grade(a[2] / a[3])}); A4 word {re.search('WORD: (.*)', t2).group(1)}"); u = open(os.path.join(sp, "second.out")).read(); say("ML, second program, words: " + "; ".join(re.sub(" +", " ", x) for x in re.findall(r"main +((?:canonical|alt) .*)", u)))
for l in ("0.0", "0.5", "1.0"): c = open(os.path.join(sp, "a4_calibrated.out")).read().split(f"eaten {l} times")[1].split("lead of the law:")[1].split("\n")[0]; say(f"ML, second program, red galaxies put right, blue lost {l} times as much: lead of the law{c}")
open(os.path.join(HERE, "wfi2_a5.out"), "w").write("\n".join(OUT) + "\n")
