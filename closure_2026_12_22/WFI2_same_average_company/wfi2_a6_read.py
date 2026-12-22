"""WFI2 addendum A6, last step: reads the outputs at every sky area and applies the frozen rules. python3 -B wfi2_a6_read.py <folder of wfi2_a5_build.py> <folder of wfi2_a6_build.sh> -> wfi2_a6.out.
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing."""
import json, os, pickle, re, sys; sys.dont_write_bytecode = True
import numpy as np
A5, A6 = sys.argv[1:3]; HERE = os.path.dirname(os.path.abspath(__file__)); C22 = "repo/closure_2026_12_22"; W, W3 = C22 + "/WFI2_same_average_company", C22 + "/WFI3_second_yardstick"; OUT = []
D = {"ML 3833 (A5)": os.path.join(A5, "ML")} | {n: os.path.join(A6, n.replace(" ", "_")) for n in ("ML 3833", "ML 2720", "ML 2600", "ML 3000", "M 2720", "B 2720")}; BIG = list(D)[:5]
def say(t): print(t, flush=True); OUT.append(t)
J = lambda c, f, d=W: json.load(open(os.path.join(D[c], d, f))); T = lambda c, f, d=W: open(os.path.join(D[c], d, f)).read(); num = lambda s: np.array([float(x) for x in re.findall(r"[+-]?\d+\.\d+", s)])
def places(c): t = T(c, "wfi2_a4_real.out"); p = num(re.search(r"places (.*)", t).group(1))[:9]; e = num(re.search(r"errors (.*)", t).group(1))[9:18]; w = 1 / e ** 2; return p, e, (p * w).sum() / w.sum(), w.sum() ** -.5
grade = lambda z: "3 errors or more" if z >= 3 else "2 to 3 errors" if z >= 2 else "less than 2 errors"
y0, p0 = np.concatenate(J("ML 3833 (A5)", "wfi2.json")["y"]), places("ML 3833 (A5)")[0]
say("control, the sky's own numbers against A5 (must be 0): " + "; ".join(f"{c}: speeds {np.abs(np.concatenate(J(c, 'wfi2.json')['y']) - y0).max():.1e}, places {np.abs(places(c)[0] - p0).max():.1e}" for c in BIG[1:]))
for c in BIG[1:]:
    t = []
    for f, lo in (("wfi2_mock", (9.1, 9.95)), ("wfi2_w3um", (9.1, 9.95)), ("wfi2_w3simba", (9.0, 9.7))):
        sc = pickle.load(open(os.path.join(D[c], "cache", f + ".pkl"), "rb"))[1]; t.append(min(min(np.interp(dict(near=9.5, far=10., deep=10.3)[k], v[1], v[0]) - lo[0], np.interp(10.3, v[1], v[0]) - lo[1]) for k, v in sc.items()))
    say(f"control 1 of the amendment, {c}: smallest distance of a matched limit from its floor (dex; UniverseMachine, the same in WFI3, Simba; line 0.05): " + " ".join(f"{x:.3f}" for x in t) + (" PASS" if min(t) >= .05 else " FAIL"))
a, b = J("ML 3833 (A5)", "wfi2.json"), J("ML 3833", "wfi2.json"); u, v = (J(c, "wfi3_fixed.json", W3) for c in ("ML 3833 (A5)", "ML 3833")); k4 = [re.search(r"best family of main: (.*?), without|best family of main: (.*)", T(c, "wfi2_a4_real.out")).group(0)[:75] for c in BIG[:2]]
r = [(f, a[f]["x"], b[f]["x"], a[f]["word"], b[f]["word"]) for f in ("canonical", "alt")] + [("WFI3 " + n, u[n + ", all 18"], v[n + ", all 18"], u[n], v[n]) for n in ("g - r (main)", "star formation")]
say("control 2 of the amendment, lower floors at 3833 against A5: " + "; ".join(f"{n}: x {p[0]:+.3f} -> {q[0]:+.3f}, {abs(p[0] - q[0]) / p[1]:.2f} errors, word {'the same' if w == z else w + ' -> ' + z}" for n, p, q, w, z in r) + f"; A4 {k4[0]} -> {k4[1]}: " + ("PASS" if all(abs(p[0] - q[0]) / p[1] < .5 and w == z for n, p, q, w, z in r) else "FAIL"))
for c in D: say(f"checks {c}: " + "; ".join(t for t in [f"WFI2 {J(c, 'wfi2_checks.json')['ok']}"] + ([re.search(r"check: true family.*", T(c, "wfi2_a4_check.out")).group(0), "WFI3 " + re.search(r"check 1:.*", T(c, "wfi3_check.out", W3)).group(0)] if c in BIG else [])))
for c in D:
    j = J(c, "wfi2.json"); y = np.concatenate(j["y"]); v = np.linalg.solve(np.array(j["canonical"]["cov"]), np.ones(9)); m, e = v @ y / v.sum(), v.sum() ** -.5
    say(f"{c}: mean speed offset {m:+.4f} +- {e:.4f}, {-m / e:.2f} errors ({grade(-m / e)}); " + "; ".join(f"{f} {j[f]['word']}, x {j[f]['x'][0]:+.3f} +- {j[f]['x'][1]:.3f} (2-error edges {j[f]['x'][0] - 2 * j[f]['x'][1]:+.3f}, {j[f]['x'][0] + 2 * j[f]['x'][1]:+.3f}), chi-square {j[f]['x'][2]:.1f}" for f in ("canonical", "alt")))
for c in BIG: _, _, m, e = places(c); j = J(c, "wfi2_a4_real.json")["main"]; k = min(j, key=lambda z: j[z][0]); t = re.search(r"best family of main:.*", T(c, "wfi2_a4_real.out")); say(f"{c}: mean place {m:+.4f} +- {e:.4f}, {m / e:.2f} errors ({grade(m / e)}); A4 {t.group(0)}; (speeds {j[k][1]:.1f}, places {j[k][2]:.1f})")
for c in BIG: j = J(c, "wfi3_fixed.json", W3); say(f"{c}: WFI3 " + "; ".join(f"{n}: x {j[n + ', all 18'][0]:+.2f} +- {j[n + ', all 18'][1]:.2f}, against the sky {j[n + ', all 18'][2]:.1f}, {j[n]}" for n in ("g - r (main)", "star formation")))
for c in (BIG[0], BIG[2]):
    say(f"{c}, law through A4's numbers: " + " | ".join(re.findall(r"late-halo link (.*?), N .*?; (best N .*)", T(c, "wfi2_a4_law.out"))[i][0] + ": " + re.findall(r"late-halo link (.*?), N .*?; (best N .*)", T(c, "wfi2_a4_law.out"))[i][1] for i in range(4)))
    n = 0; t = T(c, "wfi2_red_share.out")
    for s in ("near", "far", "deep"):
        b = t.split(f"== {s}")[1].split("== ")[0]; g = lambda k: [num(x) for x in re.search(r"RED  ln share.*?" + k + r" *: (.*?)\+-(.*)", b).groups()]; a, u = g("sky, weighted"), g("UniverseMachine, full"); z = (a[0] - u[0]) / np.hypot(a[1], u[1]); n += (abs(z) < 2).sum(); say(f"{c}: red share inside 150 of 500 kpc, {s}: sky {a[0]}, UniverseMachine {u[0]}, errors apart {z.round(1)}")
    say(f"{c}: red classes in which UniverseMachine agrees with the sky within 2 errors: {n} of 9"); [say(f"{c}: A3 {x.strip()}") for x in re.findall(r".*what fell in.*", T(c, "wfi2_a3.out"), re.I)[:4]]
    say(f"{c}: rows of WFI2: " + "; ".join(re.findall(r"(?:canonical|alt): main word.*", T(c, "wfi2_rows.out"))))
    S = os.path.join(W, "second_program"); t2 = T(c, "a4_second.out", S); a = [float(x) for x in re.search(r"weighted means: speeds (\S+) \+- (\S+), places (\S+) \+- (\S+)", t2).groups()]; say(f"{c}, second program: mean speed offset {a[0]:+.3f} +- {a[1]:.3f} ({grade(-a[0] / a[1])}), mean place {a[2]:+.3f} +- {a[3]:.3f} ({grade(a[2] / a[3])}); A4 word {re.search('WORD: (.*)', t2).group(1)}; words: " + "; ".join(re.sub(" +", " ", x) for x in re.findall(r"main +((?:canonical|alt) .*)", T(c, "second.out", S))))
    for l in ("0.0", "0.5", "1.0"): q = T(c, "a4_calibrated.out", S).split(f"eaten {l} times")[1].split("lead of the law:")[1].split("\n")[0]; say(f"{c}, second program, red galaxies put right, blue lost {l} times as much: lead of the law{q}")
    q = T(c, "a4_combos.out", S).split("\n"); say(f"{c}, second program, as given: {re.sub(' +', ' ', q[1])} |{re.sub(' +', ' ', q[2])}")
open(os.path.join(HERE, "wfi2_a6.out"), "w").write("\n".join(OUT) + "\n")
