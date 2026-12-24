"""HTG1, after the word, no vote: (1) what the theory's own program makes of the power worked out by hand; (2) the brake: gas that hands over the needed power by friction loses its rotation. python3 -B htg1_after.py
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os; import numpy as np; from htg1 import *
J = [json.loads(x) for x in open(os.path.join(HERE, "htg1_run.jsonl"))]; D = {(z["foot"], z["M"], z["fac"], z["seed"]): z for z in J}; W = json.load(open(os.path.join(HERE, "htg1.json"))); resp = {}
print("(1) the theory's own program, pull at the last ring against the same run without heating (mean of the band 0.8 to 1.25 R)")
for (f, M, x, s), z in sorted(D.items()):
    if x > 0 and (f, M, 0., s) in D:
        o = D[(f, M, 0., s)]; d = Disc(M, f); k = np.abs(np.log10(d.r / d.R)) < .1; w = np.average(d.bell()[k], weights=1 / d.r[k]); a = z["ring"] - o["ring"]; resp.setdefault((f, M, x), []).append(a / (-.12 * w))
        print("  %-9s %.0e, heating x %.3g, seed %d: %+.3f dex in pull = %+.3f in speed; by hand x that factor %+.3f in pull; charge inside 100 kpc %+.1f per cent, inside 300 %+.1f" % (f, M, x, s, a, a / 2, -.12 * w * x, 100 * (z["far"][1] / o["far"][1] - 1), 100 * (z["far"][2] / o["far"][2] - 1)))
[print("  %s %.0e x %.3g: the program gives %.2f of the hand's effect of full power%s" % (*k, np.mean(v), "" if len(v) < 2 else ", seeds %s" % " ".join("%.2f" % q for q in v))) for k, v in resp.items()]
print("(2) the brake: time in which the gas of one unit of x (all of it, and that beyond R/2 alone) would lose its rotation if friction paid the needed power")
for f in A0:
    for M in (1e9, 1e10, 1e11):
        d = Disc(M, f); dg = (share(M, .5) - share(M, -.5)) * M; v = d.at(d.v); n = d.need(d.bell()); t = lambda m: m * v * v * PW / n / MYR; out = 1 - d.at(d.gas, d.R / 2) / d.gas[-1]
        print("  %-9s %.0e: %.0f Myr, %.0f Myr; one turn at R takes %.0f Myr; infall at twice the star formation refills it in 2500 Myr" % (f, M, t(dg), t(dg * out), 2 * np.pi * d.R / v / MYR))
print(END)
