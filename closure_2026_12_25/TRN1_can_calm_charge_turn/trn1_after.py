"""TRN1, after the word, no vote: the lost speed in one line, held against the runs; and the spin a halo would need.
At one ordinary pull, a turning b takes d ln V = -b^2 / (2 E (2 + E)), E = pull / a0 (small b). python3 -B trn1_after.py -> trn1_after.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import json, os; import numpy as np, sympy as sp
H = os.path.dirname(os.path.abspath(__file__)); J = json.load(open(H + "/trn1_spin.json")); OUT = []; KPC = 3.0857e19
def say(s): print(s, flush=True); OUT.append(s)
E, b2, d = sp.symbols("E b2 d", positive=True); x = E * (1 + d) * (1 - b2); e = E * (1 + d) - x / (1 + x) - E ** 2 / (1 + E); s = -sp.diff(e, b2).subs({b2: 0, d: 0}) / sp.diff(e, d).subs({b2: 0, d: 0}); say("d ln g / d b^2 at one ordinary pull = %s, so d ln V is half of it" % sp.factor(sp.simplify(s)))
import trn1_runs as R
for M in R.MB:
    L = R.disc(M)[3]
    for f, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
        q = J["%g" % M][f]; import re; t = open(R.E + "/runs/m%g_%s_0.out" % (M, f)).read(); r, V = np.array([(float(a), float(b)) for a, b in re.findall(r"TURN R=([\d.]+) V=([\d.]+)", t)]).T; g = (np.interp(L, r, V) * 1e3) ** 2 / (L * KPC) / a0
        say("%g Msun %-9s pull at the last ring %.3f a0: lost speed, one line / run, dex: %s;  spin parameter for b = 0.17 and 0.30: %.3f, %.3f" % (M, f, g, ", ".join("%.4f / %.4f" % (-.4343 * b * b / (2 * g * (2 + g)), l) for b, l in zip(q["b"][1:], q["loss"][1:])), *np.interp([.17, .30], q["b"], q["lam"])))
open(H + "/trn1_after.out", "w").write("\n".join(OUT) + "\nTRN1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled\n")
