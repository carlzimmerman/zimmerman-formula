"""CAR1, after the fact: how much of the slope on gas share other traits take away, with the error of the difference (same redrawn discs or hosts). python3 -W ignore -B car1_pair.py
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from car1_lib import *; import car1 as R1; LG = []
def P(s=""): print(s, flush=True); LG.append(s)
for lab, s, n in (("widths", R1.Widths(), 60), ("comp", R1.Speeds(), 40)):
    gs = s.sd["gas"]; rg = np.random.default_rng(3); sets = [["colour"], ["size"], ["area"], ["size", "colour"], ["crowd"]]; J = [[0]] + [[0] + [CAND.index(a) for a in k] for k in sets]; f = lambda w=None: np.array([s.co(j, w)[0] / gs for j in J]); b = f(); O = []
    for _ in range(n): w = np.bincount(rg.integers(0, s.n, s.n), minlength=s.n).astype(float); O.append(f(w if lab == "widths" else w[s.i] + 1e-9))
    O = np.array(O); B = [O, np.stack([O[:, [0]] + d for d in (.02, -.02)]).mean(0)][0]
    for q, k in enumerate(sets, 1): t = 1 - b[q] / b[0]; e = np.std(1 - O[:, q] / O[:, 0]); sy = [1 - (b[q] + d) / (b[0] + d) - t for d in ((.02, -.02) if lab == "widths" else (0, 0))]; P("%-7s beside %-13s %+.3f, alone %+.3f: taken away %.0f per cent, chance %.0f, a shared calibration shift of 0.02 on the gas slope %+.0f / %+.0f" % (lab, ", ".join(k), b[q], b[0], 100 * t, 100 * e, 100 * sy[0], 100 * sy[1]))
P(END); open(os.path.join(HERE, "car1_pair.out"), "w").write("\n".join(LG) + "\n")
