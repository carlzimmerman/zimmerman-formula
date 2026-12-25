"""DSP1, after the word, no votes: (1) spin split into the stars' size and the gas's extent, (2) which halves carry the spin slope, (3) can a noisy spin hide a true slope, (4) single discs, (5) spin the charge would need.
python3 -W ignore -B dsp1_after.py     Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.argv = [sys.argv[0], "no"]
import dsp1 as S, numpy as np
L10 = np.log10; out = []
def P(s): print(s, flush=True); out.append(s)
D = S.get(); K = S.sets(D)
def slopes(y, C, src, m, n=300):
    X = np.c_[S.design(m, C[0], C[0], src, False)[:, :-1], np.stack(C, 1)]; k = np.isfinite(y) & (abs(y) < .6); X, y = X[k], y[k]; q = len(C); c = S.robust(X, y)[0][-q:]; rng = np.random.default_rng(4); e = np.std([S.robust(X, y, np.bincount(rng.integers(0, len(y), len(y)), minlength=len(y)).astype(float))[0][-q:] for _ in range(n)], 0); return ", ".join(f"{a:+.3f} +- {b:.3f}" for a, b in zip(c, e))
for ft, a0 in S.A0.items():
    P(f"== {ft}, miss at the last ring")
    for q in ("ALL", "SPARC", "Apertif and WALLABY", "NEW"):
        G = S.sub(D, K[q]); o, T = S.read(G, a0, ft, True); m, x, s, E = T["m"], T["x"], T["s"], T["E"]; _, js, jg = S.spin(G, a0); rg = (G["gw"] * G["ga"]).sum(1) * G["last"]
        P(f"  {q:20s} gas share, stars' size, gas extent: {slopes(E, [x, L10(G['Rd']), L10(rg)], G['src'], m)}"); P(f"  {'':20s} gas share, last ring's distance:    {slopes(E, [x, L10(G['last'])], G['src'], m)};   gas share, spin, last ring's distance: {slopes(E, [x, s, L10(G['last'])], G['src'], m)}")
    G = S.sub(D, K["ALL"]); o, T = S.read(G, a0, ft, True); m, x, s, E = T["m"], T["x"], T["s"], T["E"]; r = S.robust(S.design(m, x, s, G["src"], False), s)[1]
    P("  halves of the discs: " + "; ".join(f"{lab} {slopes(E[k], [x[k], s[k]], G['src'][k], m[k], 150)}" for lab, k in (("gas-poor", x < np.median(x)), ("gas-rich", x >= np.median(x)), ("below 10^10", m < 10), ("above 10^10", m >= 10))))
    k = (abs(r) < np.percentile(abs(r), 95)); P(f"  without the 5 per cent oddest spins: {slopes(E[k], [x[k], s[k]], G['src'][k], m[k])}"); hi, lo = r > np.percentile(r, 67), r < np.percentile(r, 33); X = S.design(m, x, s, G["src"], False); y = S.robust(X, E)[1]; P(f"  middle miss beside mass and gas share, low-spin third {np.median(y[lo]):+.3f}, high-spin third {np.median(y[hi]):+.3f}; the front-runner asks for the high-spin third to be about 0.04 lower")
    B = S.sub(D, K["ALL"]); B.pop("V"); U = S.usual(B, a0); rng = np.random.default_rng(6)
    for sz in (1., 2., 3.): c = [S.read(S.fake(B, "SPIN", rng, a0, ft, U, sz), a0, ft)["edge"][2] for _ in range(25)]; P(f"  a true turning charge seen with star sizes {sz * .08:.2f} dex wrong in the fresh discs: spin slope {np.mean(c):+.3f} +- {np.std(c):.3f}")
P("DSP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HERE, "dsp1_after.out"), "w").write("\n".join(out) + "\n")
