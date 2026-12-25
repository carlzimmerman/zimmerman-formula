"""DSP1, after the word, no votes: how the spin slope at the last ring moves if the listed errors are wrong. Made-up skies only: the law alone, and a true turning charge.
python3 -W ignore -B dsp1_errors.py     Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.argv = [sys.argv[0], "no"]
import dsp1 as S, numpy as np
out = []
def P(s): print(s, flush=True); out.append(s)
D = S.get(); B = S.sub(D, S.sets(D)["ALL"]); B.pop("V"); ft = "canonical"; a0 = S.A0[ft]; U = S.usual(B, a0); SM, SG, SL = S.SM.copy(), S.SG.copy(), S.SL
P("seen: gas share alone -0.054, beside spin -0.086 +- 0.015, spin +0.094 +- 0.035 (canonical, 354 discs). Skies: gas share alone / beside spin / spin (spread of spin)")
for lab, a, g, d, l, lean in (("as listed", 1, 1, 1, 1, 0), ("star masses twice as wrong", 2, 1, 1, 1, 0), ("star masses three times as wrong", 3, 1, 1, 1, 0), ("gas masses twice as wrong", 1, 2, 1, 1, 0), ("distances half as wrong", 1, 1, .5, 1, 0), ("distances 1.5 times as wrong", 1, 1, 1.5, 1, 0), ("star masses twice, distances half", 2, 1, .5, 1, 0), ("gas layouts three times as wrong", 1, 1, 1, 3, 0)):
    S.SM, S.SG, S.SL = SM * a, SG * g, SL * l; Q = dict(B, eD=B["eD"] * d); o = []
    for t in ("LAW", "SPIN", "MOSTER"): rng = np.random.default_rng(8); c = np.array([S.read(S.fake(Q, t, rng, a0, ft, U), a0, ft)["edge"] for _ in range(25)]); o.append(f"{t} " + " / ".join(f"{v:+.3f}" for v in c.mean(0)) + f" ({c[:, 2].std():.3f})")
    P(f"  {lab:36s} " + ";  ".join(o))
P("DSP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HERE, "dsp1_errors.out"), "w").write("\n".join(out) + "\n")
