"""DSP1, after both programs, no votes: the second program found that the 231 discs with a star image and the 123 without one do not lean alike. The same split here, with skies of its own.
python3 -W ignore -B dsp1_images.py canonical|alt     Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); ft = sys.argv[1]; sys.argv = [sys.argv[0], "no"]
import dsp1 as S, numpy as np
out = []
def P(s): print(s, flush=True); out.append(s)
D = S.get(); K = S.sets(D)["ALL"]; im = np.isfinite(D["Rdi"]); a0 = S.A0[ft]; new = D["new"] == 1; s0 = D["src"] == 0
ROW = {"with a star image, 231": K & im, "  of them SPARC": K & im & s0, "  of them Apertif and WALLABY": K & im & ~s0, "without one, 123": K & ~im, "  of them old (SPARC)": K & ~im & ~new, "  of them new": K & ~im & new}
B = S.sub(D, K); B.pop("V"); U = S.usual(B, a0); al = {q: k[K] for q, k in ROW.items()}; sky = {}
for t in ("LAW", "GAS", "SPIN", "MOSTER"):
    rng = np.random.default_rng(12)
    for _ in range(40): F = S.fake(B, t, rng, a0, ft, U); [sky.setdefault((t, q), []).append(S.read(S.sub(F, al[q]), a0, ft)["edge"]) for q in ROW]; [sky.setdefault((t, "gap"), []).append(sky[(t, "with a star image, 231")][-1][2] - sky[(t, "without one, 123")][-1][2])]
P(f"== {ft}: last ring, listed star sizes: gas share alone / gas share beside spin / spin; skies: spin slope if the law, a loss by gas share, a turning charge, Moster halos is true (spread)"); C = {}
for q, k in ROW.items():
    G = S.sub(D, k); o, T = S.read(G, a0, ft, True); e = S.boot(T, G, "edge"); C[q] = (o["edge"][2], e[2]); P(f"  {q:32s} n {k.sum():3d}: " + " / ".join(f"{a:+.3f} +- {b:.3f}" for a, b in zip(o["edge"], e)) + "   skies: " + ", ".join(f"{t} {np.mean(sky[(t, q)], 0)[2]:+.3f} ({np.std(sky[(t, q)], 0)[2]:.3f})" for t in ("LAW", "GAS", "SPIN", "MOSTER")) + f"; gas beside spin GAS {np.mean(sky[('GAS', q)], 0)[1]:+.3f}, SPIN {np.mean(sky[('SPIN', q)], 0)[1]:+.3f}")
a, b = C["with a star image, 231"], C["without one, 123"]; P(f"  with less without: {a[0] - b[0]:+.3f} +- {np.hypot(a[1], b[1]):.3f}; skies: " + ", ".join(f"{t} {np.mean(sky[(t, 'gap')]):+.3f} ({np.std(sky[(t, 'gap')]):.3f})" for t in ("LAW", "GAS", "SPIN", "MOSTER")))
P("DSP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HERE, f"dsp1_images_{ft}.out"), "w").write("\n".join(out) + "\n")
