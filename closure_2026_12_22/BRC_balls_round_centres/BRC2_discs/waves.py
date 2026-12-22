"""BRC2, information: the shape of H and H2.   python3 -B waves.py -> waves.out
H is solved, not chosen, and it does not rise steadily: it swings. What a flattened H (never falling, as in the quick look's var2.py) does to a lone body is printed beside it. kappa = 1/2 FITTED."""
from balls import *
O = open(os.path.join(HERE, "waves.out"), "w")
def P(t): print(t, flush=True); print(t, file=O, flush=True)
for dx in (.02, .01):
    k = Kernel(xlaw, dx=dx); P(f"H's turning points (g_N/a0: H/a0), step {dx}: " + ", ".join(f"{k.y[a]:.3g}: {k.K[a]:.4f}" for a, _ in k.br[1:]) + " ; H/a0 at g_N/a0 .01, 1, 10, 100, 1e3, 1e4: " + ", ".join(f"{k.k(np.array(v)):.4f}" for v in (.01, 1, 10, 100, 1e3, 1e4)))
F_ = np.maximum.accumulate(k.K); t = F_ + k.push(F_)
P("flattened H, lone body, extra pull over a0 (wanted): " + "; ".join(f"g_N/a0 {v:g}: {t[i]:.3f} ({k.tgt[i]:.3f}), whole pull off by {100 * (t[i] - k.tgt[i]) / law(v):+.2f} per cent" for v in (1, 3, 10, 30, 100, 1000) for i in [int(np.argmin(abs(k.y - v)))]))
k2 = kernels()[1]; P("T2, lone body: pull left over where none is wanted, as a share of Newton's: " + "; ".join(f"g_N/a0 {v:g}: {np.interp(math.log(v), k2.x, k2.left) / v:.4f}" for v in (.03, .04, .0526, .07, .1, .3, 1, 10)))
