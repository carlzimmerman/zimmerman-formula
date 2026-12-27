"""LCC17: the wave AS IT STANDS IN THE PROOF, by numbers. Made after the proof. python3 -I lcc17_lean_wave.py [MUTATE]
The number checks before the proof (lcc17_known.py) summed the swings from 1 to 2 with weights (q - 1)(2 - q), which vanish at both ends. In the proof all swings weigh the same (LCC17_Alg's `sw` is the plain sum over q from 1 to 2). So the height, the store and the fading of the proved wave are other numbers, given here.
The galaxy and one swing are taken from the text of lcc17_known.py (its classes Ball and Swing; the same six sums as LCC17_Six's `dd`); the sum over the swings, the store and the lines are made here. MUTATE: the swings are weighed as before the proof; lines must fail.
Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled."""
import sys
from pathlib import Path
import numpy as np
MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
src = (Path(__file__).resolve().parent / "lcc17_known.py").read_text()
np.seterr(all="ignore"); a = src.index("# ---------- the galaxy of LCC16"); z = src.index("b = Ball(grid(4000, 60.))")
env = {"np": np, "MUT": False}; exec(src[a:z], env); Ball, Swing, grid = env["Ball"], env["Swing"], env["grid"]
good = bad = 0
def line(name, ok, text):
    global good, bad
    good += bool(ok); bad += not ok; print(("pass  " if ok else "FAIL  ") + name + ": " + text, flush=True)
NQ = 200; hs = (np.arange(NQ) + .5) / NQ + 1; wt = (hs - 1) * (2 - hs) / NQ if MUT else np.ones(NQ) / NQ
b = Ball(grid(1500, 90.)); al = [Swing(b, q, 8) for q in hs]; r, u = b.r, b.u
H = {k: np.array([getattr(s, k) for s in al]) for k in ("ta", "al", "X", "Y")}; H["be"] = np.array([s.F[2] for s in al]); H["xi0"], H["xi1"] = (np.array([s.xi[j] for s in al]) for j in (0, 1))
co = lambda k, t: (wt * np.cos(hs * t)) @ H[k]; si = lambda k, t: (-wt * hs * np.sin(hs * t)) @ H[k]
at = lambda F, x: float(np.interp(x, r, F))
# what the Lean text proves of this wave, met by the numbers
near5 = (r >= 1.656) & (r <= 1.677); lo = min(s.ta[near5].min() for s in al)
line("each swing at r = 1.656 to 1.677 is at least 4/1000 (LCC17_Low, ta_low)", lo >= .004, f"the least is {lo:.3f}")
w0 = co("ta", 0.); line("their sum there is at least 4/1000", w0[near5].min() >= .004, f"the least is {w0[near5].min():.3f}")
def store(t):
    r4 = u**2; X, Y, T, A = si("X", t), si("Y", t), co("ta", t), co("al", t); chi = T - A - r * np.gradient(A, r); mt = r4 * b.mt; ma = r4 * (4 * b.mt + u * b.de); w = [r**6 * M for M in b.M]
    mot = b.q * r4 * (X**2 + Y**2 / 4); st = sum(w[j] * b.f**5 / b.n * (si(f"xi{j}", t) + si("be", t))**2 for j in (0, 1)); hold = b.e * u * chi**2 + ma * A**2 + mt * T**2 + sum(w[j] * b.Kp[j] * co(f"xi{j}", t)**2 for j in (0, 1))
    I = lambda F: float(((F[1:] + F[:-1]) / 2 * np.diff(r)).sum()) * 16 * np.pi / 15 / 4                       # 16 pi G = 4 here
    return I(mot + st + hold), I(st), I((mot + st + abs(hold)) * (r <= 4))
ts = (0., 4., 9., 17., 30.); Es = [store(t) for t in ts]; tot = [e[0] for e in Es]
line("the store is the same at all times", max(tot) / min(tot) - 1 < 1e-2, "at t = 0, 4, 9, 17, 30: " + ", ".join(f"{x:.4f}" for x in tot))
line("and at least 5/10^14 (LCC17_Store, E_low)", min(tot) >= 5e-14, f"it is {tot[0]:.2f}, so the proved bound is a very weak one")
line("the share within r = 4 goes to zero", Es[-1][2] < 1e-2 * tot[0], ", ".join(f"{e[2] / e[0]:.1e}" for e in Es))
line("matter's motion against the slices holds at most a millionth", max(e[1] for e in Es) < 1e-6 * tot[0], f"at most {max(e[1] for e in Es) / tot[0]:.0e} of the store")
m = (r > .3) & (r <= 4); T = [2, 4, 8, 16, 32]; hh = [max(abs(co("ta", t + d))[m].max() for d in np.linspace(0, 3, 13)) for t in T]
line("within r = 4 it fades no slower than one over the time", all(h * t < 2.5 * hh[0] * T[0] for h, t in zip(hh, T)) and hh[-1] < .1 * w0[m].max(), "greatest height in the three units of time from t = 2, 4, 8, 16, 32, against that at t = 0: " + ", ".join(f"{h / w0[m].max():.2f}" for h in hh))
line("with all swings alike the height times the time does not go to zero (it would with weights that vanish at the ends)", hh[-1] * T[-1] > .3 * hh[1] * T[1], f"{hh[1] * T[1] / w0[m].max():.2f} at 4, {hh[-1] * T[-1] / w0[m].max():.2f} at 32")
dr = max(abs(co("be", t))[m].max() for t in ts) / w0[m].max(); mv = [max(abs(co(f"xi{j}", t) + co("be", t))[m].max() for t in ts) / w0[m].max() for j in (0, 1)]
print(f"      the drift against the shape: {dr:.0e}; ta in the shell at t = 0 from {w0[(r > 1) & (r < 2)].min():.3f} to {w0[(r > 1) & (r < 2)].max():.3f}")
print(f"{good} pass, {bad} fail" + ("   (weighed as before the proof, on purpose)" if MUT else ""))
