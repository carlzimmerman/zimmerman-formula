"""LWT1, after both programs were read: why do they disagree edge-on?  The second program's line builder throughout; only the levelling of masses and sizes by tilt and the slope reader are swapped.
python3 -B lwt1_cross.py real E|O|L canonical|alt        the real discs
python3 -B lwt1_cross.py sky SEED canonical|alt          a made-up sky of the second program (law exact; dust drift, signal cut and tilts in it): every number should be zero
Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math
sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.join(H, "second_program"), H]
import lwt1b_lib as B, lwt1b as M, lwt1b_after as A, lwt1_lib as L
import numpy as np
L10 = np.log10; FOOT = "LWT1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n"

def first(T, spread=True, bright=False):
    """the first program's levelling laid on the second program's table. spread: also match the spread of star masses; bright: fit it only on discs the signal cut passes at any width"""
    k = np.isfinite(T["msS"]) & (T["i"] >= 30) & (T["snr"] >= 15) & (T["eW"] < .1 * T["W"]); u = {a: b[k] for a, b in T.items() if isinstance(b, np.ndarray) and len(b) == len(k)}
    ms, g = u["msS"].copy(), u["mg"] - 9.8; b = np.digitize(u["i"], L.TB) - 1; use = (u["snr"] * np.sqrt(u["W"]) > 320) if bright else np.ones(len(ms), bool)
    def rob(P, y):
        w = np.ones(len(y))
        for _ in range(30): p = np.linalg.solve((P.T * w) @ P, (P.T * w) @ y); r = y - P @ p; s = 1.4826 * np.median(abs(r)); w = np.minimum(1, 1.5 * s / np.maximum(abs(r), 1e-9))
        return p, s
    P = np.stack([np.ones(len(g)), g, g * g], 1); F = [rob(P[use & (b == q)], ms[use & (b == q)]) for q in range(5)]; new = ms.copy()
    for q in (0, 2, 3, 4): j = b == q; new[j] = P[j] @ F[1][0] + (ms[j] - P[j] @ F[q][0]) * (F[1][1] / F[q][1] if spread else 1)
    u["ms"] = new; mb, x = B.tot(new, u["mg"]), B.share(new, u["mg"]); X = np.stack([np.ones(len(mb)), mb - 10.3, (mb - 10.3) ** 2, x, x * (mb - 10.3)], 1)
    for c in ("lre", "ln"): Q = [rob(X[use & (b == q)], u[c][use & (b == q)])[0] for q in range(5)]; u[c] = u[c] + np.einsum("ij,ij->i", X, Q[1] - np.array(Q)[b])
    u["n"] = 10 ** np.clip(u["ln"], L10(.5), L10(6)); u["sini"] = np.sin(np.radians(u["i"])); u["lw"] = L10(u["W"]); return u, [f[1] for f in F]

def ways(T):
    s = {}
    s["as listed"] = B.put(T, level=()); s["second program's"] = B.put(T); s["first program's"], sp = first(T); s["first's, spread not matched"] = first(T, spread=False)[0]; s["first's, bright discs only, spread not matched"] = first(T, spread=False, bright=True)[0]
    return s, sp

def go(T, g, a0, S, R):
    W, sp = ways(T); S("  spread of star masses at one hydrogen mass, by tilt 30-45, 45-60, 60-70, 70-80, 80-90: " + " ".join(f"{a:.3f}" for a in sp)); R["spread"] = sp
    for lab, Q in W.items():
        t = B.pick(Q, g); F = B.grid(t, a0=a0); v = {}
        for how in (1.5, "biweight"): v[f"crowd {how}"] = A.bayes(t, F, how); v[f"add {how}"] = A.layon(t, F, how, reps=2)
        R[lab] = dict(v, n=len(t["ms"])); S(f"  {lab:46s} n {len(t['ms'])}: Huber {v['crowd 1.5']:+.4f} (crowding) {v['add 1.5']:+.4f} (laying on); biweight {v['crowd biweight']:+.4f}, {v['add biweight']:+.4f}")

if __name__ == "__main__":
    what, g, ft = sys.argv[1:]; S, R = B.Out(), {}; T = B.table(); a0 = B.A0[ft]
    if what == "sky": T = M.sky(T, "law", a0, np.random.default_rng(int(g))); S(f"[made-up sky {g}, law exact, {ft}] edge-on, slope of width over the law's line, by levelling"); go(T, "E", a0, S, R)
    else: S(f"[{g} {ft}] real discs, slope of width over the law's line, by levelling"); go(T, g, a0, S, R)
    json.dump(R, open(os.path.join(H, f"lwt1_cross_{what}_{g}_{ft}.json"), "w"), indent=1, default=float); open(os.path.join(H, f"lwt1_cross_{what}_{g}_{ft}.out"), "w").write("\n".join(S.L) + "\n" + FOOT)
