"""BREAKER: copy of BEAT/beat_pairs.py plus the control it lacks. wave1.8 is the claim (every row RULED OUT: exit 0). CONTROL: the two halos really run through 20 turns in the fall; the program must then NOT rule them out: exit 1."""
"""CKP1 BEAT, step 3: WGH1's lone pairs with a swinging push. WGH1's draws, rows and score, MGP1's replay; only the push's factor is new. mu_K = 0.
python3 -B beat_pairs.py <row>; rows: see ROW. Each voting row of WGH1; weakest row, the milder of published draw and mean of the others."""
import os, sys, math; sys.dont_write_bytecode = True
ROWN = sys.argv[1]; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(os.path.dirname(HERE)); REPO = os.path.dirname(UP); os.chdir(REPO)
os.environ["MGP1_SCRATCH"] = os.path.join(REPO, "_external_data", "ktp1", "sc"); os.environ["WGH1_TREE"] = os.path.join(REPO, "_external_data", "kwh1", "tree", "closure_2026_12_22", "MGP1_many_galaxy_pairs"); sys.path.insert(0, os.path.join(UP, "WGH1_weighed_pairs"))
import numpy as np, wgh1_score as WS, mgp1_lib as ML
from mgp1_lib import menc, m6, G, GYR, A0, FT
AL, ER = .876, .127; T8 = WS.T8; Q0 = .7 / (600. * 100.)          # Q0: phase per (km/s kpc): 0.7 rad over 100 kpc at 600 km/s
ROW = {"none": None, "CONTROL": ("turns", 20.), "full": ("share", 1.), "half": ("share", .5), "quarter": ("share", .25), "wave3": ("wave", 3.), "wave9": ("wave", 9.), "wave20": ("wave", 20.), "random": ("random", 0), "frame": ("frame", Q0), "frame3": ("frame", Q0 / 3)}
kind = ROW[ROWN] if ROWN in ROW else ("wave", float(ROWN[4:]))          # wave4, wave5 ... were added after wave9 was seen
CLOCK = [0.]
def factor(n):
    if kind is None: return lambda r, d: np.zeros(n)
    k, x = kind; rng = np.random.default_rng(77)
    if k == "turns": return lambda r, d: np.full(n, np.cos(2 * np.pi * x * CLOCK[0]))
    if k == "share": return lambda r, d: np.full(n, x)
    if k == "wave": return lambda r, d: np.cos(x * d / 1e3) + x * d / 1e3 * np.sin(x * d / 1e3)
    if k == "random": c = np.cos(rng.uniform(0, 2 * np.pi, n)); return lambda r, d: c
    b = ML.simbase(); s = b["V"][b["cen"] & (b["lm"] > 10.6)].std(); V = rng.normal(0, s, (n, 3)); print(f"  speed of large central galaxies in the simulated box: {s:.0f} km/s per direction; above 600 km/s in all: {(np.sqrt((b['V'][b['cen'] & (b['lm'] > 10.6)]**2).sum(1)) > 600).mean():.2f}") if k == "frame" and not os.environ.get("Q") else None
    return lambda r, d: np.cos(x * (V * r).sum(1))
def run(T, t, foot, ton=0., held=None, dt=.004, eps=5.):
    b1, b2 = 1.3 * 10 ** T["l1"], 1.3 * 10 ** T["l2"]; h1, h2 = m6(b1, foot), m6(b2, foot); r, v = T["r"].copy(), T["v"].copy(); CLOCK[0] = 0.; n = int(round(t / dt)); h = t / n * GYR; F = factor(len(b1))
    def acc(r, on):
        d = np.sqrt((r * r).sum(1)); m1, m2 = np.maximum(menc(T["M1"], T["Rv1"], d), b1), np.maximum(menc(T["M2"], T["Rv2"], d), b2); p = m1 + m2
        if on:
            Q1, Q2 = m1 - b1, m2 - b2
            if held is None: q1, q2 = np.minimum(h1, d * np.sqrt(A0[foot] / (G * np.maximum(Q2, 1e6)))), np.minimum(h2, d * np.sqrt(A0[foot] / (G * np.maximum(Q1, 1e6))))
            else: q1 = q2 = np.full(len(d), float(held))
            p = p - F(r, d) * (Q1 * q2 / (1 + q2) + Q2 * q1 / (1 + q1))
        return r * (-G * p / (d * d + eps * eps) / d + ML.OL * ML.H0 ** 2)[:, None]
    on = lambda i: i * t / n >= ton - 1e-9; a = acc(r, on(0))
    for i in range(n): v += .5 * h * a; r += h * v; CLOCK[0] = (i + 1) / n; a = acc(r, on(i + 1)); v += .5 * h * a
    return dict(T, r=r, v=v)
def wid(q): return np.log(np.array([ML.widths(ML.project(q, seed=5 if k == 0 else 4 + k))[0][0] for k in WS.SD]))
L = []; OUT = []
def P(s): print(s, flush=True); L.append(s)
z = np.load(os.path.join(REPO, "_external_data", "wgh1", "score.npz")); D, p0 = z["D"], np.log(z["p"]); a, s = .5 * math.log(AL), .5 * ER / AL; T0 = ML.truepairs(); DR, FR = list(WS.DR), list(WS.FR)
os.environ["Q"] = ""; back = ML.run(T0, T8, dt=.004, back=True)
for i, f in enumerate(FT):
    lp = []
    for nm in FR: o = dict(WS.FR[nm]); T = back if o.pop("back", False) else T0; lp.append(wid(run(T, T8, f, **o)) - p0[i, FR.index(nm), 0])
    os.environ["Q"] = "1"
    v = np.array([[WS.score(D[r, k, 0], D[r, k, 1], lp[0][k], a, s) for r in range(len(DR))] + [WS.score(D[0, k, 0], D[0, k, 1], lp[r][k], a, s) for r in range(1, len(FR))] for k in WS.SD]); w = v.min(1); S = min(w[0], w[1:].mean())
    OUT.append(S >= 5); P(f"{ROWN:8s} {f:9s}: speeds over no push " + " ".join(f"{x:.3f}" for x in np.exp(lp[0].mean(0))) + f"; main {v[0,0]:.2f}; weakest row {w[0]:.2f} (published draw), {w[1:].mean():.2f} (others) -> {S:.2f} " + ("RULED OUT" if S >= 5 else "STRAINED" if S >= 3 else "ALLOWED"))
open(f"{HERE}/beat_pairs_{ROWN}.out", "w").write("\n".join(L) + "\n")
sys.exit(0 if all(OUT) else 1)
