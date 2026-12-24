"""Size of the front-runner, no vote: calm charge that turns slowly. Calm charge at rest pulls with g_c = a0 g/(a0 + g) (THE_WHOLE_THEORY, step 3). If it turns at a part b of the circular speed, the push only has to
balance h = g (1 - b^2), so g_c = a0 h/(a0 + h). How large must b be, and how must it change with gas share, to make the discs' edge trend; what then happens inside and at 100 kpc?
python3 -W ignore -B front_runner.py -> front_runner.out   Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), "closure_2026_12_22", "GSH1_gas_share_of_equal_discs")); import numpy as np, gsh1 as A
from scipy.optimize import brentq
P_ = A.P; L10 = np.log10; OUT = []; os.chdir(HERE); G = []
def P(s=""): print(s, flush=True); OUT.append(s)
for n, m in P_.meta().items():
    fn = os.path.join(P_.DATA, "sparc_data", n + "_rotmod.dat")
    if not os.path.exists(fn) or m["Q"] > 2 or m["inc"] < 30: continue
    d = np.loadtxt(fn, ndmin=2); d = d[(d[:, 0] > 0) & (d[:, 1] > 0)]; b = .5 * d[:, 4] * abs(d[:, 4]) + .7 * d[:, 5] * abs(d[:, 5]) + d[:, 3] * abs(d[:, 3]); i = (d[:, 0] >= m["Rd"]) & (d[:, 0] <= .5 * d[-1, 0])
    Ms, Mg = .5 * m["L"], 1.33 * m["MHI"]
    if Ms + Mg > 1e9 and i.any() and b[-1] > 0 and (b[i] > 0).all(): G.append(dict(r=d[:, 0], v=d[:, 1], b=b, i=i, mb=L10(Ms + Mg), xr=L10(Mg / Ms), Rd=m["Rd"]))
mb = np.array([g["mb"] for g in G]); x = np.array([g["xr"] for g in G]) - A.mid(np.clip(mb, 8.5, 11.5)); re = np.array([g["r"][-1] for g in G]); be = np.array([g["b"][-1] for g in G]); ri = np.array([np.median(g["r"][g["i"]]) for g in G]); bi = np.array([np.interp(a, g["r"], g["b"]) for a, g in zip(ri, G)]); rf = np.full(len(G), 100.); bf = P_.G * 10 ** mb / rf
def speed(b, r, B, a0):
    """log speed with charge turning at sqrt(B) of the circular speed: g - a0 h/(a0 + h) = gN, h = g (1 - B)"""
    gN = b / r; q = 1 - np.clip(B, 0, .9); u = q; bb = a0 - a0 * q - gN * q; g = (-bb + np.sqrt(bb * bb + 4 * q * a0 * gN)) / (2 * q); return .5 * L10(g * r)
sl = lambda y: A.beta(y, x, mb, None, .5, 5); obs = L10([g["v"][-1] for g in G]); lo, hi = x < np.percentile(x, 33), x > np.percentile(x, 67)
P("%d SPARC discs above 10^9; b = turning speed of the calm charge over the circular speed, at the last ring; b^2 grows in step with gas share from 0 at the gas-poorest twentieth" % len(G)); P("%-9s %-24s | %-22s | %-24s | %-20s | %s" % ("footing", "b with radius", "b at edge: poor, rich", "slope edge, edge - inside", "slope at 100 kpc", "all speeds at edge, 100 kpc against no turning"))
for ft, a0 in P_.A0.items():
    y = obs - speed(be, re, 0, a0); T = sl(y); P(f"{ft:9s} seen: edge {T:+.3f}, wanted at the other places: edge less inside about -0.071, inside 0, companions -0.059 +- 0.017")
    for lab, p in (("as r (solid turning)", 1), ("the same everywhere", 0), ("as r^-1/2", -.5), ("as 1/r (one spin, no curl)", -1)):
        X = np.clip(x - np.percentile(x, 5), 0, None); f = lambda k, b, r: speed(b, r, k * X * (r / re) ** (2 * p), a0) - speed(b, r, 0, a0)
        k = brentq(lambda k: sl(f(k, be, re)) - T, 0, 1.2); E, I, F = f(k, be, re), f(k, bi, ri), f(k, bf, rf); b = np.sqrt(k * X); P("%-9s %-26s | %.2f  %.2f             | %+.3f  %+.3f           | %+.3f              | %+.3f  %+.3f" % ("", lab, np.median(b[lo]), np.median(b[hi]), sl(E), sl(E - I), sl(F), np.median(E), np.median(F)))
g = x * 0; lr = L10([q["Rd"] for q in G]); 
def two(y): j = np.floor((mb - 9) / .5).astype(int); M = np.c_[x, lr, np.eye(j.max() + 1)[j], mb]; return np.linalg.lstsq(M, y, rcond=None)[0][:2]
rng = np.random.default_rng(1)
for ft, a0 in P_.A0.items():
    for lab, y in (("edge", obs - speed(be, re, 0, a0)), ("edge less inside", obs - speed(be, re, 0, a0) - L10([np.interp(a, q["r"], q["v"]) for a, q in zip(ri, G)]) + speed(bi, ri, 0, a0))):
        c = two(y); K = []
        for _ in range(300):
            i = rng.integers(0, len(y), len(y)); j = np.floor((mb[i] - 9) / .5).astype(int); M = np.c_[x[i], lr[i], np.eye(j.max() + 1)[j], mb[i]]; K.append(np.linalg.lstsq(M, y[i], rcond=None)[0][:2])
        e = np.std(K, 0); P(f"{ft:9s} miss at {lab:16s}: beside each other, gas share {c[0]:+.3f} +- {e[0]:.3f}, disc length {c[1]:+.3f} +- {e[1]:.3f} (more spin = longer disc, so a turning charge wants this below 0)")
P("Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open("front_runner.out", "w").write("\n".join(OUT) + "\n")
