#!/usr/bin/env python3
"""ENV2 second program, step 4: controls 1 to 6 and the power. No real split is read: every split here is drawn by lot.
   s4_controls.py        -> s4_controls.out        ENV2_MUTATE=1 s4_controls.py -> s4_controls_MUTATE.out, must fail control 4 and exit 1"""
from est2 import *
MUT = os.environ.get("ENV2_MUTATE") == "1"; OUT = []; bad = []
def P(x=""): print(x, flush=True); OUT.append(str(x))
def ctl(n, ok, t): P(f"[{'PASS' if ok else 'FAIL'}] control {n}: {t}"); bad.append(n) if not ok else None
B21 = os.path.join(D, "brouwer2021_rar"); A_ = np.array([np.loadtxt(os.path.join(B21, f"Fig-3_Lensing-rotation-curves_Massbin-{i}.txt")) for i in (1, 2, 3, 4)]); pub = A_[:, :, 1] / A_[:, :, 4]; ep = A_[:, :, 3] / A_[:, :, 4]
d, x, e, n = v8(); T = template(); g = RC >= 0.08; z = np.load(os.path.join(N30, "cache", "sum_V8_0of1.npz")); o = z["out"][:, :, list(z["var"]).index("mix")].sum(1); d30 = o[:, 0] / o[:, 2] * (3.0857e16) ** 2 / 1.989e30
P(f"whole list V8, photometric distances: lenses {n.astype(int).tolist()}"); L0, S0 = np.array([1.014, 1.027, 1.045, 1.009]), np.array([.043, .031, .027, .021]); w = 1 / e[:, g] ** 2; L = (w * pub[:, g] * d[:, g]).sum(1) / (w * d[:, g] ** 2).sum(1); r30 = (w * d30[:, g] * d[:, g]).sum(1) / (w * d[:, g] ** 2).sum(1)
ctl(1, (abs(L - L0) < 2 * S0).all(), "levels published / own " + " ".join(f"{v:.3f}" for v in L) + " (NWT30 1.014 1.027 1.045 1.009, errors .043 .031 .027 .021); NWT30's own stack / own " + " ".join(f"{v:.4f}" for v in r30))
S, Rn = per("spec"), per("rand", 4); inj = per("specinj") - S; b = np.where(c["V8"][row] == 1, bins(c["lm"][row]), -1); sel = b >= 0; zs, ls = c["zs"][row], c["ls"][row]
h = inj[sel].sum(0); P("planted 40/R (pairs) over the ring mean of 40/R: " + " ".join(f"{v:.3f}" for v in h[:, 0] / S[sel].sum(0)[:, 2] / (40 * 2 / (ED[1:] + ED[:-1]))))
cell = cells(b, ls, zs, sel); full = Split(S, Rn, b, cell, sel, T); full.run()
def rng_mean(num, den, var, comp):
    """inverse-variance mean per range over rings and mass bins, with patch errors"""
    G = np.maximum(b, 0) * NP + pt; o = np.zeros((4 * NP, 15, 2)); np.add.at(o, G[sel], np.stack([num[sel][:, :, comp], den[sel][:, :, 2]], -1)); o = o.reshape(4, NP, 15, 2); sg = np.array([np.sqrt(var[sel & (b == k)][:, :, 3].sum(0)) for k in range(4)]) / o[..., 1].sum(1); f = lambda m: (lambda q: q[..., 0] / q[..., 1])(np.einsum("p,bprk->brk", m, o)); v = f(np.ones(NP)); bs = np.array([f(m) for m in BOOT]); out = []
    for k, i in RI.items(): W = 1 / sg[:, i] ** 2; W /= W.sum(); out.append(((W * v[:, i]).sum(), (W * bs[:, :, i]).sum((1, 2)).std(), 1 / np.sqrt((1 / sg[:, i] ** 2).sum()), (W * T[:, i]).sum()))
    return out
rr = rng_mean(Rn, Rn, Rn, 0); ctl(2, all(abs(v) < 2 * s for v, s, _, _ in rr), "random points, Msun/pc^2, patch error (counted error; lens signal): " + "; ".join(f"{k} {v:+.3f}+-{s:.3f} ({q:.3f}; {t:.2f})" for k, (v, s, q, t) in zip(RNG, rr)))
rx = rng_mean(S, S, S, 1); rx2 = rng_mean(Rn, Rn, Rn, 1); ctl(5, all(abs(v) < 2 * s for v, s, _, _ in rx), "cross shear of the lenses: " + "; ".join(f"{k} {v:+.3f}+-{s:.3f}" for k, (v, s, _, _) in zip(RNG, rx)) + "; of the random points " + "; ".join(f"{v:+.3f}+-{s:.3f}" for v, s, _, _ in rx2))
P(f"lenses with a real redshift {sel.sum():,}, per bin {np.bincount(b[sel]).tolist()}; their level against the whole list, random points off: " + "; ".join(f"{k} {v[2]:.3f}+-{v[3]:.3f}" for k, v in full.run().items()))
M = [np.load(os.path.join(C, f"mock_{a}.npz")) for a in (0, 1, 2)]; nb = np.mean([m["comp"] - m["none"] for m in M], 0); sh = np.mean([m["seen"] for m in M], 0); P("simulated share of lenses with company seen, per bin " + " ".join(f"{v:.3f}" for v in sh)); P("simulated extra pull of the company, Msun/pc^2, by bin:"); [P("   " + " ".join(f"{v:6.2f}" for v in q)) for q in nb]
P("template (smooth own stack of V8):"); [P("   " + " ".join(f"{v:6.2f}" for v in q)) for q in T]
def lot(rng, f): u = rng.random(len(b)); return sel & (u < np.asarray(f)[np.maximum(b, 0)])
P("\ncontrol 3 and power: splits by lot, share with company as given")
for nm, f in (("0.15", [.15] * 4), ("0.30", [.30] * 4), ("0.50", [.5] * 4), ("0.70", [.7] * 4), ("0.85", [.85] * 4), ("as simulated", sh)):
    q = np.array([[v[:2] for v in Split(S, Rn, b, cell, sel & ~lot(np.random.default_rng(k), f), T).run().values()] for k in range(100 if nm == "as simulated" else 12)]); t = (q[:, :, 0] - 1) / q[:, :, 1]; txt = f"share {nm}: error of R " + "; ".join(f"{k} {q[:, i, 1].mean():.3f} (scatter {q[:, i, 0].std(ddof=1):.3f})" for i, k in enumerate(RNG))
    P("  " + txt)
    if nm == "as simulated": ok = (abs(t) < 2).sum(0); ctl(3, (ok >= 90).all(), "R = 1 within 2 errors in " + ", ".join(map(str, ok)) + " of 100; mean R " + " ".join(f"{v:.3f}" for v in q[:, :, 0].mean(0)))
rec = []; exp = []
for k in range(100):
    L = lot(np.random.default_rng(5000 + k), sh); X = S.copy(); X[L, :, 0] += nb[b[L]] * S[L][:, :, 2]; Z = np.zeros_like(X); Z[..., 2:] = S[..., 2:]; Z[L, :, 0] = X[L, :, 0] - S[L, :, 0]
    lab = L.copy()
    if MUT: i = np.where(sel)[0]; lab[i] = L[i][np.random.default_rng(k).permutation(len(i))]
    v, y = Split(X, Rn, b, cell, sel & ~lab, T).run(boot=False), Split(Z, Rn, b, cell, sel & ~L, T, rand=False).run(boot=False); rec.append([v[q][2] - v[q][4] for q in RNG]); exp.append([y[q][2] - y[q][4] for q in RNG]); lastR = v
rec, exp = np.array(rec), np.array(exp); am = rec.mean(0) / exp.mean(0); se = rec.std(0) / exp.mean(0); lv = [full.run(boot=False)[k][2] for k in RNG]
ctl(4, bool((abs(am[1:] - 1) < 0.2).all()), "planted pull of the company found back, share of what was planted, mean of 100 lots (scatter of one lot): " + "; ".join(f"{k} {a:.3f} ({s:.2f})" for k, a, s in zip(RNG, am, se)) + ". The two outer ranges vote; inside 0.4 the planted term is small")
P("R that the simulated company would give: " + "; ".join(f"{k} {1 - x / (l + x * 0 + np.mean(x)):.3f}" for k, x, l in zip(RNG, exp.mean(0), lv)))
P(f"\n{'MUTATE: labels shuffled after planting. ' if MUT else ''}failed controls: {bad or 'none'}"); open(os.path.join(H, "s4_controls_MUTATE.out" if MUT else "s4_controls.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if 4 in bad else 0)
