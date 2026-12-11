#!/usr/bin/env python3
"""FXG11 D1 (information only, post hoc, in no word; DEPARTURES.md D1): arm (a)'s class A(beta) with a free profile per
G11a mass bin (each bin's bodies get their own r_ta-scaled u; mass-dependent accretion histories), at beta = 0.2958
(primary) and 1.0. Reuses fxg11.py's prefix verbatim (harness, patch, unit responses) with its outputs redirected.
    nice -n 15 python3 -I -B fxg11_info_d1.py -> fxg11_info_d1.json / .out
Adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = open(os.path.join(HERE, "fxg11.py")).read()
SRC = SRC.replace('OUTTAG = "fxg11"', 'OUTTAG = "fxg11_info_d1"', 1)
CUT = SRC.index("# ---------------- K1 (a): plant a feasible u*")
NSP = {"__file__": os.path.join(HERE, "fxg11.py"), "__name__": "fxg11_d1"}
sys.argv = [NSP["__file__"]]
exec(compile(SRC[:CUT], NSP["__file__"], "exec"), NSP)
np, P, save, RES, minimize = NSP["np"], NSP["P"], NSP["save"], NSP["RES"], NSP["minimize"]
FOOTS, NE, EDG, Dm, LENS, U, BASE, lin, Linv, ALL, dB21, C2MAX, g_krr, gline, gsum, build, g11c = (NSP[k] for k in (
    "FOOTS", "NE", "EDG", "Dm", "LENS", "U", "BASE", "lin", "Linv", "ALL", "dB21", "C2MAX", "g_krr", "gline", "gsum", "build", "g11c"))
RES["D1"] = {}
P("\n===== D1 (information): per-bin free A(beta)")
for f in FOOTS:
    v0 = lin(BASE[f]); B1 = U[f] @ Dm; cols = []
    for b in range(4):
        mask = np.zeros(60); mask[b * 15:(b + 1) * 15] = 1.0; cols.append(B1 * mask[:, None])
    B = np.concatenate(cols, 1)                                   # (60, 4 NE)
    A_ = Linv @ B[ALL]; y = Linv @ (dB21[ALL] - v0[ALL])
    obj = lambda u: float(np.sum((y - A_ @ u) ** 2)); jac = lambda u: -2.0 * A_.T @ (y - A_ @ u)
    for tag, be in (("beta 0.2958", (1 + 1 / 5.41) * NSP["BETA"]), ("beta 1.0", (1 + 1 / 5.41) * 1.0)):
        bounds = []; cons = []
        for b in range(4):
            c0 = LENS[f][b]["c0"]
            for i in range(NE):
                e = EDG[i + 1]; bounds.append((0.0, be if e >= 1.0 - 1e-12 else max(1 - c0[i + 1] + be, 0.0)))
                a = np.zeros(4 * NE); a[b * NE + i] = 1.0
                if i > 0: a[b * NE + i - 1] = -1.0
                cons.append(dict(type="ineq", fun=lambda u, a=a, c=c0[i + 1] - c0[i]: float(a @ u + c), jac=lambda u, a=a: a))
        rng = np.random.default_rng(7); best = None
        for s0 in [np.zeros(4 * NE)] + [rng.uniform(0, 1, 4 * NE) * np.array([bb[1] for bb in bounds]) for _ in range(10)]:
            r = minimize(obj, s0, jac=jac, method="SLSQP", bounds=bounds, constraints=cons, options=dict(maxiter=2000, ftol=1e-12))
            u = np.clip(r.x, [bb[0] for bb in bounds], [bb[1] for bb in bounds]); feas = all(c["fun"](u) >= -1e-7 for c in cons)
            key = (0 if feas else 1, obj(u))
            if best is None or key < best[0]: best = (key, u, feas)
        u = best[1]; m = v0 + B @ u; g = g_krr(m)
        RES["D1"][f"{tag}|{f}"] = dict(u=u.reshape(4, NE), feasible=best[2], chi2_min=obj(u), regrade=gsum(g), G11c=g11c(v0, m, f))
        P(f"  [{f}] {tag}: per-bin class min chi2 {obj(u):.2f} (feasible {best[2]}); u at r_ta-edges per bin:")
        for b in range(4): P(f"      bin {b + 1}: {np.round(u[b * NE:(b + 1) * NE], 3).tolist()}")
        P(f"      grade (linear model): {gline(g)}")
        save()
P("D1 done. Information only; in no word.")
save()
