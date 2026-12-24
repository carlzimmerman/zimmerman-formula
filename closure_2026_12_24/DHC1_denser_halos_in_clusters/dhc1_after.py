"""DHC1, after the reading, no vote: how much rarer would the breaking of settled halos have to be to hide in the cluster galaxies? python3 -W ignore -B dhc1_after.py -> dhc1_after.out
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import numpy as np, dhc1_read as D; F = D.F
out = []; say = lambda s: (print(s, flush=True), out.append(s)); T = D.table(); i = np.flatnonzero(D.K["inside"] & T["ok"]); d, e, s, N, _ = D.delta(T, D.K["inside"], D.K["lone"], D.K["J"]); top = d + 3 * np.hypot(e, D.FLOOR); say(f"Delta {d:+.4f}; three errors above it {top:.3f} dex, floor of {D.FLOOR} in it")
for ft in D.FOOT:
    _, lM, lx = D.forecast(T, i, D.K["lone"], ft, "main"); M, x = 10**np.median(lM), 10**np.median(lx); say(f"{ft}: middle galaxy inside: ordinary mass {M:.2e} Msun, Re/r_M {x:.2f} (middle two thirds {10**np.percentile(lx, 16):.2f} to {10**np.percentile(lx, 84):.2f})")
    for kind in ("main", "kind"):
        r0 = F.RATE[kind]; row = []
        for c in (1., .3, .1, .03, .01): F.RATE[kind] = r0 * c; z = [F.case(ft, M, x, kind, 4., t) for t in (F.TS if kind == "main" else F.TS[:1])]; row.append((c, F.IN[kind] * float(np.mean([q[0] for q in z])), float(np.mean([q[2] for q in z]))))
        F.RATE[kind] = r0; cs, fs, bs = map(np.array, zip(*row)); lim = np.exp(np.interp(np.log(top), np.log(fs[::-1]), np.log(cs[::-1]))) if fs[-1] < top < fs[0] else np.nan
        say(f"   {kind} settings: forecast at 1, 0.3, 0.1, 0.03, 0.01 of the law's rate " + " ".join(f"{v:.3f}" for v in fs) + "; broken " + " ".join(f"{v:.2f}" for v in bs) + f"; hidden only below {lim:.3f} of it, {r0 * lim:.3f} per billion years, broken share {np.interp(np.log(lim), np.log(cs[::-1]), bs[::-1]):.2f}")
say("DHC1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(D.os.path.join(D.ME, "dhc1_after.out"), "w").write("\n".join(out) + "\n")
