"""DHC1, after the reading, no vote (asked for by the blind program's report): the forecast if a halo broke at one stroke in place of charge by charge. python3 -W ignore -B dhc1_stroke.py -> dhc1_stroke.out
Middle galaxy inside, from dhc1_after.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import numpy as np, dhc1_forecast as F
out = []; say = lambda s: (print(s, flush=True), out.append(s)); MID = dict(canonical=(9.12e10, .32), alt=(8.83e10, .36))
for ft, (M, x) in MID.items():
    for kind in ("main", "kind"):
        r0 = F.RATE[kind]; T = F.TS if kind == "main" else F.TS[:1]; row = []
        for r in (r0, 10 * r0, 1000.): F.RATE[kind] = r; row.append(F.IN[kind] * float(np.mean([F.case(ft, M, x, kind, 4., t)[0] for t in T[:1]])))
        F.RATE[kind] = r0; say(f"{ft}, {kind} settings, 3.2 billion years: charge by charge at the law's rate {row[0]:.3f}; ten times the rate {row[1]:.3f}; at one stroke {row[2]:.3f}")
say("DHC1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(F.os.path.join(F.ME, "dhc1_stroke.out"), "w").write("\n".join(out) + "\n")
