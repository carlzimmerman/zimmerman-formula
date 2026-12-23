#!/usr/bin/env python3
"""SHD1, after both counts: at which error of the line widths does the word turn? Every model may take any extra error up to the ceiling and takes its best. Changes no word.
  python3 -B shd1_ceiling.py jobs | (no argument: table)     Information only. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys; sys.dont_write_bytecode = True
import shd1 as S, numpy as np
XC, TC = (0.03, 0.045, 0.05, 0.055, 0.06), (0.0, 3.5, 7.0, S.INF)
if sys.argv[1:] == ["jobs"]: print("\n".join(f"main age {ft} {x} {tau}" for x in XC for tau in TC for ft in S.FTS if tau < S.INF or ft == "canonical")); sys.exit()
lab, t, st, o, _, _ = S.setup("main"); XA = sorted(set(XC) | {0.0, 0.02, 0.04}); M = {(ft, x, tau): S.model("main", "age", ft, x, tau, t, st, o) for ft in S.FTS for x in XA for tau in TC}; b = M["canonical", 0.0, 0.0]; T, V = b.st.data(t["v"] - b.f0); C = {k: m.fit(T, V)["C"] for k, m in M.items()}
S.say("misfit with extra width error x, the same for all:")
for ft in S.FTS:
    for tau in TC: S.say(f"  [{ft}] tau {S.nm(tau):12s} " + "  ".join(f"{x}: {C[ft, x, tau]:.1f}" for x in XA))
    g = [min(C[ft, x, 3.5] for x in XA if x <= c) - min(C[ft, x, S.INF] for x in XA if x <= c) for c in XA]; f = [C[ft, x, 3.5] - C[ft, x, S.INF] for x in XA]
    S.say(f"  [{ft}] window (tau 3.5) less Simba, each its best up to the ceiling: " + "  ".join(f"{c}: {v:+.1f}" for c, v in zip(XA, g)) + f" | falls to +10 at a ceiling of {np.interp(-10, -np.array(g), XA):.3f} dex"); S.say(f"  [{ft}] the same x forced on both: " + "  ".join(f"{c}: {v:+.1f}" for c, v in zip(XA, f)))
    g = [min(C[ft, x, 0.0] for x in XA if x <= c) - min(C[ft, x, 3.5] for x in XA if x <= c) for c in XA]; S.say(f"  [{ft}] law less window: " + "  ".join(f"{c}: {v:+.1f}" for c, v in zip(XA, g)))
S.save("shd1_ceiling", dict(C={f"{k[0]} {k[1]} {S.nm(k[2])}": v for k, v in C.items()}))
