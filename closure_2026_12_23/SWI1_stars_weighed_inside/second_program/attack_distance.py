#!/usr/bin/env python3
"""SWI1 blind second program, one more attack AFTER THE FACT: single distances worse than assumed. Changes no word. python3 -B attack_distance.py
Information only. Adopts nothing. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled."""
from blind import *
E, SS = load()
for ft in ("canonical", "alt"):
    for D in (0.03, None, 0.09, 0.12):
        o = []
        for lab, S in SS.items():
            a0 = E.P.A0[ft]; q = ERR[S["sparc"]]; q = q[:3] + (D or q[3],); C = Cal(S, rings(S), S["last"], a0, 1.0); V = worlds(E, S, draws(S, 1000, NW, q), a0)
            for size in (0, 1): X = design(S["x"], S["mb"], 0.5, [L10(S["Rd"])] if size else None); t = huber(X, C.miss(V)[0])[:, 0].mean(); o.append(f"{lab}{' with size' if size else ''} false {t:+.3f}, corrected {huber(X, C.miss(S['V'])[0])[0, 0] - t:+.3f}")
        say(f"[{ft}] single distances wrong by {D or 'as used'}: " + "; ".join(o))
save("attack_distance")
