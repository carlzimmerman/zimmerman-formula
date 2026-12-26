#!/usr/bin/env python3
"""OWH13, a control the page had not asked for (DEPARTURES.md D3): ordinary gravity itself on the streaming patch of C2.   python3 -B owh13_control.py -> owh13_control.out
No push, no lam, no helper: two gravity waves and three motions per dust are all there is in ordinary gravity. If the count on a patch says something else, the patch is at fault and not the theory.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import owh13 as W
if __name__ == "__main__":
    W.algebra(); E, Q = W.E, W.Q; say = W.say; say("OWH13, control: ordinary gravity on streaming patches, one direction, exact fractions. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled")
    rnd = {E.G: 1, W.sp.pi: E.PI, E.ca: 0, E.lam: 0, E.k: Q(7, 3), E.rho[0]: Q(2, 19), E.rho[1]: Q(3, 23), E.rho[2]: 0, E.sn: 0, E.cs: 1}; u = (Q(2, 3), Q(1, 3), Q(2, 3)); v1, v2 = Q(3, 5), Q(5, 13); sq = lambda v: W.sp.sqrt(1 - v * v); r2 = rnd[E.rho[0]] * v1 / sq(v1) * sq(v2) / v2
    for w in ("lam", "even"):                                                                           # 'lam' with lam = 0 is ordinary gravity
        for nm, V, more in (("both at rest", None, {}), ("one streams, momentum not balanced", {0: tuple(v1 * x for x in u)}, {}), ("two streams, momentum balanced", {0: tuple(v1 * x for x in u), 1: tuple(-v2 * x for x in u)}, {E.rho[1]: r2})):
            p = E.polynomial(W.matrix(w, 2, 0, V=V, push=False), {**rnd, **more}); say("  %-34s %-36s motions beyond two gravity waves and three per dust: %s" % ("ordinary gravity" if w == "lam" else "the same with the helper", nm, Q(p.degree(), 2) - 8))
    say("Termination line: OWH13; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(W.os.path.join(W.HERE, "owh13_control.out"), "w").write("\n".join(W.LG) + "\n")
