#!/usr/bin/env python3
"""OWH14, beside the vote (DEPARTURES.md D2): how strong may the push be until clock, flux and potential have no answer together, and what ends it? The strength grows in small steps from 0, each from the last answer.
  python3 -B owh14_strength.py SEED -> owh14_strength_SEED.out
'full' is the action. 'no background' leaves out what the even background of charge (nu) puts into the clock's equation, 3 nu Y: it shows what ends the answer, and is no action.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import numpy as np, owh14 as W
if __name__ == "__main__":
    seed = int(sys.argv[1]); say = W.say; say("OWH14, how strong the push may be, seed %d. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled (a0 = 1)" % seed)
    for nm, k in (("full", 1.), ("no background", 0.)):
        b = W.Box(seed, .5); nu = b.nu; b.nu = nu * k; z = np.concatenate([np.ones(b.m), np.zeros(b.m), [0, 0]]); S, step = .5, .5
        while S <= 15 and step > .03:
            b.S = S; y, f, n, c = b.solve(z)
            if f < 1e-8 * max(1, S) and y[:b.m].min() > 0:
                z = y; N, P, d, w, e, j, nn, V, Y = b.parts(z); say("  %-14s strength %7.2f: N %.3f to %.3f; push's energy term up to %.3g, background's term %.3g to %.3g (as parts of the even number %.3g)" % (nm, S, N.min(), N.max(), (N * 2 * S * (d * e - w)).max(), (3 * nu * k * Y).min(), (3 * nu * k * Y).max(), (N * (b.A + 2 * S * (d * e - w))).mean())); step = max(step, .05 * S) * (1.6 if n < 6 else 1); S += step
            else: S -= step; step /= 3; S += step
        say("  %-14s %s" % (nm, "goes on to strength 15 at least" if S > 15 else "last answer near strength %.2f, where N comes down to %.3g" % (S - step, N.min())))
    say("Termination line: OWH14; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(W.os.path.join(W.HERE, "owh14_strength_%d.out" % seed), "w").write("\n".join(W.LG) + "\n")
