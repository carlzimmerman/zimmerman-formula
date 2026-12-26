#!/usr/bin/env python3
"""OWH12, beside the vote: how small may lam be?   python3 -B owh12_lam.py -> owh12_lam.out
The push's energy moves with the charge at once and carries no momentum. The clock's equation takes this up as lam D^2 theta/(8 pi G). Here: matter's motions against the slow limit as lam goes to 0.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import owh12_patch as T
if __name__ == "__main__":
    T.prep(("own",)); T.say("OWH12, lam to 0, own pull, canonical. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled")
    R = T.run([T.job("own", "canonical", float(T.O.flux(x)), an, wl, (3e6, 1e6, 0), lam, " pull %g" % x) for x, an, wl in ((.3, 45, 10), (10., 80, 100)) for lam in (1e-3, 1e-9, 1e-12, 1e-15, 1e-18, 0)])
    for r in R: T.tell(r); T.say("      off the slow limit by %.1e" % T.off(r))
    T.say("Termination line: OWH12; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(T.os.path.join(T.O.HERE, "owh12_lam.out"), "w").write("\n".join(T.LG) + "\n")
