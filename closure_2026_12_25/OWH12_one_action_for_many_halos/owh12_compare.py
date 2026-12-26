#!/usr/bin/env python3
"""OWH12: this program on the patches of the blind second way (../OWH12B_second_way/REPORT.md), made after that report was in.   python3 -B owh12_compare.py -> owh12_compare.out
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import owh12_patch as T
from owh12_action import patch, at_angle, flux, mp, sp, E
B = [("i, own pull", "own", (-.4733459, .5895051), None), ("ii, own pull", "own", (-.3034111, 3.2605061), None), ("iii, own pull, in the wall", "own", (-7.7804564, -.7439121), None), ("i, free flux", "free", (-.4773573, .5746933), 6.311e12), ("ii, free flux", "free", (-.3166671, 2.5624835), 3.348e11), ("iii, free flux, in the wall", "free", (-4.1493802, -.7167139), -1.343e12), ("two kinds, own pull", "two", (-2.5022428, -.4014931, .7682649), None)]
if __name__ == "__main__":
    T.prep(("own", "free", "two")); T.say("OWH12 beside the blind second way, canonical, lam 0.001, wave 10 kpc. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled")
    P = [(float(flux(.3)), 45, (3e6, 1e6, 0)), (float(flux(3.)), 70, (3e6, 1e6, 0)), (.055, 45, (3e3, 1e4, 0))]; J = [("%s" % m, n, patch("canonical", [P[i % 3][0]], P[i % 3][2], 1e-3, [at_angle(P[i % 3][1])], 10), 1, 2) for i, (n, m, _, _) in enumerate(B[:6])]
    c, s = mp.cos(mp.pi / 3), mp.sin(mp.pi / 3); J.append(("two", B[6][0], patch("canonical", [flux(mp.mpf(1) / 2), .06], (2e6, 5e5, 1e6), 1e-3, [at_angle(30), (mp.mpf(0), s, c)], 10), 2, 3)); w = 0; x = 0
    for r, (n, m, mat, ex) in zip(T.run(J), B):
        d = max(abs(a / b - 1) for a, b in zip(r["mat"], sorted(mat))); w = max(w, d); e = abs(r["ex"][0][0] / ex - 1) if ex else 0; x = max(x, e)
        T.say("  %-28s matter %s; second way %s; apart by %.1e; extra motion %s" % (n, ", ".join("%.7f" % q for q in r["mat"]), ", ".join("%.7f" % q for q in sorted(mat)), d, "none, second way none" if not ex and not r["ex"] else "%.4g k^2, second way %.4g" % (r["ex"][0][0], ex)))
    T.ok("BOTH WAYS", w < .01 and x < .01, "matter within %.1e, the extra motion within %.1e (asked: 1 per cent)" % (w, x)); T.say("Termination line: OWH12; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(T.os.path.join(T.O.HERE, "owh12_compare.out"), "w").write("\n".join(T.LG) + "\n")
