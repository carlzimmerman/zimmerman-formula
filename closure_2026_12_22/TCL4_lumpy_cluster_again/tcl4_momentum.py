"""TCL4: is momentum kept? TCL3's check (its D8) on the runs of this lane. The middle of all mass may feel only the cosmological constant; what it should do is known exactly, what it did is read from the end states.
The number "momentum" in the grade is the sum itself, not its change, and says nothing.   python3 -W ignore -B tcl4_momentum.py -> tcl4_momentum.out. No vote. Line for runs without a push: 0.01 of the sum of all.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import json, glob, os, sys; sys.dont_write_bytecode = True; import numpy as np, tcl4_lib as Q, tcl4_grid as R
if __name__ == "__main__":
    LG = []; P = lambda s: (print(s, flush=True), LG.append(s)); ok = True; ST = {}; T = Q.T; big = {}
    for p in sorted(glob.glob(Q.RUNS + "/*_end.npz"), key=lambda q: ("nopush" not in q, q)):
        n = os.path.basename(p)[:-8]; o = json.load(open(p[:-8] + ".json")); z = np.load(p); w_ = int(n[-1]) if n[-3:-1] == "_w" else 0; key = (o["kind"], o["seed"], w_)
        if key not in ST: X, V, m = Q.start(key[0], key[1], R.finepart(*key))[0][:3]; ST[key] = (m.sum(), (m[:, None] * X).sum(0) / m.sum(), (m[:, None] * V).sum(0) / m.sum())
        M, xc, vc = ST[key]; w = (T.H0 ** 2 * T.OL) ** .5; s = T.tofa(1 / (1 + Q.BODY[key[0]]["z"])) - T.tofa(1 / 31.); want = vc * np.cosh(w * s) + xc * w * np.sinh(w * s); mm = z["m"].astype(float); v = z["v"].astype(float); b = z["body"]; got = ((mm[:, None] * v).sum(0) + b[6] * b[3:6]) / (mm.sum() + b[6]); sp = (mm * np.sqrt((v * v).sum(1))).sum() / mm.sum(); c = float(np.linalg.norm(got - want) / sp); ctl = "_nopush" in n; ok &= c < .01 or not ctl
        g = "no push" if ctl else "2 Gyr" if "_t2_" in n else "no loss"; big.setdefault(g, []).append(c)
        P("%s: mass kept to %.0e; the middle moves at %.1f km/s, should %.1f; change over the sum of all %.4f%s" % (n, abs((mm.sum() + b[6]) / M - 1), np.linalg.norm(got), np.linalg.norm(want), c, (": PASS" if c < .01 else ": FAIL") if ctl else ""))
    for g, v in big.items(): P("%s: %.4f to %.4f" % (g, min(v), max(v)))
    P("momentum in the runs without a push: %s" % ("PASS, below 1 per cent" if ok else "FAIL")); P("TCL4; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(Q.HERE + "/tcl4_momentum.out", "w").write("\n".join(LG) + "\n")
