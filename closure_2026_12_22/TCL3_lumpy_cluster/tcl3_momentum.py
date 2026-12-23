"""TCL3, second half of known answer (c): is momentum kept? The middle of all mass may feel only the cosmological constant; what it should do is known exactly, and what it did is read from the end states.
  python3 -W ignore -B tcl3_momentum.py -> tcl3_momentum.out.   The page asks for a change below 1 per cent of the sum of all in the control runs; runs with a push are printed (DEPARTURES.md D6).
The number "momentum left" in the run log is the sum itself, not its change, and says nothing: the piece of the universe that is followed drifts from the start.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, glob, os, sys; sys.dont_write_bytecode = True; import numpy as np, tcl3_lib as L
R = os.path.dirname(os.path.dirname(L.HERE)) + "/_external_data/tcl3/runs/"; LG = []; P = lambda s: (print(s, flush=True), LG.append(s)); ok = True; ST = {}
for p in sorted(glob.glob(R + "*_end.npz"), key=lambda q: ("nopush" not in q, q)):
    z = np.load(p); o = json.load(open(p[:-8] + ".json")); key = (o["kind"], o["seed"], o["tag"] == "_fine")
    if key not in ST: X, V, m = L.lumpy(o["kind"], o["seed"], **(dict(n=162) if key[2] else {}))[:3]; ST[key] = (m.sum(), (m[:, None] * X).sum(0) / m.sum(), (m[:, None] * V).sum(0) / m.sum())
    M, xc, vc = ST[key]; w = (L.H0 ** 2 * L.OL) ** .5; s = L.tofa(1 / (1 + L.BODY[o["kind"]]["z"])) - L.tofa(1 / 31.); want = vc * np.cosh(w * s) + xc * w * np.sinh(w * s); mm = z["m"].astype(float); v = z["v"].astype(float); b = z["body"]; got = ((mm[:, None] * v).sum(0) + b[6] * b[3:6]) / (mm.sum() + b[6]); sp = (mm * np.sqrt((v * v).sum(1))).sum() / mm.sum(); c = float(np.linalg.norm(got - want) / sp); ctl = o["tag"] == "_nopush"; ok &= c < .01 or not ctl
    P("%s: mass kept to %.0e; the middle moves at %.1f km/s, should %.1f; change over the sum of all %.4f%s" % (os.path.basename(p)[:-8], abs((mm.sum() + b[6]) / M - 1), np.linalg.norm(got), np.linalg.norm(want), c, (": PASS" if c < .01 else ": FAIL") if ctl else ""))
P("momentum in the control runs: %s" % ("PASS, below 1 per cent" if ok else "FAIL")); P("TCL3; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(L.HERE + "/tcl3_momentum.out", "w").write("\n".join(LG) + "\n")
