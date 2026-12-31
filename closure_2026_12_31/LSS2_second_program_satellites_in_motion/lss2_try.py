"""LSS2: short trials of a lone body, side by side, to find what the program's own choices do. No host, no meetings, no vote.

    python3 -B lss2_try.py NAME GYR LANES [which ...]

Each trial changes one thing against the run as planned and prints the share of bits in G at rest at three looks, how fast
they move against the round speed, and the change of the cold mass inside 4/3 R_h.
LSS2; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, time
import numpy as np
from multiprocessing import Pool
import lss2

TRIALS = {"plan": ("as planned: l 4, rings of 128, 0.2 Myr", {}, .2), "half": ("half the step", {}, .1), "round": ("round part only (l 0)", dict(L=0), .2), "l2": ("l up to 2", dict(L=2), .2),
          "wide": ("rings of 512", dict(nb=512), .2), "narrow": ("rings of 32", dict(nb=32), .2), "more": ("80,000 cold bits", dict(ncold=80000), .2), "random": ("random directions", dict(quiet=False), .2),
          "quarter": ("a quarter of the step", {}, .05), "few": ("10,000 cold bits", dict(ncold=10000), .2)}


def one(a):
    name, gyr, key = a; tag, kw, dt = TRIALS[key]; b = lss2.Body(name, "N", **kw); t0 = time.time(); out = b.run(gyr, dt, look=gyr / 3, say=False)
    d = b.x - b.cen; r = np.sqrt((d * d).sum(1)); g = b.k == 1; o = np.argsort(r); M = np.empty(len(r)); M[o] = np.cumsum(b.m[o]); vc = np.sqrt(lss2.G * M / r); u = np.sqrt(((b.v - b.vcen)**2).sum(1))
    return "%-40s at rest %.3f %.3f %.3f   speed over round speed: median %.3f, 90%% %.3f   inner cold %+.2f%%   middle %.4f R_h   %.0f s" % (
        tag, out[1]["rest"], out[2]["rest"], out[3]["rest"], np.median(u[g] / vc[g]), np.percentile(u[g] / vc[g], 90), 100 * (out[-1]["cold"] / out[0]["cold"] - 1), max(z["off"] for z in out) / b.Rh, time.time() - t0)


if __name__ == "__main__":
    name, gyr, lanes = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]); which = sys.argv[4:] or list(TRIALS)
    print("%s alone, %.2f billion years, looks at thirds" % (name, gyr), flush=True)
    with Pool(lanes) as p:
        for z in p.imap(one, [(name, gyr, k) for k in which]): print(z, flush=True)
