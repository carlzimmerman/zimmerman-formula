#!/usr/bin/env python3
"""HEQ5 side F: runs with a loss time tau. python3 -B heq5_form.py vote|extra|frag TAU|same|far|y08 [processes]. One file per run outside git.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os
import sys
import time
from multiprocessing import Pool
HERE5 = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE5, "..", "HEQ4_threshold_halo_forms"))
from heq4_lib import *
import heq4_lib as Q

EXT4, EXT5 = EXT, os.path.join(HERE5, "..", "..", "_external_data", "heq5")
os.makedirs(EXT5, exist_ok=True)


def build5():
    so, src = os.path.join(EXT5, "core5.so"), os.path.join(HERE5, "heq5.c")
    if not os.path.exists(so) or os.path.getmtime(so) < max(os.path.getmtime(src), os.path.getmtime(os.path.join(Q.HERE, "heq4.c"))):
        tmp = f"{so}.{os.getpid()}"
        assert os.system(f"cc -O3 -shared -fPIC -o '{tmp}' '{src}'") == 0
        os.replace(tmp, so)
    return C.CDLL(so)


S5 = build5()
S5.slow.argtypes, S5.slow.restype = [PP, F, F] + [V] * 3 + [VI] + [V] * 4 + [F] * 3 + [V] * 2, C.c_long


def slowed(s, tau, win=.05):
    """turns a run of passing streams into one with loss time tau (Gyr)"""
    s.met, s.gone = np.zeros(len(s.R)), np.zeros(1)

    def go(ta, tb):
        s.steps += S5.slow(C.byref(s.p), ta, tb, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, tau / TU, win, s.met, s.gone)
        assert np.isfinite(s.R).all()
    s.go = go
    return s


name = lambda k, tau, tag="": f"{k[0]}_{k[1]:.0e}_{k[2]}_{k[3]:02d}_tau{tau:g}{tag}"


def one(job):
    k, tau, tag, kw = job
    path = os.path.join(EXT5, name(k, tau, tag) + ".npz")
    if os.path.exists(path):
        return
    c = time.process_time()
    y0 = kw.get("y0", Y0)
    s, t = grown(k[0], k[1], k[2], REAL[k[3]], streams=True, **{"j": .35, **kw})
    rr, R, S, tr = follow(slowed(s, tau), t, k[1], k[0], y0, 1.)
    np.savez(path + ".tmp.npz", rr=rr, S=S, track=tr, R=s.R, v=s.v, m=s.m, L2=s.L2, Rs=R, gone=s.gone, steps=s.steps, cpu=time.process_time() - c)
    os.replace(path + ".tmp.npz", path)
    print(name(k, tau, tag), "D", np.round(read(k, tau, tag)[0], 3), f"cpu {time.process_time() - c:.0f} s", flush=True)


def read(k, tau, tag="", path=None):
    """log10 of the mean pull over the law's at R/8, R/4, R/2, R beyond 2 kpc; swing; inside 10 per cent from 2 kpc to R/2; the file"""
    z = np.load(path or os.path.join(EXT5, name(k, tau, tag) + ".npz"))
    R, rr = float(z["Rs"]), z["rr"]
    r = np.array([x for x in (R / 8, R / 4, R / 2, R) if x >= 2])
    lw = A0[k[0]] * law(gb(k[1], rr) / A0[k[0]])
    lp = np.array([np.interp(r, rr, np.log10(q[3] / lw)) for q in z["S"]])
    x = z["S"].mean(0)[3] / lw
    return np.log10(np.mean(10 ** lp, 0)), (lp.max(0) - lp.min(0)).max(), bool((abs(x[rr <= R / 2 * 1.001] - 1) < .1).all()), z


def jobs(what, tau=None):
    K = [(f, M, "HUBBLE", i) for M in (1e10, 1e11, 1e9) for i in range(12) for f in A0]
    if what == "vote":
        return [(k, t, "", {}) for t in (1., 2., .5, 4.) for k in K]
    if what == "extra":
        return [(k, t, "", {}) for t in (.25, 8.) for k in K if k[1] == 1e10]
    if what == "far":  # no vote, not in the criteria: where does it stop?
        return [(k, t, "", {}) for t in (16., 32.) for k in K if k[1] == 1e10]
    if what == "y08":  # no vote: the setting that discs allow
        return [(k, t, "_y08", dict(y0=.08)) for t in (4., 1.) for k in K]
    if what == "same":
        return [(k, 1e9, "", {}) for k in K if k[3] in (0, 5, 10) and k[1] == 1e10]
    if what == "frag":
        T = [k for k in K if k[1] == 1e10]
        return [(k, tau, "_j0.2", dict(j=.2)) for k in T] + [((k[0], k[1], "RISING", k[3]), tau, "", {}) for k in T] + [(k, tau, "_x2", dict(each=12)) for k in T]


if __name__ == "__main__":
    a = sys.argv[1:]
    tau = float(a.pop(1)) if a[0] == "frag" else None
    J = jobs(a[0], tau)
    with Pool(int(a[1]) if len(a) > 1 else 3) as p:
        for _ in p.imap_unordered(one, J):
            pass
    print("done", a, len(J))
