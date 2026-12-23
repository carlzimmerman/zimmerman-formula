#!/usr/bin/env python3
"""HEQ4 runs: one file per run outside git, finished ones are skipped. python3 -B heq4_run.py vote|ride|streams|brackets|conv|nolimit|real|real08|realgas|realM|realM24|realconv|side|sideconv|realzero [processes]
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys
import time
from multiprocessing import Pool
from heq4_lib import *

name = lambda foot, M, lim, i, tag="": f"{foot}_{M:.0e}_{lim}_{i:02d}{tag}"
CJ = [("canonical", 1e10, "RISING", 1), ("alt", 1e10, "HUBBLE", 5), ("canonical", 1e11, "HUBBLE", 4), ("alt", 1e11, "RISING", 2), ("canonical", 1e9, "HUBBLE", 8), ("alt", 1e9, "RISING", 10)]
CJ4 = [("canonical", 1e10, "HUBBLE", 0), ("alt", 1e11, "RISING", 5), ("canonical", 1e9, "RISING", 7), ("alt", 1e10, "HUBBLE", 11)]
VAR = {"base": {}, "twice": dict(n1=720, n2=240), "halfstep": dict(cdt=.1, dtmax=1.), "eps001": dict(eps=.001), "eps01": dict(eps=.01)}


def one(job):
    (foot, M, lim, i), tag, kw = job
    path = os.path.join(EXT, name(foot, M, lim, i, tag) + ".npz")
    if os.path.exists(path):
        return
    kw = dict(kw)
    real = kw.pop("real", 0)
    rise = kw.pop("rise", 0)
    law_of_limit = (lambda t: (1 + z_of_t(t)) ** rise) if rise and lim == "RISING" else lim
    c, y0, hist = time.process_time(), kw.get("y0", Y0), (REAL if real else HIST)[i]
    if "X" in kw:
        hist = hist[:3] + (kw.pop("X"),)
    try:
        s, t = (grown if real else history)(foot, M, law_of_limit, hist, **kw)
        rr, R, S, tr = follow(s, t, M, foot, y0, 1. if real and s.streams else .5)
    except AssertionError as e:
        print(name(foot, M, lim, i, tag), "STOPPED", e, flush=True)
        return
    k = s.R < R
    n = max(s.b[k].sum(), 1e-9)
    np.savez(path + ".tmp.npz", rr=rr, S=S, track=tr, mb=s.mb(rr, S[-1][4], T0), lost=s.lost, b=s.b, R=s.R, v=s.v, m=s.m, E=s.E, Rs=R, first=s.first[0] * TU, loss=s.lost[k].sum() / n, vin2=(s.b[k] * s.vin[k] ** 2).sum() / 2 / n, steps=s.steps, cpu=time.process_time() - c)
    os.replace(path + ".tmp.npz", path)
    rh, F_, L, A, x = verdict(S, rr, R, M, foot)
    print(name(foot, M, lim, i, tag), f"held {rh / R:.2f} R, FORMS {F_}, LAW {L}, A {A:.2f}, cpu {time.process_time() - c:.0f} s", flush=True)


def jobs(what):
    if what == "vote":
        return [((f, M, lim, i), "", {}) for M in (1e10, 1e9, 1e11) for i in range(12) for lim in ("HUBBLE", "RISING", "FIXED") for f in A0]
    if what == "ride":
        return [(j, "_ride", dict(spread=0)) for j, _, _ in jobs("vote")]
    if what == "streams":
        return [((f, 1e10, lim, i), "_M", dict(streams=True)) for i in range(12) for lim in ("HUBBLE", "RISING") for f in A0]
    if what == "conv":
        return [(j, "_" + v, kw) for v, kw in VAR.items() for j in CJ]
    if what == "nolimit":
        return [((f, M, "FIXED", i), "_D0", dict(D0=0.)) for f in A0 for M in MS for i in (1, 4, 7, 10)]
    R_ = [((f, M, lim, i), "_R", dict(real=1)) for M in (1e10, 1e9, 1e11) for i in range(12) for lim in ("HUBBLE", "RISING") for f in A0]
    if what == "real":
        return R_
    if what == "real08":  # OPR11's later setting, D3; the limit rises as its page says there
        e = dict(canonical=.88, alt=.86)
        return [(j, "_R08", dict(real=1, y0=.08, rise=e[j[0]])) for j, _, _ in R_]
    if what == "realgas":
        return [(j, "_Rgas", dict(real=1, spread=0)) for j, _, _ in R_]
    if what == "realM":
        return [(j, "_RM", dict(real=1, streams=True)) for j, _, _ in R_]
    if what == "realM24":  # D5: four times the sheets, because the swing was partly noise of the sheets
        return [(j, "_RM24", dict(real=1, streams=True, each=24)) for j, _, _ in R_]
    if what == "side":
        return [(k, f"_RM_j{j:g}", dict(real=1, streams=True, j=j)) for j in (.35, .2, .05) for k, _, _ in R_]
    if what == "sideconv":
        return [(k, f"_RM2_j{j:g}", dict(real=1, streams=True, each=12, j=j)) for j in (.35, .2, .05) for k in CJ4]
    if what == "realzero":
        return [((f, 1e10, "FIXED", i), "_R0", dict(real=1, D0=0.)) for f in A0 for i in range(12)]
    if what == "realconv":
        c = [("canonical", 1e10, "HUBBLE", 0), ("alt", 1e11, "RISING", 5), ("canonical", 1e9, "RISING", 7), ("alt", 1e10, "HUBBLE", 11)]
        return [(j, t, dict(real=1, **k)) for t, k in (("_R", {}), ("_R2", dict(n1=960, n2=240)), ("_Rh", dict(cdt=.1, dtmax=1.)), ("_RM", dict(streams=True)), ("_RM2", dict(streams=True, each=12))) for j in c]
    if what == "brackets":
        return [((f, 1e10, lim, i), tag, kw) for tag, kw in (("_y05", dict(y0=.05)), ("_y10", dict(y0=.10)), ("_y145", dict(y0=.145)), ("_X10", dict(X=10.)), ("_z40", dict(zi=40.))) for lim in ("HUBBLE", "RISING") for i in ((1, 4, 7, 10) if tag == "_X10" else range(12)) for f in A0]


if __name__ == "__main__":
    J = jobs(sys.argv[1])
    with Pool(int(sys.argv[2]) if len(sys.argv) > 2 else 3) as p:
        for _ in p.imap_unordered(one, J):
            pass
    print("done", sys.argv[1], len(J))
