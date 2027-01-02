#!/usr/bin/env python3
"""RSV1 addendum 3 (ADDENDUM_3_FROZEN.md, 276bc12254): sharper mu (by hand, POSTULATED) with v_c(R0) held at 229 km/s.
Uses addendum 1's layout harness (read-only).   python3 -I -B rsv1_addendum3.py
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, importlib.util
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sp = importlib.util.spec_from_file_location("rsv1a_ro", os.path.join(HERE, "rsv1_addendum1.py")); A = importlib.util.module_from_spec(sp)
sys.modules["rsv1a_ro"] = A; sp.loader.exec_module(A)
S, R0, FOOT = A.S, A.R0, A.FOOT
LOG = []; T0 = time.time(); VT = 229.0


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def mu_n(n):
    def mu(x, eps=S.EPS):
        return x / (1 + x ** n) ** (1.0 / n) - S.EPS * np.minimum(1.0, (x / 0.08) ** 2)
    return mu


def measure(rho, foot, mu):
    M = A.GR.cell_mass(rho); P = S.solve(A.GR, M, S.A0[foot], mu=mu)["P"]
    F = S.Field(A.GR, P); zs = np.linspace(0, 0.4, 801)
    return float(np.trapz(-np.asarray(F(np.full_like(zs, R0), zs)[1]), zs)), math.sqrt(-R0 * F(R0, 0.0)[0].item())


def interp_at(xs, ys, x0):
    for (x1, y1), (x2, y2) in zip(zip(xs, ys), list(zip(xs, ys))[1:]):
        if (x1 - x0) * (x2 - x0) <= 0 and x1 != x2:
            return y1 + (y2 - y1) * (x0 - x1) / (x2 - x1)
    return None


def main():
    say("RSV1 addendum 3; frozen 276bc12254; class H (POSTULATED) throughout")
    ok = True
    for foot in FOOT:
        p, v = measure(A.layout(2.5, 3.02, False, 1.0), foot, mu_n(1.0)); g = abs(p / A.REF[foot] - 1) <= 2e-3; ok &= g
        say(f"K-C1 {foot}: n = 1, McMillan, s = 1: Phi400 {p:.2f} vs {A.REF[foot]}: {'PASS' if g else 'FAIL'}")
    S_ = (0.85, 1.0, 1.15, 1.3); R = dict(cases=[], words={})
    sig = {(th, s): A.sigma11(A.layout(2.5, 3.02, th, s)) for th in (False, True) for s in S_}
    for foot in FOOT:
        say(f"\n==================== {foot}")
        best = None
        for n in (1.0, 2.0, 5.0):
            for th in (False, True):
                ps, vs = [], []
                for s in S_:
                    p, v = measure(A.layout(2.5, 3.02, th, s), foot, mu_n(n)); ps.append(p); vs.append(v)
                p229 = interp_at(vs, ps, VT); s229 = interp_at(vs, list(S_), VT)
                sg = None if s229 is None else interp_at(list(S_), [sig[(th, s)] for s in S_], s229)
                sab = interp_at(ps, vs, VT)
                c = dict(foot=foot, n=n, thick=th, s=list(S_), phi=ps, vc=vs, phi229=p229, s229=s229, sigma229=sg)
                R["cases"].append(c)
                say(f"   n {n:g} {'B2 ' if th else 'McM'}: " + "  ".join(f"s {s}: {p:6.1f} / {v:5.1f}" for s, p, v in zip(S_, ps, vs))
                    + (f"  -> at v_c 229: Phi400 {p229:.1f}, s {s229:.3f}, Sigma1.1 {sg:.1f}" if p229 is not None else "  -> 229 not inside the scan")
                    + f"   [S-C1 swapped: {sab}]")
                if p229 is not None and A.SIG_LO <= sg <= A.SIG_HI and (best is None or p229 < best["phi229"]):
                    best = c
        if not ok:
            w = "NOT EVALUABLE"
        elif best and best["phi229"] <= A.LINE_A:
            w = "BY HAND IT WORKS"
        elif best and best["phi229"] <= A.LINE_B:
            w = "BY HAND ONLY W-B"
        else:
            w = "NOT EVEN BY HAND"
        R["words"][foot] = dict(word=w, best=best)
        say(f"   WORD {foot}: {w}" + (f"; lowest at v_c 229 with Sigma in the window: {best['phi229']:.1f} (n {best['n']:g}, {'B2' if best['thick'] else 'McMillan'} layers, s {best['s229']:.3f}, Sigma {best['sigma229']:.1f})" if best else ""))
    say(f"\nrun time {time.time() - T0:.0f} s")
    json.dump(R, open(os.path.join(HERE, "rsv1_addendum3.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "rsv1_addendum3.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
