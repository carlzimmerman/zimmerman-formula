#!/usr/bin/env python3
"""RSV1 addendum 2 (ADDENDUM_2_FROZEN.md, c72ae5af04): a heavier bulge and bar carries v_c(R0); light thick layers near the Sun.
Uses addendum 1's harness (imported read-only) with the bulge density times b.

    python3 -I -B rsv1_addendum2.py          -> rsv1_addendum2.out, rsv1_addendum2.json
    RSV1B_SAB=SB1 python3 -I -B rsv1_addendum2.py check

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, itertools, importlib.util
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SAB = os.environ.get("RSV1B_SAB", "")
sp = importlib.util.spec_from_file_location("rsv1a_ro", os.path.join(HERE, "rsv1_addendum1.py")); A = importlib.util.module_from_spec(sp)
sys.modules["rsv1a_ro"] = A; sp.loader.exec_module(A)
S, PF, R0, FOOT = A.S, A.PF, A.R0, A.FOOT
LOG = []; T0 = time.time()
EIL = {5.0: 226.0, 12.0: 221.0, 16.0: 212.0}


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def bulge(R, z, b):
    bb = 1.0 if SAB == "SB1" else b
    rp = np.maximum(np.sqrt(R * R + (z / PF.Q_B) ** 2), 1e-7)
    return bb * PF.RHO0_B / (1 + rp / PF.R0_B) ** PF.ALPHA_B * np.exp(-(rp / PF.RCUT_B) ** 2)


def layout(Rd1, Rd2, thick, s, b):
    base = A.layout(Rd1, Rd2, thick, s)
    def rho(R, z):                                   # base already holds the bulge once; add (b - 1) of it
        return base(R, z) + bulge(R, z, b) - bulge(R, z, 1.0) if SAB != "SB1" else base(R, z)
    return rho


def bulge_mass(b):
    R = np.linspace(0, 12, 3001); z = np.linspace(-6, 6, 3001)
    RR, ZZ = np.meshgrid(R, z, indexing="ij")
    return float(np.trapz(np.trapz(bulge(RR, ZZ, b), z, axis=1) * 2 * math.pi * R, R))


def check():
    ok = True
    for foot in FOOT:
        p, vc = A.measure(layout(2.5, 3.02, False, 1.0, 1.0), foot); g = abs(p / A.REF[foot] - 1) <= 2e-3; ok &= g
        say(f"K-B1 {foot}: Phi400 {p:.2f} vs {A.REF[foot]}: {'PASS' if g else 'FAIL'}")
    m1 = bulge_mass(1.0)
    bb = 1.0 if SAB == "SB1" else 2.0
    m2 = float(np.trapz(np.trapz(bulge(*np.meshgrid(np.linspace(0, 12, 3001), np.linspace(-6, 6, 3001), indexing="ij"), 2.0), np.linspace(-6, 6, 3001), axis=1) * 2 * math.pi * np.linspace(0, 12, 3001), np.linspace(0, 12, 3001)))
    g = abs(m2 / (2 * m1) - 1) <= 1e-3; ok &= g
    say(f"K-B2 bulge mass b = 1 {m1:.3e}, b = 2 {m2:.3e} (ratio {m2 / m1:.4f}, line 2 within 1e-3): {'PASS' if g else 'FAIL'}")
    return ok, m1


def main():
    say("RSV1 addendum 2; frozen c72ae5af04; action on record (AQUAL, mu = x/(1+x) - 0.003), ODF1 solver f = 1")
    ok, m1 = check()
    rows = []
    for b, Rd1, s in itertools.product((1.0, 1.5, 2.0), (2.15, 2.0), (0.85, 1.0, 1.15)):
        rho = layout(Rd1, 2.0, True, s, b); sig = A.sigma11(rho)
        pN, _ = A.measure(rho, None)
        r = dict(b=b, Mbulge=b * m1, Rd1=Rd1, s=s, sigma11=sig, phiN=pN)
        for foot in FOOT:
            p, vc = A.measure(rho, foot)
            outer = all(vc[R] >= EIL[R] - 10 for R in (12.0, 16.0))
            r[foot] = dict(phi=p, vcR0=vc[R0], vc={f"{k:.3f}": v for k, v in vc.items()}, ok_vc=A.VC_LO <= vc[R0] <= A.VC_HI,
                           ok_sig=A.SIG_LO <= sig <= A.SIG_HI, inA=p <= A.LINE_A, inB=p <= A.LINE_B, outer_ok=outer)
        rows.append(r)
        say(f"b {b:3.1f} (bulge {b * m1:.2e}) Rd1 {Rd1:4.2f} s {s:4.2f} Sigma1.1 {sig:5.1f} | Newton {pN:6.1f} | "
            + " | ".join(f"{f[:3]} Phi400 {r[f]['phi']:6.1f} vc(R0) {r[f]['vcR0']:6.1f} vc5/12/16 {r[f]['vc']['5.000']:.0f}/{r[f]['vc']['12.000']:.0f}/{r[f]['vc']['16.000']:.0f}"
                         + (" *A" if (r[f]['inA'] and r[f]['ok_vc'] and r[f]['ok_sig']) else (" *B" if (r[f]['inB'] and r[f]['ok_vc'] and r[f]['ok_sig']) else ""))
                         for f in FOOT) + f"  ({time.time() - T0:.0f} s)")
    words = {}
    for foot in FOOT:
        good = [r for r in rows if r[foot]["ok_vc"] and r[foot]["ok_sig"]]
        wa = [r for r in good if r[foot]["inA"]]; wb = [r for r in good if r[foot]["inB"]]
        w = "NOT EVALUABLE" if not ok else ("WORKING LAYOUT FOUND" if wa else ("ONLY W-B" if wb else "NONE INSIDE THE RANGES"))
        pick = (wa or wb or good)
        best = min(pick, key=lambda r: r[foot]["phi"]) if pick else min(rows, key=lambda r: abs(r[foot]["vcR0"] - 229))
        tag = "" if best[foot]["outer_ok"] else " (KEEPS R0 ONLY)"
        words[foot] = dict(word=w, best=best)
        say(f"\nWORD {foot}: {w}{tag if (wa or wb) else ''}")
        say(f"   best: Phi400 {best[foot]['phi']:.1f} (n W-A {(best[foot]['phi'] - 301.8) / 6.0:+.1f}, W-B {(best[foot]['phi'] - 312.9) / 11.2:+.1f}); b {best['b']}, "
            f"Rd1 {best['Rd1']}, s {best['s']}; v_c(R0) {best[foot]['vcR0']:.1f}, at 5/12/16 {best[foot]['vc']['5.000']:.0f}/{best[foot]['vc']['12.000']:.0f}/{best[foot]['vc']['16.000']:.0f}; "
            f"Sigma1.1 {best['sigma11']:.1f}; Newton {best['phiN']:.1f}")
    say(f"\nrun time {time.time() - T0:.0f} s")
    json.dump(dict(rows=rows, words=words), open(os.path.join(HERE, "rsv1_addendum2.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "rsv1_addendum2.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "check":
        check(); open(os.path.join(HERE, f"rsv1_addendum2_check_SABOTAGE_{SAB or 'none'}.out"), "w").write("\n".join(LOG) + "\n")
    else:
        main()
