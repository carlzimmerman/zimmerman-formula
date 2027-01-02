#!/usr/bin/env python3
"""RSV1 addendum 1 (ADDENDUM_1_FROZEN.md, 13c32c6c67): star-and-gas layouts inside published ranges, under the action on
record at rest; Phi400 with the rotation speed at the Sun and the local surface density.

    python3 -I -B rsv1_addendum1.py          -> rsv1_addendum1.out, rsv1_addendum1.json
    RSV1A_SAB=SA1 python3 -I -B rsv1_addendum1.py check

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, itertools, importlib.util
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
ODFDIR = os.path.join(ROOT, "closure_2026_12_31", "ODF1_off_disc_field")
SAB = os.environ.get("RSV1A_SAB", "")
LOG = []; T0 = time.time()


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


S = load("odf1_solver_ro", os.path.join(ODFDIR, "odf1_solver.py"))
PF = S.psr1()
R0, G, FOOT = S.R0, S.G, S.FOOT
LINE_A, LINE_B = 313.8, 335.3
VC_LO, VC_HI = 222.0, 240.0
SIG_LO, SIG_HI = 40.3, 53.9
REF = {"canonical": 460.0, "alt": 482.9}
GR = S.SphGrid(1)


def layout(Rd1, Rd2, thick_layers, s):
    z1, z2, zhi, zh2 = (0.35, 1.08, 0.15, 0.08) if thick_layers else (0.300, 0.900, 0.085, 0.045)
    S1 = PF.S0_THIN * s * ((PF.RD_THIN / Rd1) ** 2 if SAB != "SA1" else 1.0)
    S2 = PF.S0_THICK * s * ((PF.RD_THICK / Rd2) ** 2 if SAB != "SA1" else 1.0)
    def rho(R, z):
        z = np.abs(z); Rs = np.maximum(R, 1e-6)
        thin = (S1 / (2 * z1)) * np.exp(-z / z1 - R / Rd1)
        thick = (S2 / (2 * z2)) * np.exp(-z / z2 - R / Rd2)
        rp = np.maximum(np.sqrt(R * R + (z / PF.Q_B) ** 2), 1e-7)
        bulge = PF.RHO0_B / (1 + rp / PF.R0_B) ** PF.ALPHA_B * np.exp(-(rp / PF.RCUT_B) ** 2)
        with np.errstate(over="ignore"):
            hi = (PF.S0_HI * np.exp(-4.0 / Rs - Rs / 7.0) / (4 * zhi)) / np.cosh(z / (2 * zhi)) ** 2
            h2 = (PF.S0_H2 * np.exp(-12.0 / Rs - Rs / 1.5) / (4 * zh2)) / np.cosh(z / (2 * zh2)) ** 2
        return thin + thick + bulge + hi + h2
    rho.discs = lambda R, z: (S1 / (2 * z1)) * np.exp(-np.abs(z) / z1 - R / Rd1) + (S2 / (2 * z2)) * np.exp(-np.abs(z) / z2 - R / Rd2)
    return rho


def disc_mass(rho):
    R = np.linspace(0, 60, 6001); z = np.linspace(-8, 8, 3201)
    RR, ZZ = np.meshgrid(R, z, indexing="ij")
    return float(np.trapz(np.trapz(rho.discs(RR, ZZ), z, axis=1) * 2 * math.pi * R, R))


def sigma11(rho):
    z = np.linspace(-1.1, 1.1, 4401)
    return float(np.trapz(rho(np.full_like(z, R0), z), z)) / 1e6           # Msun/pc^2


def measure(rho, foot):
    M = GR.cell_mass(rho)
    P = S.solve(GR, M, None if foot is None else S.A0[foot])["P"]
    F = S.Field(GR, P); zs = np.linspace(0, 0.4, 801)
    phi = float(np.trapz(-np.asarray(F(np.full_like(zs, R0), zs)[1]), zs))
    vc = {R: math.sqrt(max(-R * F(R, 0.0)[0].item(), 0.0)) for R in (5.0, R0, 12.0, 16.0)}
    return phi, vc


def check():
    ok = True
    for foot in FOOT:
        p, vc = measure(layout(2.5, 3.02, False, 1.0), foot)
        g = abs(p / REF[foot] - 1) <= 2e-3; ok &= g
        say(f"K-A1 {foot}: harness at McMillan's layout Phi400 {p:.2f} vs {REF[foot]} ({p / REF[foot] - 1:+.4f}), v_c(R0) {vc[R0]:.2f}: {'PASS' if g else 'FAIL'}")
    m0 = 2 * math.pi * (PF.S0_THIN * PF.RD_THIN ** 2 + PF.S0_THICK * PF.RD_THICK ** 2)
    m1 = disc_mass(layout(2.0, 2.0, False, 1.0)); g = abs(m1 / m0 - 1) <= 1e-3; ok &= g
    say(f"K-A2 mass held at (2.0, 2.0): discs {m1:.4e} vs McMillan {m0:.4e} ({m1 / m0 - 1:+.2e}, line 1e-3): {'PASS' if g else 'FAIL'}")
    return ok


def main():
    say("RSV1 addendum 1; frozen 13c32c6c67; action on record (AQUAL, mu = x/(1+x) - 0.003), ODF1 solver f = 1")
    ok = check()
    rows = []
    grid = list(itertools.product((2.5, 2.3, 2.15, 2.0), (3.02, 2.5, 2.0), (False, True), (0.85, 1.0, 1.15)))
    for Rd1, Rd2, th, s in grid:
        rho = layout(Rd1, Rd2, th, s); sig = sigma11(rho)
        pN, vN = measure(rho, None)
        r = dict(Rd1=Rd1, Rd2=Rd2, thick=th, s=s, sigma11=sig, phiN=pN, vcN=vN[R0])
        for foot in FOOT:
            p, vc = measure(rho, foot)
            r[foot] = dict(phi=p, vc={f"{k:.3f}": v for k, v in vc.items()}, vcR0=vc[R0],
                           ok_vc=VC_LO <= vc[R0] <= VC_HI, ok_sig=SIG_LO <= sig <= SIG_HI, inA=p <= LINE_A, inB=p <= LINE_B)
        rows.append(r)
        say(f"Rd1 {Rd1:4.2f} Rd2 {Rd2:4.2f} {'B2 ' if th else 'McM'} s {s:4.2f} Sigma1.1 {sig:5.1f} | Newton {pN:6.1f} | "
            + " | ".join(f"{f[:3]} Phi400 {r[f]['phi']:6.1f} vc(R0) {r[f]['vcR0']:6.1f} vc5/12/16 {r[f]['vc']['5.000']:.0f}/{r[f]['vc']['12.000']:.0f}/{r[f]['vc']['16.000']:.0f}"
                         f"{' *A' if (r[f]['inA'] and r[f]['ok_vc'] and r[f]['ok_sig']) else (' *B' if (r[f]['inB'] and r[f]['ok_vc'] and r[f]['ok_sig']) else '')}"
                         for f in FOOT) + f"  ({time.time() - T0:.0f} s)")
    words = {}
    for foot in FOOT:
        good = [r for r in rows if r[foot]["ok_vc"] and r[foot]["ok_sig"]]
        wa = [r for r in good if r[foot]["inA"]]; wb = [r for r in good if r[foot]["inB"]]
        w = "NOT EVALUABLE" if not ok else ("WORKING LAYOUT FOUND" if wa else ("ONLY W-B" if wb else "NONE INSIDE THE RANGES"))
        best = min(good, key=lambda r: r[foot]["phi"]) if good else None
        bestvc = min((r for r in rows if r[foot]["ok_vc"]), key=lambda r: r[foot]["phi"], default=None)
        words[foot] = dict(word=w, best=best, best_vc_only=bestvc)
        say(f"\nWORD {foot}: {w}")
        if best:
            say(f"   lowest Phi400 keeping v_c(R0) and Sigma: {best[foot]['phi']:.1f} at Rd1 {best['Rd1']}, Rd2 {best['Rd2']}, "
                f"{'B2' if best['thick'] else 'McMillan'} layers, s {best['s']}; v_c(R0) {best[foot]['vcR0']:.1f}; Sigma1.1 {best['sigma11']:.1f}; "
                f"Newton {best['phiN']:.1f}; still {best[foot]['phi'] - LINE_A:+.1f} above the W-A line, {best[foot]['phi'] - LINE_B:+.1f} above W-B's")
        if bestvc:
            say(f"   lowest Phi400 keeping v_c(R0) only: {bestvc[foot]['phi']:.1f} (Sigma1.1 {bestvc['sigma11']:.1f}; Rd1 {bestvc['Rd1']}, Rd2 {bestvc['Rd2']}, "
                f"{'B2' if bestvc['thick'] else 'McMillan'}, s {bestvc['s']})")
    say(f"\nrun time {time.time() - T0:.0f} s")
    json.dump(dict(rows=rows, words=words), open(os.path.join(HERE, "rsv1_addendum1.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "rsv1_addendum1.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "check":
        check(); open(os.path.join(HERE, f"rsv1_addendum1_check_SABOTAGE_{SAB or 'none'}.out"), "w").write("\n".join(LOG) + "\n")
    else:
        main()
