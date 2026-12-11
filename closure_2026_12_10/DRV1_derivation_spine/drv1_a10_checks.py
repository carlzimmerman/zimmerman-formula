#!/usr/bin/env python3
"""DRV1 addendum A10 checks V2, V3, V4 of the variational solver (FROZEN_CRITERIA_A10.md section 1; functional V2F of
FROZEN_CRITERIA_A10_AMENDMENT_V2F.md; the frozen functional's outputs are drv1_a10_checks_v*_frozen.out).
 V2a  (not frozen; added in the script) the solver's face field equals HLZ1's face_fields: normal n and |g|, within 10 x the rounding bound
      eps (|phi_a| + |phi_b|) / d of the difference (a relative 1e-13 line failed at 1.5e-11 on cancellation; first version compared t = sqrt(|g|^2 - n^2), whose cancellation gave 1.65e-11: drv1_a10_checks_v2_first.out)
 V2   grad E (float64, sparse) equals the mpmath (dps 40) per-face derivative of E summed through B, 5 seeded states
      on A8's 16 x 12 grid, scaled: <= 1e-12.  Twin V2-M (prediction): HLZ1's Picard residual map / (-4 pi G) FAILS.
 V3   uniqueness: K0a-type Plummer on A8's grid and one HUD-size grid from two starts: max |dphi|/|phi| <= 1e-9
 V4   K0a, K0b, K0c with the variational solver (HLZ1's grids and readouts): line 1e-3
    python3 drv1_a10_checks.py [v2|v3|v4|all]   (writes drv1_a10_checks_<part>.out)"""
import os, sys, math, json
import numpy as np
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "HLZ1_helmholtz_curl_term")); sys.path.insert(0, HERE)
import hlz1_core as C  # noqa: E402
import drv1_a10_var as V  # noqa: E402
PART = sys.argv[1] if len(sys.argv) > 1 else "all"
out = []
def P(s=""):
    print(s, flush=True); out.append(s)
G, a0 = C.G, C.A0["canonical"]


def small():
    g = C.Grid(dR=0.4, R_u=2.0, dz0=0.4, fmax=40.0, growth=1.35)
    Mc = g.cell_mass(C.plummer(1e9, 1.0)); bc = C.phi_law_point(2 * float(Mc.sum()), a0)
    phiN, phiQ = C.solve_qumond(g, Mc, C.phi_newton_point(2 * float(Mc.sum())), bc, a0)
    return g, Mc, bc, phiQ


if PART in ("v2", "all"):
    g, Mc, bc, phiQ = small(); phib = g.bvals(bc); op = V.operators(g, phib)
    P(f"V2 grid {g.nR} x {g.nz}; Poinc (normal rows injective): {V.poinc_check(op)}")
    phi, it, m = V.solve_aqual_var(g, Mc, bc, a0, phiQ)
    rng = np.random.default_rng(10)
    mp.mp.dps = 40
    dfB = lambda x: mp.diff(lambda s: s * s - 2 * s + 2 * mp.log(1 + s), x)
    K = mp.mpf(a0) ** 2 / (8 * mp.pi * mp.mpf(G))
    worst = worstM = wa = 0.0
    Bn = op["Bn"].tocoo(); Bt = op["Bt"].tocoo()
    for s_ in range(5):
        u = (phi * (1 + 1e-2 * rng.standard_normal(phi.shape))).ravel()
        ff = g.face_fields(u.reshape(g.nR, g.nz), phib, transverse=True)
        nH = np.concatenate([ff["Ri"][0].ravel(), ff["Ro"][0].ravel(), ff["zi"][0].ravel(), ff["zo"][0].ravel()])
        hH = np.concatenate([ff[k][1].ravel() for k in ("Ri", "Ro", "zi", "zo")])
        n, t, x, mu = V.pieces(op, u, a0, G)
        nf = op["nf_hlz"]; nF, tF = n, t; n, t = n[:nf], t[:nf]
        pa, pb = op["pa"][:nf], op["pb"][:nf]; nb = pb < 0
        vb = np.where(nb, 0.0, u[np.maximum(pb, 0)])
        vb[nb] = np.concatenate([np.asarray(phib["R"], float), np.asarray(phib["z"], float)])
        dinv = np.abs(op["Bn"][np.arange(nf), pa]).A1
        cond = 2.2e-16 * (np.abs(u[pa]) + np.abs(vb)) * dinv        # rounding of (phi_b - phi_a) / d
        cond_h = cond + 2.2e-16 * np.hypot(n, t) * 8 + 2.2e-16 * np.abs(t) * 8
        wa = max(wa, float(np.max(np.abs(n - nH) / cond)), float(np.max(np.abs(np.hypot(n, t) - hH) / cond_h)))
        # mpmath: dE/dg per face, then through B (exact float entries)
        dn = []; dt = []
        for i in range(len(nF)):
            nm, tm = mp.mpf(float(nF[i])), mp.mpf(float(tF[i])); gm = mp.sqrt(nm * nm + tm * tm)
            xm = gm / mp.mpf(a0)
            c = mp.mpf(float(op["w"][i])) * K * dfB(xm) / (mp.mpf(a0) * gm) if gm != 0 else mp.mpf(0)
            dn.append(c * nm); dt.append(c * tm)
        grm = [mp.mpf(float(v)) for v in Mc.ravel()]; scm = [abs(v) for v in grm]
        for B, dd in ((Bn, dn), (Bt, dt)):
            for r_, c_, v_ in zip(B.row, B.col, B.data):
                term = mp.mpf(float(v_)) * dd[r_]; grm[c_] += term; scm[c_] += abs(term)
        gr, sc = V.gradient(op, u, Mc.ravel(), a0, G)
        e = max(float(abs(mp.mpf(float(gr[i])) - grm[i]) / scm[i]) for i in range(len(u)))
        ffp = [C.mu(ff[k][1] / a0) for k in ("Ri", "Ro", "zi", "zo")]
        A, TRo, Tzo, _ = g.assemble(*ffp, np.ones(g.nR))
        rP = (A @ u + g.rhs_dir(TRo, Tzo, phib).ravel() - 4 * math.pi * G * Mc.ravel()) / (-4 * math.pi * G)
        eM = max(float(abs(mp.mpf(float(rP[i])) - grm[i]) / scm[i]) for i in range(len(u)))
        worst = max(worst, e); worstM = max(worstM, eM)
        P(f"  state {s_}: grad E identity {e:.2e}; Picard map (twin) {eM:.2e}")
    P(f"V2a (not frozen) face field = HLZ1 face_fields: max |diff| / rounding bound {wa:.2f} (line 10) -> {'PASS' if wa <= 10 else 'FAIL'}")
    P(f"V2 grad E = mpmath per-face derivative: max scaled {worst:.2e} (line 1e-12) -> {'PASS' if worst <= 1e-12 else 'FAIL'}")
    P(f"V2-M twin (HLZ1 Picard map): max scaled {worstM:.2e} -> {'FAILS as predicted' if worstM > 1e-12 else 'DOES NOT FAIL (twin did not bite)'}")
    P(f"V1 on this grid: its {it}, max r/line {m:.2e} -> {'PASS' if m <= 1 else 'FAIL'}")

if PART in ("v3", "all"):
    for tag, gr_ in (("A8 grid Plummer", "small"), ("HUD-size disc", "hud")):
        if gr_ == "small":
            g, Mc, bc, phiQ = small()
        else:
            g = C.Grid(dR=0.08, R_u=12.0, dz0=0.05, fmax=900.0, growth=1.05)
            rho = lambda R, z: 3e8 / (4 * math.pi * 2.0 ** 2 * 0.2) * np.exp(-R / 2.0) * np.exp(-np.abs(z) / 0.2)
            Mc = g.cell_mass(rho); Mt = 2 * float(Mc.sum()); bc = C.phi_law_point(Mt, a0)
            _, phiQ = C.solve_qumond(g, Mc, C.phi_newton_point(Mt), bc, a0)
        p1, i1, m1 = V.solve_aqual_var(g, Mc, bc, a0, phiQ)
        p2, i2, m2 = V.solve_aqual_var(g, Mc, bc, a0, 0.8 * phiQ)
        d = float(np.max(np.abs(p1 - p2)) / np.max(np.abs(p1)))
        P(f"V3 {tag} ({g.N} cells): its {i1}/{i2}, V1 r/line {m1:.2e}/{m2:.2e}; max |dphi|/|phi| {d:.2e} (line 1e-9) -> {'PASS' if d <= 1e-9 else 'FAIL'}")

if PART in ("v4", "all"):
    src = open(os.path.join(HERE, "..", "HLZ1_helmholtz_curl_term", "hlz1_run.py")).read()
    src = src[src.index("def solve_all("):src.index("def k0d(")]
    C.solve_aqual = V.solve_aqual_var
    ns = dict(C=C, np=np, math=math, sys=sys, STOP={"flag": False})
    exec(compile(src, "hlz1_run.py(solve_all..k0c)", "exec"), ns)
    for name in ("k0a", "k0b", "k0c"):
        r = ns[name]()
        mx = max(r["maxQ"], r["maxA"])
        P(f"V4 {name}: AQUAL (variational) max |err| {r['maxA']:.2e}, QUMOND {r['maxQ']:.2e}; its {r['its']}, V1 r/line {r['change']:.2e} -> {'PASS' if r['maxA'] < 1e-3 else 'FAIL'}")
open(os.path.join(HERE, f"drv1_a10_checks_{PART}.out"), "w").write("\n".join(out) + "\n")
