#!/usr/bin/env python3
"""STF1B addendum A2 (ADDENDUM_A2.md, 47edee9998): known answer K2c in the place of K2b.
(i) fixed-point residual of candidate M on every count; (ii) grid f = 2 on R_Lian_F_Lia|C-McKee|glob.

    STF1B_FEET=canonical|alt python3 -I -B stf1b_a2.py      -> stf1b_a2_<foot>.out, stf1b_a2_<foot>.json

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, importlib.util
sys.dont_write_bytecode = True
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("stf1b_ro", os.path.join(HERE, "stf1b.py"))
B = importlib.util.module_from_spec(spec); sys.modules["stf1b_ro"] = B; spec.loader.exec_module(B)
FOOT = os.environ.get("STF1B_FEET", "canonical"); S = B.S; G = B.G
LOG = []; T0 = time.time()
WORST = ("R_Lian_F_Lia", "C-McKee", "glob")


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def pk(gr, P):
    F = S.Field(gr, P); zs = np.linspace(0.0, 0.4, 801)
    p = float(np.trapz(-np.asarray(F(np.full_like(zs, B.R0), zs)[1]), zs))
    k = abs(float(np.asarray(F(np.array([B.R0]), np.array([0.35]))[1])[0])) / B.TWO_PI_G_PC2
    return p, k


def sc_grid(gr, rho, a0, l, maxit=400):
    """the frozen loop of stf1b.sc_2d (constant l, omega 1) on any ODF1 grid."""
    A1 = gr.matrix(np.ones_like(gr.Ar), np.ones(gr.nl), np.ones_like(gr.Al)); LUN = splu(A1.tocsc()); V = gr.V
    H = splu((sparse.diags(V.ravel()) - l * l * A1).tocsc())
    Mb = gr.cell_mass(rho); P = S.solve(gr, Mb, a0)["P"]; prev = pk(gr, P); sel = gr.rc < 40.0; gprev = np.hypot(*gr.cell_grads(P))
    for it in range(1, maxit + 1):
        mr, mro, ml = gr.face_mag(P)
        Mph = (gr.matrix(1 - B.mu(mr / a0), 1 - B.mu(mro / a0), 1 - B.mu(ml / a0)) @ P.ravel()).reshape(gr.nr, gr.nl) / (4 * math.pi * G)
        Ms = H.solve(Mph.ravel()).reshape(gr.nr, gr.nl) * V
        P = LUN.solve(4 * math.pi * G * (Mb + Ms).ravel()).reshape(gr.nr, gr.nl)
        now = pk(gr, P); gnow = np.hypot(*gr.cell_grads(P))
        dg = float(np.max(np.abs(gnow - gprev)[sel] / np.maximum(gnow[sel], 1e-300)))
        d = max(abs(now[0] / prev[0] - 1), abs(now[1] / prev[1] - 1)); prev, gprev = now, gnow
        if d < 1e-5 and dg < 1e-4 and it >= 3:
            break
    return now, it, Mb


def main():
    foot = FOOT; a0 = B.A0F[foot]
    say(f"STF1B A2 ({foot}); addendum 47edee9998")
    frz = {e["case"]: e for e in json.load(open(os.path.join(HERE, f"stf1b_results_{foot}.json")))["sun"][foot]["rows"]}
    mods = B.T.models(); res = []; R = dict(foot=foot)
    for key in mods:
        case = "|".join(key); Mb = B.GR.cell_mass(mods[key]); P0 = B.S.solve(B.GR, Mb, a0)["P"]
        l = B.LMW * math.sqrt(4 * math.pi * Mb.sum() / B.MMW); o = B.sc_2d(Mb, P0, a0, l=l)
        p1, k1 = B.phi400(o["P"]), B.kz(o["P"])
        o2 = B.sc_2d(Mb, o["P"], a0, l=l, first_only=True); p2, k2 = B.phi400(o2["P"]), B.kz(o2["P"])
        r = max(abs(p2 / p1 - 1), abs(k2 / k1 - 1)); fm = frz[case]["M"]
        res.append(r)
        say(f"   {case:26s} M {p1:6.1f} {k1:5.2f} (frozen {fm[0]:6.1f} {fm[1]:5.2f}); one more iterate {p2:6.1f} {k2:5.2f}: residual {r:.1e}")
    ri = max(res) < 1e-4
    say(f"   K2c (i) fixed-point residual, largest {max(res):.1e} (line 1e-4): {'PASS' if ri else 'FAIL'}")
    gr2 = S.SphGrid(2); rho = mods[WORST]; l = B.LMW * math.sqrt(4 * math.pi * B.GR.cell_mass(rho).sum() / B.MMW)
    (p1, k1), it1, _ = sc_grid(B.GR, rho, a0, l); (p2, k2), it2, _ = sc_grid(gr2, rho, a0, l)
    d = max(abs(p2 / p1 - 1), abs(k2 / k1 - 1)); rii = d <= 5e-3
    say(f"   K2c (ii) grid on {'|'.join(WORST)}, l {l:.3f}: f = 1 {p1:.2f} {k1:.3f} ({it1} it); f = 2 ({gr2.desc()}) {p2:.2f} {k2:.3f} ({it2} it): "
        f"{d:.4f} (line 0.005): {'PASS' if rii else 'FAIL'}")
    R.update(resid=max(res), grid=dict(f1=(p1, k1), f2=(p2, k2), d=d), K2c=bool(ri and rii))
    say(f"   K2c: {'PASS' if R['K2c'] else 'FAIL'}; run time {time.time() - T0:.0f} s")
    json.dump(R, open(os.path.join(HERE, f"stf1b_a2_{foot}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"stf1b_a2_{foot}.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
