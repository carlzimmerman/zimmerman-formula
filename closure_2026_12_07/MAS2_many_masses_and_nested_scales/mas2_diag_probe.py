#!/usr/bin/env python3
"""MAS2 diagnosis 2 (POST RESULT, not graded): (P1) the quadrature's inner-cutoff ladder at Q3's peak (MAS1 E0 best);
(P2) the 'member picture': near a member j at eps << d << spacing, P F ~ F_j + C_j with F_j = -a0 r_hat (a gradient),
so the local sup is a0 + |C_j|. C_j is read as the mean of P F(x_j + d u) - F_j over +-u on 3 axes (d = 1 eps), and the
predicted peak a0 + |C_j| is checked directly at x_j - 2 eps C_hat_j. Run on the pair hierarchies (D 1-3, both lambda)
and MAS1 E0 best, with the frozen cutoff (1e-3 x min spacing) and a refined one (1e-5 x min eps). Adopts nothing."""
import json, os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
import mas2
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

def q_ref(pos, eps, per_dec=20, ndir=2000):
    rmax = 1e3 * max(2.0, np.ptp(pos, 0).max()) if len(pos) > 1 else 2e3
    return mas2.Quad(1e-5 * float(np.min(eps)), rmax, per_dec, ndir)

def Fown(x, p, mj, ej):
    d = x - p; r2 = d @ d; g = mj * math.sqrt(r2) / (r2 + ej * ej) ** 1.5
    return -mas2.mas1.f_law(g) / g * mj / (r2 + ej * ej) ** 1.5 * d

D1 = json.load(open(os.path.join(HERE, "..", "MAS1_mass_arrangement_search", "mas1_d1.json")))
c = D1["E0"]["cfg"]; mpos = np.array(c["pos"]); mm = np.array(c["m"]); meps = np.array(c["eps"])
J3 = json.load(open(os.path.join(HERE, "mas2_B_pair_0.1.json")))["Q3"]; x3 = np.array(J3["at"])
P("(P1) Q3 peak", np.round(x3, 5).tolist(), f"frozen run read {J3['A_quad']:.4f}; distance to member 0 {np.linalg.norm(x3 - mpos[0]):.2e}")
for rmin in (4e-4, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8):
    v = np.linalg.norm(mas2.Quad(rmin, 2e3, 20, 2000).extra(x3, mpos, mm, meps)); P(f"   rmin {rmin:.0e}: |extra| = {v:.4f}")
qf = mas2.quads(mpos, 1.0); P(f"   frozen quads(): rmin {math.exp(qf.lr[0]) / 10 ** (0.5 / 20):.2e}, |extra| = {np.linalg.norm(qf.extra(x3, mpos, mm, meps)):.4f}")

def member_picture(label, pos, m, eps, which=None):
    q = q_ref(pos, eps); qfz = mas2.quads(pos, 1.0)
    rows = []
    for j in (range(len(pos)) if which is None else which):
        e = eps[j]; Cs = []
        for ax in np.eye(3):
            for sgn in (1, -1):
                x = pos[j] + sgn * e * ax
                Cs.append(q.extra(x, pos, m, eps) - Fown(x, pos[j], m[j], e))
        C = np.mean(Cs, 0); spread = max(np.linalg.norm(cc - C) for cc in Cs)
        xp = pos[j] - 2 * e * C / np.linalg.norm(C)
        direct = np.linalg.norm(q.extra(xp, pos, m, eps)); frz = np.linalg.norm(qfz.extra(xp, pos, m, eps))
        rows.append((j, 1 + np.linalg.norm(C), direct, frz, spread))
    best = max(rows, key=lambda r: r[2])
    P(f"  {label}: N {len(pos)}; best member {best[0]}: 1+|C| = {best[1]:.4f}, direct (refined) {best[2]:.4f}, frozen cutoff {best[3]:.4f}, C spread over 6 pts {best[4]:.4f}")
    return best

P("(P2) member picture")
member_picture("MAS1 E0 best", mpos, mm, meps)
for lam in (0.1, 0.03):
    for D in (1, 2, 3):
        pos, m, eps, size = mas2.hierarchy(np.array([[0, 0, -.5], [0, 0, .5]]), np.array([1.0, 1.0]), lam, D, 1e4)
        member_picture(f"pair lambda {lam} D {D}", pos, m, eps)
json.dump({"lines": out}, open(os.path.join(HERE, "mas2_diag_probe.json"), "w"), indent=1)
open(os.path.join(HERE, "mas2_diag_probe.out"), "w").write("\n".join(out) + "\n")
