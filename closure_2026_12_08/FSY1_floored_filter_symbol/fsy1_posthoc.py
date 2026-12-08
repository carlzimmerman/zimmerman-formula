#!/usr/bin/env python3
"""FSY1 POST HOC (written after the frozen numbers were seen; no word): the planets with SFA1's phantom treated as the
nonlinear functional it is.

Phi = phi_N + F_eta Phi_ph[F_eta phi_N]. At the planets the inner field is g_in = eta g_Sun + (1 - eta) G g_Sun + g_e,
where (1 - eta) G g_Sun is negligible inside ell (the Gaussian-smoothed Sun's field at r << ell is about (r/ell)^3 of
g_Sun). The outer F_eta = eta + (1 - eta) G. Its eta piece gives the planets eta x the angle-averaged radial phantom
field <(nu(|g_in|/a0) - 1) g_in . r^>. Its (1 - eta) G piece is a smoothed positive phantom density; it is taken as
(1 - eta)^2 x SFA1's GA value (the eta = 0 limit, from fsy1.json). That is a lower bound in magnitude when every piece
points inward, as all of them do here. So the eta_P found is an UPPER bound on the floor the planets allow.

  python3 -I -B fsy1_posthoc.py   -> fsy1_posthoc.json, fsy1_posthoc.out
"""
import json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "fsy1.json")))
G, MS, AU = 6.6743e-11, 1.98892e30, 1.495978707e11
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; GE = 2.32e-10
nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / y)
mu, wq = np.polynomial.legendre.leggauss(200)
out, res = [], {}
def P(s): print(s); out.append(s)
P("FSY1 POST HOC (no word): nonlinear phantom of the floored inner field; eta_P is an upper bound")
for f, a0 in A0.items():
    L = R["lanes"][f]; Bk = L["brackets"]; etas = [g["eta"] for g in L["grid"]]
    rows = []
    for eta in etas:
        if eta == 0: continue
        rat = {}
        for nm, b in Bk.items():
            r = {"Earth": 1.0, "Mars": 1.524, "Saturn": 9.58}[nm] * AU; gs = G * MS / r ** 2
            gx = -eta * gs + GE * mu; gy = GE * np.sqrt(1 - mu ** 2)              # radial axis along the field; g_e at angle
            gm = np.hypot(gx, gy); ph_r = (nu(gm / a0) - 1) * gx                       # radial component (negative = inward)
            inner = -0.5 * float(np.sum(wq * ph_r))                                    # angle average, inward positive
            a = eta * inner + (1 - eta) ** 2 * b["GmG"]
            rat[nm] = a / b["line"]
        rows.append(dict(eta=eta, planets=rat, ok=max(rat.values()) <= 1))
    okp = [x["eta"] for x in rows if x["ok"] and x["eta"] < 1]
    eP = max(okp) if okp else None; eH = L["eta_H"]
    res[f] = dict(rows=rows, eta_P_upper=eP, eta_H=eH, window=bool(eP and eH and eP >= eH),
                  shortfall_dex=(math.log10(eH / eP) if (eP and eH and eP < eH) else None))
    P(f"[{f}] eta_P (upper bound) {eP:.3e}; eta_H {eH:.3e}; reading: {'A FLOOR WINDOW' if res[f]['window'] else 'NO FLOOR WINDOW'}"
      + (f", short by {res[f]['shortfall_dex']:.2f} dex" if res[f]['shortfall_dex'] else ""))
    for x in rows:
        if x["eta"] in (1e-7, eP) or abs(math.log10(x["eta"]) - math.log10(eH)) < 1e-9:
            P(f"    eta {x['eta']:.3e}: " + ", ".join(f"{k} {v:.3f}" for k, v in x["planets"].items()))
json.dump(res, open(os.path.join(HERE, "fsy1_posthoc.json"), "w"), indent=1)
open(os.path.join(HERE, "fsy1_posthoc.out"), "w").write("\n".join(out) + "\n")
