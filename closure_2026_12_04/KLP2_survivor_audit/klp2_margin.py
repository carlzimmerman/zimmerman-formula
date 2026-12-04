#!/usr/bin/env python3
"""KLP2 gate 1 (margin): KLP1's Question C programme re-solved with the G1 line and every G3 line (Mars, Saturn; monopole
and tide) at `mult` of the line, same 41-point y_e grid, D3 coefficients, D2 projection check (FROZEN_CRITERIA section 2.1).
The optimum kernel is then read in the engine's conventions by KLP1's audit route (klp1_audit.audit, read-only), with the
tide recomputed from the exact band |Q2| (klp1_audit uses the engine's KT7 quadrature for the tide, which D3 found unsafe).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import math

import numpy as np

import klp2_common as K

C, LP = K.C, K.LP
_RESP = {}


def resp(foot):
    if foot not in _RESP:
        _RESP[foot] = K.resp(foot)
    return _RESP[foot]


def build_margin(R, ye, cls, t, mult):
    L = LP.build(R, ye, cls, "C", t=t, g1_mult=mult)
    if L is None:
        return None
    k0 = 2 * (L["n"] - 1)                     # monotone and (y nu)' rows first, then G1 (2), monopoles (4), tides (4)
    assert abs(L["b_ub"][k0] - mult) < 1e-15 and abs(L["b_ub"][k0 + 1] - mult) < 1e-15
    assert np.all(np.abs(L["b_ub"][k0 + 2:k0 + 10] - 1.0) < 1e-15)
    L["b_ub"] = L["b_ub"].copy(); L["b_ub"][k0 + 2:k0 + 10] *= mult
    return L


def solve_C(foot, cls, t, mult, npts=41):
    R = resp(foot)
    lo, hi = LP.ye_band_interval(R.eta, t)
    best = None; nfeas = 0; nver = 0; prof = []
    for ye in np.geomspace(lo, hi, npts):
        L = build_margin(R, ye, cls, t, mult)
        if L is None:
            prof.append((float(ye), None)); continue
        s = LP.solve(L)
        if s["status"] == 99:
            nver += 1
        ok = s["status"] == 0
        prof.append((float(ye), s["obj"] if ok else None))
        if ok:
            nfeas += 1
            if best is None or s["obj"] > best[1]["obj"]:
                best = (L, s)
    R.save()
    if best is None:
        return dict(feasible=False, n_feasible=0, not_verified=nver, profile=prof)
    L, s = best
    n = L["n"]; x = s["x"][:n]
    # lane-convention ratios of the projected optimum
    k0 = 2 * (n - 1)
    lane = dict(Q2=float(abs(L["A_ub"][k0, :n] @ x)), mars_mono=float(abs(L["A_ub"][k0 + 2, :n] @ x)),
                sat_mono=float(abs(L["A_ub"][k0 + 4, :n] @ x)), mars_tide=float(abs(L["A_ub"][k0 + 6, :n] @ x)),
                sat_tide=float(abs(L["A_ub"][k0 + 8, :n] @ x)))
    return dict(feasible=True, n_feasible=nfeas, not_verified=nver, ye=float(L["ye"]), maxP=float(s["obj"]),
                worst=float(s["worst"]), x=x.tolist(), lane=lane, profile=prof)


def engine_read(label, v, foot):
    """klp1_audit.audit (engine conventions) plus the tide from the exact band |Q2|."""
    import klp1_audit as AU
    row = AU.audit(label, list(v), foot, False)
    out = dict(Q2_band=row["Q2_band"], Q2_KT7=row["Q2_KT7"], gamma_v=row["gamma_v_pipeline"], gamma_spread=row["gamma_v_spread"],
               gamma_each=row.get("gamma_each"))
    g3 = {}
    for nm, R_, B_ in (("Mars", C.R_MARS, C.B_MARS), ("Saturn", C.R_SAT, C.B_SAT)):
        mono = row["G3"][nm][0]
        tide_band = (2 / 3) * row["Q2_band"] * C.PARK * R_ / B_
        g3[nm] = dict(mono=mono, tide_band=tide_band, tide_kt7=row["G3"][nm][1])
    out["G3"] = g3
    out["G1_pass"] = bool(row["Q2_band"] <= 1.0 + 1e-6)
    out["G3_pass"] = bool(all(max(d["mono"], d["tide_band"]) <= 1.0 for d in g3.values()))
    return out
