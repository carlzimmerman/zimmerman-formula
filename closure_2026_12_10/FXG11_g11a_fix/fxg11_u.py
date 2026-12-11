"""FXG11 Model U, importable read-only (numpy only, no side effects on import beyond reading one committed npz lazily).

Model U (AMENDMENT_A2_CRITERIA.md): every body's cold charge is the law's own phantom mass out to turnaround, then flat:
    C_U(x) = Mph(min(x, x_ta)),  Mph(x) = sqrt(1/4 + x^2) - 1/2,  x = r / r_M,  r_M = sqrt(G M_b / a0).
Units: masses in Msun, radii in Mpc. Footings "canonical" (a0 = 9.3603e-11) and "alt" (1.1312e-10 m s^-2), never pooled.

Functions
- mph(x)                                   the law's phantom mass in units of M_b
- r_M_mpc(Mb, foot)                        r_M in Mpc
- node(Mb, foot, z=0.3, variant="c")       the record's RGK1 node (nearest log M_b, nearest z; as ISO1's node()), with
                                           in_grid = False when log M_b is outside the grid (7.0-13.0)
- u_share_node(Mb, foot, z=0.3)            Mph(x_ta) / X from the node (galaxy regions; X = region charge per lens M_b)
- u_share_scaled(Mb, foot)                 the same with x_ta = x_ta(bin 1 node) (M_b / M_b,1)^(-1/6) (no grid; Lean
                                           FXG11.xta_exponent), the form fxg11_a2.py's budget uses
- u_cold_over_record_from_rta(Mbt, rta_mpc, foot, share=5.41)
                                           for a system whose baryons inside r_ta are Mbt and whose record cold charge
                                           is share x Mbt (the counted-once cluster chain): Mph(r_ta / r_M) / share
- C_U(r_mpc, Mb, rta_mpc, foot)            the enclosed U cold charge in units of M_b at radius r
Adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."""
import math, os
import numpy as np

G_SI = 6.67430e-11; MSUN = 1.98847e30; MPC = 3.0856775814913673e22
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
_HERE = os.path.dirname(os.path.abspath(__file__))
_RGK = os.path.join(_HERE, "..", "..", "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule", "rgk1_layout.npz")
_C = {}
LG_BIN1 = 10.223403                     # G11a bin 1's lens log M_b (lmG_med + 0.095 + fe * FIMF), as fxg11_a1 prints

def mph(x):
    x = np.asarray(x, float); return np.sqrt(0.25 + x * x) - 0.5

def r_M_mpc(Mb, foot):
    return np.sqrt(G_SI * np.asarray(Mb, float) * MSUN / A0[foot]) / MPC

def _grid():
    if "L" not in _C:
        L = np.load(_RGK); _C["L"] = {k: np.array(L[k]) for k in ("LMG", "ZG", "X", "xta", "xset", "mode")}
        _C["foots"] = [str(x) for x in L["foots"]]; _C["vars"] = [str(x) for x in L["variants"]]
    return _C["L"]

def node(Mb, foot, z=0.3, variant="c"):
    L = _grid(); lg = math.log10(Mb)
    i = int(np.argmin(np.abs(L["LMG"] - lg))); j = int(np.argmin(np.abs(L["ZG"] - z)))
    fi, vi = _C["foots"].index(foot), _C["vars"].index(variant)
    out = {k: float(L[k][fi, vi, i, j]) for k in ("X", "xta", "xset", "mode")}
    out.update(lg_node=float(L["LMG"][i]), z_node=float(L["ZG"][j]), in_grid=bool(L["LMG"][0] - 0.025 <= lg <= L["LMG"][-1] + 0.025))
    return out

def u_share_node(Mb, foot, z=0.3):
    p = node(Mb, foot, z); return float(mph(p["xta"])) / p["X"], p

def u_share_scaled(Mb, foot):
    p1 = node(10 ** LG_BIN1, foot); xta = p1["xta"] * (np.asarray(Mb, float) / 10 ** LG_BIN1) ** (-1.0 / 6.0)
    return mph(xta) / p1["X"]

def u_cold_over_record_from_rta(Mbt, rta_mpc, foot, share=5.41):
    return mph(np.asarray(rta_mpc, float) / r_M_mpc(Mbt, foot)) / share

def C_U(r_mpc, Mb, rta_mpc, foot):
    rM = r_M_mpc(Mb, foot); return mph(np.minimum(np.asarray(r_mpc, float), rta_mpc) / rM)
