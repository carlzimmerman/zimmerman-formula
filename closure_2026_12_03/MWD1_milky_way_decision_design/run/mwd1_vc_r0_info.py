#!/usr/bin/env python3
"""MWD1 DEPARTURES D4: the information row V_c(R0), at no weight. Written before --curve ran (D4 committed alone first).

Reads run/curve.json, run/brackets.json and run/g2_dr4.json (all written by mwd1_run.py) and prints:
  - V_c(R0) = linear interpolation in R of V between the two bins whose mean R bracket R0;
  - its statistical error from sigma_rand (Amendment A1.5), interpolated with the same weights (that treats the two
    bins' errors as fully correlated, the larger reading);
  - five systematic half-ranges at the same R0, each from its pair's own R and V (cross term, wedge, HNU, v_y +-3,
    h 16 / 84 %, distances x 1.02 / 0.98), and their quadrature;
  - the same at R0 = 8.122 and 8.275 kpc from the frozen coherent R0 runs (v_y scaled to keep v_y / R0);
  - V_c^2 / R0 in m/s^2 (1 kpc = 3.0857e19 m) and v_y,sun - V_c(R0).
No gate, cut, bin, error, scorer input or word reads this. It grades no model. Adopts nothing.
"""
import importlib.util, json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("mwd1_run", os.path.join(HERE, "mwd1_run.py"))
M = importlib.util.module_from_spec(spec); argv = sys.argv; sys.argv = [argv[0]]; spec.loader.exec_module(M); sys.argv = argv

KPC_M = 3.0857e19
PAIRS_B2B = dict(cross=("cross0", "crossM"), wedge=("wedge15", "wedge45"), hnu=("hnu2.5", "hnu3.5"))
PAIRS_COH = dict(vy=("vy+3", "vy-3"), h=("h16", "h84"), dist=("dist1.02", "dist0.98"))
F = lambda x: np.array([np.nan if v is None else v for v in x], dtype=float)


def at(R, V, r0):
    """Linear interpolation between the two bins (finite V) whose mean R bracket r0; returns (value, i, j, wi, wj)."""
    ok = np.where(np.isfinite(R) & np.isfinite(V))[0]
    Ro = R[ok]
    k = int(np.searchsorted(Ro, r0))
    if k == 0 or k == Ro.size:
        raise SystemExit(f"R0 {r0} is not bracketed by two bins")
    i, j = ok[k - 1], ok[k]
    wj = (r0 - R[i]) / (R[j] - R[i]); wi = 1.0 - wj
    return wi * V[i] + wj * V[j], i, j, wi, wj


def main():
    P = M.Log("vc_r0_info"); M.header(P, "information row V_c(R0) (DEPARTURES D4; no weight)")
    cur = json.load(open(os.path.join(M.OUT, "curve.json"))); B = json.load(open(os.path.join(M.OUT, "brackets.json")))
    g2 = json.load(open(os.path.join(M.OUT, "g2_dr4.json")))
    R, V, hb = F(cur["R"]), F(cur["V"]), F(cur["half"])
    look = M.smock_lookup(g2["sigma_mock"]); sr = np.maximum(hb, look(cur["edges"], R) * V)
    var = B["variants"]
    rows = {}
    for r0, src in ((M.R0, None), (8.122, "R0_8.122"), (8.275, "R0_8.275")):
        Rp, Vp = (R, V) if src is None else (F(var[src]["R"]), F(var[src]["V"]))
        vc, i, j, wi, wj = at(Rp, Vp, r0)
        stat = wi * sr[i] + wj * sr[j]
        stat_q = math.hypot(wi * sr[i], wj * sr[j])
        halves = {}
        for g, (a, b) in {**PAIRS_B2B, **PAIRS_COH}.items():
            va = at(F(var[a]["R"]), F(var[a]["V"]), M.R0)[0]; vb = at(F(var[b]["R"]), F(var[b]["V"]), M.R0)[0]
            halves[g] = 0.5 * abs(va - vb)
        syst = math.sqrt(sum(v * v for v in halves.values()))
        vy = M.VSUN[1] * r0 / M.R0
        acc = (vc * 1e3) ** 2 / (r0 * KPC_M)
        d_stat, d_sys = 2 * vc * stat * 1e6 / (r0 * KPC_M), 2 * vc * syst * 1e6 / (r0 * KPC_M)
        rows[f"{r0:.3f}"] = dict(R0_kpc=r0, frame=("scored frame" if src is None else f"coherent run {src}"), bins=[int(i), int(j)],
                                 bin_R=[float(Rp[i]), float(Rp[j])], weights=[wi, wj], Vc=vc, stat=stat, stat_quadrature=stat_q,
                                 syst=syst, syst_halves=halves, vy_sun=vy, vy_minus_Vc=vy - vc, Vc2_over_R0=acc, Vc2_over_R0_stat=d_stat,
                                 Vc2_over_R0_syst=d_sys, N_bins=[float(cur["N"][i]), float(cur["N"][j])])
        P(f"R0 {r0:.3f} kpc ({rows[f'{r0:.3f}']['frame']}): bins at R {Rp[i]:.3f} / {Rp[j]:.3f} kpc (weights {wi:.3f} / {wj:.3f}; N {int(cur['N'][i])} / {int(cur['N'][j])})")
        P(f"  V_c(R0) = {vc:.2f} +- {stat:.2f} (stat; {stat_q:.2f} if the two bins are independent) +- {syst:.2f} (syst) km/s")
        P("  systematic half-ranges at R0 8.178 (km/s): " + ", ".join(f"{g} {v:.2f}" for g, v in halves.items())
          + ("" if src is None else "  [the brackets were run in the scored frame only; they are carried over]"))
        P(f"  V_c^2 / R0 = {acc:.4e} +- {d_stat:.2e} (stat) +- {d_sys:.2e} (syst) m/s^2")
        P(f"  frame v_y,sun = {vy:.2f} km/s; v_y,sun - V_c(R0) = {vy - vc:+.2f} km/s (the part the DR4 stars measure; V_c(R0) moves one-for-one with v_y)")
    P("Assumptions: axisymmetry; steady state; section 4's asymmetric-drift terms (HNU 3 kpc, h fitted, spherical-alignment"
      " cross term), each bracketed above. Information, at no weight (D4); grades no model; changes no label.")
    P.write(dict(rows=rows, note="DEPARTURES D4; information at no weight; V_c(R0) rests on the frame's v_y (SB1's frame, Sgr A* based)"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
