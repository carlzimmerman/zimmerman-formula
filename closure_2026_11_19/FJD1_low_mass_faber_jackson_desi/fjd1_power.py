#!/usr/bin/env python3
"""FJD1 power check (no data): how far the law's fibre dispersion sits from Newton's (stars only) for low-mass
quiescent galaxies seen by a DESI fibre, and the Newtonian acceleration at the fibre radius in units of a0.

Uses EUC5's Jeans machinery and EUC1's law code unchanged (law S headline, B beside), footings as in EUC1.
  python3 -I fjd1_power.py --repo <repo root> --out <dir>
"""
import argparse, json, math, os, sys
sys.dont_write_bytecode = True
import numpy as np

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--repo", required=True); ap.add_argument("--out", required=True); a = ap.parse_args()
    L12 = os.path.join(a.repo, "closure_2026_11_12")
    sys.path.insert(0, os.path.join(L12, "EUC5_dynamical_boost")); sys.path.insert(0, os.path.join(L12, "EUC1_eclipse_saturation_ceiling"))
    import euc5 as D
    E = D.E
    out = []
    def P(s=""): print(s, flush=True); out.append(s)
    P("FJD1 power check (no data read). Footings %s; law S headline (B beside); Newton = a0 -> 1e-30." % E.FOOT)
    P("Fibre radius 0.75 arcsec, seeing FWHM 1.1 arcsec (bracket 0.9 / 1.5), beta = 0, Sersic stars, no halo, no gas.")
    P("dlogsig = log10(sigma_law / sigma_Newton) at the same stellar mass; gN_fib = Newtonian g at R = 0.75 arcsec (3D r) / a0(canonical).")
    res = []
    for z in (0.03, 0.05, 0.08):
        DA = float(E.EUCLID.DA(z)); kpc_as = DA * E.ARCSEC / E.KPC
        P("\nz = %.2f   (%.3f kpc per arcsec; fibre radius %.2f kpc)" % (z, kpc_as, 0.75 * kpc_as))
        P("  logM*   Re/kpc  n    gN_fib/a0  sigN   sig_S(can)  dlog_S(can) dlog_S(alt) dlog_B(can)  [seeing 0.9 / 1.5: dlog_S(can)]")
        for lm in (9.0, 9.5, 10.0, 10.3, 11.0):
            for Re_k in (0.8, 1.5, 3.0):
                for n in (1.5, 4.0):
                    M = 10 ** lm * E.MSUN; Re = Re_k * E.KPC
                    rf = 0.75 * kpc_as * E.KPC
                    gN = E.G * M * float(E.M3D_frac(rf, Re, n)) / rf ** 2
                    def sig(a0, law="S", fwhm=1.1):
                        return float(D.sig_of_B(M, Re, n, DA, a0, law, 0.0, 0.75, fwhm, logB=np.array([0.0]))[0]) / 1e3
                    sN = sig(1e-30); sSc = sig(E.FOOT["canonical"]); sSa = sig(E.FOOT["alt"]); sBc = sig(E.FOOT["canonical"], "B")
                    s09 = math.log10(sig(E.FOOT["canonical"], fwhm=0.9) / sig(1e-30, fwhm=0.9))
                    s15 = math.log10(sig(E.FOOT["canonical"], fwhm=1.5) / sig(1e-30, fwhm=1.5))
                    row = dict(z=z, lm=lm, Re=Re_k, n=n, gN_over_a0=gN / E.FOOT["canonical"], sigN=sN, sigS_can=sSc,
                               dS_can=math.log10(sSc / sN), dS_alt=math.log10(sSa / sN), dB_can=math.log10(sBc / sN), dS_can_09=s09, dS_can_15=s15)
                    res.append(row)
                    P("  %5.1f  %5.1f  %3.1f  %8.2f  %6.1f  %7.1f     %+.3f      %+.3f      %+.3f       [%+.3f / %+.3f]"
                      % (lm, Re_k, n, row["gN_over_a0"], sN, sSc, row["dS_can"], row["dS_alt"], row["dB_can"], s09, s15))
    # ---------------------------------------------------------------- the power gate (FROZEN_CRITERIA.md section 2)
    FLOORS = (60.0, 50.0)            # km/s, headline and bracket
    D_ABS = 0.125                    # dex in log sigma: half the 0.25 dex mass-scale offset, under Newton
    OFF = 15.9                       # km/s, catalogue minus pPXF at z < 0.1, additive, unexplained (record)
    P("\n[power gate]  absolute: sigma_N >= floor AND dlog_S >= %.3f;  slope (self-calibrated at log M* 11): sigma_N >= floor AND"
      " (dlog_S - dlog_S at 11) > (spurious slope of a +%.1f km/s additive offset between the two sigma_N)" % (D_ABS, OFF))
    G = {}
    for F in FLOORS:
        for nm, key in (("canonical", "dS_can"), ("alt", "dS_alt")):
            nabs = nslp = nres = 0; best_abs = best_slp = (-9, None)
            for r in res:
                if r["lm"] >= 11.0 or r["sigN"] < F: continue
                nres += 1
                ref = [q for q in res if q["lm"] == 11.0 and q["z"] == r["z"] and q["Re"] == r["Re"] and q["n"] == r["n"]][0]
                sig_slope = r[key] - ref[key]
                sys_slope = math.log10((r["sigN"] + OFF) / r["sigN"]) - math.log10((ref["sigN"] + OFF) / ref["sigN"])
                if r[key] >= D_ABS: nabs += 1
                if sig_slope > sys_slope: nslp += 1
                if r[key] > best_abs[0]: best_abs = (r[key], r)
                if sig_slope - sys_slope > best_slp[0]: best_slp = (sig_slope - sys_slope, r, sig_slope, sys_slope)
            G["%s_floor%d" % (nm, F)] = dict(cells_resolved=nres, cells_abs_power=nabs, cells_slope_power=nslp)
            P("  floor %2.0f km/s, %-9s: resolved cells (log M* < 11) %2d; with absolute power %d (largest dlog %+.3f at log M* %.1f, Re %.1f, n %.1f, z %.2f);"
              " with slope power %d (best signal - offset slope %+.3f: %+.3f vs %+.3f at log M* %.1f, Re %.1f, n %.1f, z %.2f)"
              % (F, nm, nres, nabs, best_abs[0], best_abs[1]["lm"], best_abs[1]["Re"], best_abs[1]["n"], best_abs[1]["z"],
                 nslp, best_slp[0], best_slp[2], best_slp[3], best_slp[1]["lm"], best_slp[1]["Re"], best_slp[1]["n"], best_slp[1]["z"]))
    power = any(v["cells_abs_power"] + v["cells_slope_power"] > 0 for k, v in G.items() if k.endswith("floor60"))
    P("  POWER (headline floor 60 km/s, either footing): %s" % ("YES" if power else "NO -> FJD1 is NOT EVALUABLE (NO POWER); no graded dispersion is read"))
    res.append(dict(gate=G, power=power))
    os.makedirs(a.out, exist_ok=True)
    open(os.path.join(a.out, "fjd1_power.out"), "w").write("\n".join(out) + "\n")
    json.dump(res, open(os.path.join(a.out, "fjd1_power.json"), "w"), indent=1)

if __name__ == "__main__":
    main()
