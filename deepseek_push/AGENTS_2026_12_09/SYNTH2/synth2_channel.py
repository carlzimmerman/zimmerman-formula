#!/usr/bin/env python3
"""
SYNTH2 part 2 -- the factor-2 (channel-count) ledger and the data-row arithmetic.

(1) kappa = 1/N: the channel count of the cold order parameter.  N integer vs the two
    measured kappa; the horizon value 0.461; the alt footing's 0.602; the audit's
    independence test (kappa -> 0.4 must break the derivation).
(2) G10c: the one-sided face-on inclination arithmetic (log g = 2 log sin i).
(3) The healing length as a candidate derivation of the screen scale L*.
(4) The G2 phase-key target (the cold-cancel numbers 0.343 / 0.255 x Park).
(5) The tally arithmetic under the synthesis.

Inputs are cited inline; measured kappa = BTFR 0.465 +- 0.076 and distance-free
0.551 +- 0.043 (kappa_closure/README.md).  G10c numbers from RTG10 RESULT.md.
No network.  Writes synth2_channel.json.
"""
import json, math
import numpy as np

OUT = {}
def P(*a): print(*a, flush=True)

C = 2.99792458e8
G = 6.67430e-11
HBAR = 1.054571817e-34
MSUN = 1.989e30
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}      # m/s^2, CLOSURE_SHEET
KAPPA_FOOT = {"canonical": 0.5, "alt": 0.602}

P("=" * 100)
P("1. THE FACTOR 2: kappa = 1/N, the cold order parameter's channel count")
P("=" * 100)
# measured kappa (kappa_closure/README.md, 'measured kappa')
MEAS = {"BTFR": (0.465, 0.076), "distance-free": (0.551, 0.043)}
P("  the horizon route: kappa = sqrt(8 pi/3)/(2 pi) = %.6f" % (math.sqrt(8*math.pi/3)/(2*math.pi)))
P("  the same scale with a discrete channel count N: a0 = c sqrt(G rho_Lambda)/N  ->  kappa = 1/N")
rows = []
for N in range(1, 7):
    kap = 1.0 / N
    pulls = {k: (kap - m) / s for k, (m, s) in MEAS.items()}
    chi2 = sum(p ** 2 for p in pulls.values())
    rows.append({"N": N, "kappa": kap, "pulls": pulls, "chi2_two_measurements": chi2})
    P(f"    N = {N}: kappa = {kap:.4f}   pulls " +
      ", ".join(f"{k} {v:+.2f} sigma" for k, v in pulls.items()) + f"   chi2 = {chi2:.2f}")
best = min(rows, key=lambda r: r["chi2_two_measurements"])
P(f"  best integer: N = {best['N']} (kappa = {best['kappa']}), chi2 = {best['chi2_two_measurements']:.2f}"
  f" for 2 measurements")
# the horizon value and the alt footing, in the same N language
for name, kap in (("horizon 2pi", math.sqrt(8*math.pi/3)/(2*math.pi)), ("alt footing", 0.602),
                  ("zero-trace nuRAR K_B=0", 2 * math.pi / (2 * 0.45 * math.pi) * math.pi)):
    P(f"  {name:22s}: kappa = {kap:.4f}  ->  N = 1/kappa = {1/kap:.4f} "
      f"({'integer' if abs(1/kap - round(1/kap)) < 1e-9 else 'NOT an integer'})")
OUT["N_count"] = {"rows": rows, "best_integer": best, "horizon": math.sqrt(8*math.pi/3)/(2*math.pi),
                  "horizon_N": 1/(math.sqrt(8*math.pi/3)/(2*math.pi)),
                  "alt_N": 1/0.602}

# the audit's independence test: change the law's kappa to 0.4 -> N must be an integer
P("  audit independence test (change the law's kappa; the derivation must fail or move):")
for kap in (0.5, 0.461, 0.4, 0.602, 0.326, 0.564):
    Nreq = 1.0 / kap
    ok = abs(Nreq - round(Nreq)) < 1e-9
    P(f"    kappa = {kap:.3f} -> N = {Nreq:.3f}  {'INTEGER, derivation lives' if ok else 'not an integer, derivation FAILS'}")
OUT["independence_test"] = {str(k): {"N": 1/k, "integer": abs(1/k - round(1/k)) < 1e-9}
                            for k in (0.5, 0.461, 0.4, 0.602, 0.326, 0.564)}

P("=" * 100)
P("2. G10c: the one-sided face-on inclination arithmetic")
P("=" * 100)
# RTG10 RESULT.md: G10c HUDs, class median -0.647 [-0.736, -0.570] canonical, line 0;
# per-row inclination sigma = 0.27 dex in g (UDP1); needs 2.39 sigma.
HUD = {"median": -0.647, "lo": -0.736, "hi": -0.570, "sigma_dex_g": 0.27, "needs_sigma": 2.39}
AGC = {"Delta": -0.727, "i_used_deg": 31.0, "i_err": 2.0, "D_Mpc": 78.7}
def dlog_g(i_true_deg, i_used_deg):
    """g ~ v^2/R and v ~ 1/sin i, so log g shifts by 2 log10(sin i_true / sin i_used)."""
    return 2 * math.log10(math.sin(math.radians(i_true_deg)) / math.sin(math.radians(i_used_deg)))
pairs = [(15.0, 31.0), (15.0, 33.0), (15.0, 32.0), (31.0, 15.0), (20.0, 31.0)]
pairs_out = {}
for it, iu in pairs:
    d = dlog_g(it, iu)
    pairs_out[f"true{it:.0f}_used{iu:.0f}"] = d
    P(f"    i_true {it:.0f} deg, i_used {iu:.0f} deg: dlog g = {d:+.3f} dex  "
      f"({d/HUD['sigma_dex_g']:+.2f} sigma of the 0.27 dex row)")
# what bias does the HUD median need?
need_dex = -HUD["median"]
need_sigma = need_dex / HUD["sigma_dex_g"]
sin_ratio = 10 ** (need_dex / 2.0)
i_stat = 15.0
i_true_req = math.degrees(math.asin(min(1.0, math.sin(math.radians(i_stat)) * sin_ratio)))
P(f"  the HUD median needs +{need_dex:.3f} dex = +{need_sigma:.2f} sigma (row states 2.39 sigma)")
P(f"  that is a velocity factor {sin_ratio:.3f}: from i_stat = {i_stat:.0f} deg the required "
  f"i_true = {i_true_req:.2f} deg")
P(f"  AGC 114905's measured inclination is {AGC['i_used_deg']:.0f} +- {AGC['i_err']:.0f} deg "
  f"(Mancera Pina+2024, RTG10) -> the required bias is {abs(i_true_req-AGC['i_used_deg'])/AGC['i_err']:.2f} sigma "
  f"of the calibrator")
P(f"  with i_true = 31 deg the HUD median reads {HUD['median']+dlog_g(31,15):+.3f} dex; "
  f"with i_true = 33 deg it reads {HUD['median']+dlog_g(33,15):+.3f} dex")
P(f"  AGC 114905's own leg is measured at i = 31 +- 2 and reads Delta = {AGC['Delta']:+.3f} dex "
  f"-> that leg is NOT moved by this argument")
OUT["G10c"] = {"HUD": HUD, "AGC": AGC, "pairs": pairs_out,
               "needed_dex": need_dex, "needed_sigma": need_sigma, "sin_ratio": sin_ratio,
               "i_true_required_deg": i_true_req,
               "HUD_median_at_i31": HUD["median"] + dlog_g(31, 15),
               "HUD_median_at_i33": HUD["median"] + dlog_g(33, 15),
               "calibrator_sigmas": abs(i_true_req - AGC["i_used_deg"]) / AGC["i_err"],
               "verdict": "the HUD leg is one coherent face-on bias (15 -> 31-33 deg) from zero; "
                          "AGC 114905's leg fails at its measured inclination and is not moved"}

P("=" * 100)
P("3. The healing length as the screen scale L*")
P("=" * 100)
# L* must be >= 21.7 (canonical) / 22.9 pc (alt) for G6 and is adopted at 25 pc.
LS = {"canonical_min_pc": 21.7, "alt_min_pc": 22.9, "adopted_pc": 25.0}
for k, v in LS.items():
    P(f"    L* {k} = {v} pc")
heal = {}
for name, Lpc in LS.items():
    if "pc" not in name:
        continue
    L = Lpc * 3.0856775814913673e16
    for cs_km in (30.0, 100.0, 300.0):
        m = HBAR / (L * cs_km * 1e3) / 1.78266192e-36   # eV
        heal[f"{name}_cs{cs_km:.0f}"] = m
        P(f"    xi = {Lpc} pc with c_s = {cs_km:.0f} km/s -> m = {m:.3e} eV")
P("    (the range 1e-22 to 1e-21 eV at c_s = 30-100 km/s; L* is one number, so m*c_s is fixed)")
OUT["healing_length"] = heal

P("=" * 100)
P("4. The G2 phase-key target")
P("=" * 100)
# CLOSURE_ROUTE section 3 item 1: the carrier target is a key-variation term at the Sun
# cancelled or absent down to <= 0.343 / 0.255 x Park (template 0.657 / 0.745, S' 0.772 / 0.857).
TGT = {"canonical": 0.343, "alt": 0.255}
P(f"  cold-cancel targets: {TGT} x Park (Park line 5.2e-27 s^-2)")
P(f"  the recorded S' part is 0.772 / 0.857 x Park; the template alone is 0.657 / 0.745 x Park")
for f, t in TGT.items():
    P(f"    {f}: a shift-symmetric (total-divergence) key must leave <= {t:.3f} x Park; "
      f"that is a suppression of {(0.772 if f=='canonical' else 0.857)/t:.2f}x against the recorded S'")
OUT["G2_target"] = {"targets_Park": TGT, "recorded_Sprime_Park": {"canonical": 0.772, "alt": 0.857},
                    "suppression_needed": {k: (0.772 if k == "canonical" else 0.857) / v
                                           for k, v in TGT.items()}}

P("=" * 100)
P("5. The tally arithmetic")
P("=" * 100)
def tally(passes, fails, nd, unev=()):
    return f"{len(passes)} PASSES / {len(fails)} FAILS / {len(nd)} NOT DECIDED" + (
        f" / {len(unev)} NOT EVALUABLE" if unev else "")
FORM_B = (["G1","G3","G4","G5","G6","G7","G8","G9","G12","G14"], ["G0b","G2","G10c","G11a","G13a"], ["G15","G16"], [])
FORM_M = (["G0b","G1","G3","G4","G5","G6","G7","G8","G9","G12","G14"],
          ["G2","G11a"], ["G10c","G13a","G15","G16"], [])
# under the phase key the L* = 25 pc screen is gone, so G6 fails: the squeeze is exact
FORM_M_G2 = (["G0b","G1","G2","G3","G4","G5","G7","G8","G9","G12","G14"],
             ["G6","G11a"], ["G10c","G13a","G15","G16"], [])
P(f"  form B (record)                        : {tally(*FORM_B)}")
P(f"  form M, phase key fails                : {tally(*FORM_M)}")
P(f"  form M, phase key holds (K2 passes)    : {tally(*FORM_M_G2)}")
OUT["tally"] = {"form_B": tally(*FORM_B), "form_M_no_phase": tally(*FORM_M),
                "form_M_phase": tally(*FORM_M_G2),
                "form_M_no_phase_lists": {"passes": FORM_M[0], "fails": FORM_M[1], "nd": FORM_M[2]},
                "form_M_phase_lists": {"passes": FORM_M_G2[0], "fails": FORM_M_G2[1], "nd": FORM_M_G2[2]}}

json.dump(OUT, open("synth2_channel.json", "w"), indent=1, default=str)
P("\nwrote synth2_channel.json")
