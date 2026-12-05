"""SIV1 grading of items 1-4 (and gate inputs). Information only; a test of a published theory, not a proposal.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

usage: nice -n 17 python3 -I -B siv1_grade.py <lane_dir> [--twin T1|T2]
  T1: planted wrong sign of the extra term (eps -> -eps). T2: planted constant a0 (f = 1) in row 2a.
Row 2a imports the MDZ1 machinery read-only (closure_2026_11_14/MDZ1_muse_dark_a0_of_z/mdz1.py, frozen CSV + sha check).
"""
import io, json, math, os, sys, contextlib

import numpy as np

lane = os.path.abspath(sys.argv[1])
TWIN = sys.argv[3] if len(sys.argv) > 3 and sys.argv[2] == "--twin" else None
assert TWIN in (None, "T1", "T2")
root = os.path.abspath(os.path.join(lane, "..", ".."))
MDZ = os.path.join(root, "closure_2026_11_14", "MDZ1_muse_dark_a0_of_z")

out, J = [], {"twin": TWIN}


def say(s=""):
    out.append(s)


C, G = 299792458.0, 6.674e-11
YR = 3.15576e7
TAU0 = 13.8e9 * YR
AU, MSUN = 1.495978707e11, 1.98892e30
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
KMEAS = {"canonical": (0.417, 0.095), "alt": (0.345, 0.078)}
CASES = {"SIV-a": [0.25, 0.315, 0.35], "SIV-b": [0.045, 0.055]}
SGN = -1.0 if TWIN == "T1" else 1.0


def psi0(om):
    return 1 - om ** (1 / 3)


def eps_SI(om):                      # adot/a today, per second (S1 eq. 64; S2 eq. 55)
    return SGN * psi0(om) / TAU0


def a0_siv(om):                      # S1 eq. 81 / S3 eq. 17, n = 1 (flagged)
    return C * (1 - om) * psi0(om) / (2 * TAU0)


def ratio_siv(om, z):                # S3 eq. 16
    z = np.asarray(z, float)
    return (1 + z) ** -1.5 * ((1 - om) * (1 + z) ** -1.5 + om) ** (-4 / 3)


def agg(words, pos, neg):
    if all(w == pos for w in words):
        return pos
    if all(w == neg for w in words):
        return neg
    return "NOT DECIDED"


say(f"SIV1 grading; twin {TWIN}. Information only; a test of a published theory. n = 1 (flagged: the source gives n ~ 1).")
say()
# ------------------------------------------------------------------ item 1
say("ITEM 1  kappa per footing (kappa_can = Omega_L^1.5 sqrt(pi/6), kappa_alt = Omega_L^2 sqrt(pi/6); H0-free)")
J["item1"] = {}
for cs, oms in CASES.items():
    J["item1"][cs] = {}
    for ft in FOOT:
        ws, rows = [], []
        for om in oms:
            ol = 1 - om
            k = ol ** (1.5 if ft == "canonical" else 2.0) * math.sqrt(math.pi / 6)
            km, sk = KMEAS[ft]
            P = abs(k - km) / sk
            ws.append("AGREES" if P <= 2 else "DISAGREES")
            rows.append({"Om": om, "kappa": k, "pull": P, "minus_half": k - 0.5})
            say(f"  {cs} {ft:9s} Om {om:.3f}: kappa_SIV {k:.4f} (kappa - 1/2 = {k - 0.5:+.4f}); measured {km} +- {sk}; pull {P:.2f}")
        w = agg(ws, "AGREES", "DISAGREES")
        J["item1"][cs][ft] = {"rows": rows, "word": w}
        say(f"  -> {cs} {ft}: {w}")
for cs, oms in CASES.items():
    for om in oms:
        a = a0_siv(om)
        say(f"  a0_SIV (eq. 81, tau0 13.8 Gyr) {cs} Om {om:.3f}: {a:.4e} m/s^2 = {a / FOOT['canonical']:.3f} x canonical a0, "
            f"{a / FOOT['alt']:.3f} x alt a0 (information)")
say("  Form word: R-EoM NOT AN ALGEBRAIC LAW (extra term along the velocity, size eps*v); "
    "R-RATIO ANOTHER ALGEBRAIC LAW (g = g_N + sqrt(a0 g_N); review eq. 28 g = (k/2 + sqrt(g_N + k^2/4))^2)")
# size of the R-EoM term where it matters (x = eps r / v at the system's own radius)
for name, rr, vv in (("wide binary 10 kAU, 1.5 Msun", 1e4 * AU, math.sqrt(G * 1.5 * MSUN / (1e4 * AU))),
                     ("wide binary 30 kAU, 1.5 Msun", 3e4 * AU, math.sqrt(G * 1.5 * MSUN / (3e4 * AU))),
                     ("disc galaxy outskirts 30 kpc, 200 km/s", 30 * 3.0857e19, 2e5),
                     ("dwarf 3 kpc, 30 km/s", 3 * 3.0857e19, 3e4)):
    xs = [abs(eps_SI(om)) * rr / vv for om in (0.045, 0.315)]
    say(f"  R-EoM x = eps r / v, {name}: {xs[1]:.2e} (Om 0.315), {xs[0]:.2e} (Om 0.045)")
say(f"  R-EoM: x reaches 1 only at r > v/eps: {2e5 / abs(eps_SI(0.315)) / 3.0857e22:.1f} Mpc for v = 200 km/s (Om 0.315)")
say()

# ------------------------------------------------------------------ item 2, row 2a via MDZ1 machinery
say("ITEM 2  a0(z)")
src = open(os.path.join(MDZ, "mdz1.py")).read()
cut = src.index("GRADED = [")
ns = {"__name__": "mdz1_imported"}
argv0 = sys.argv
sys.argv = ["mdz1.py", lane, os.path.join(MDZ, "mdz1_inputs.csv"), "canonical"]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], "mdz1.py", "exec"), ns)
sys.argv = argv0
assert all(ns["KA"].values()), "MDZ1 known answers failed on import"
say(f"  MDZ1 machinery imported read-only (CSV sha {ns['sha'][:12]}; MDZ1 known answers KA1-KA7 all PASS)")
orig_f = ns["f_of"]


def f_patch(case, z):
    if isinstance(case, str) and case.startswith("SIV:"):
        return ratio_siv(float(case[4:]), z)
    return orig_f(case, z)


ns["f_of"] = f_patch
J["item2"] = {}
for cs, oms in CASES.items():
    J["item2"][cs] = {}
    for ft in FOOT:
        a0 = FOOT[ft]
        ws, rows = [], []
        for om in oms:
            case = "L" if TWIN == "T2" else f"SIV:{om}"
            r0 = ns["rows_for"](case, a0, ns["ASPUB"])
            sc = ns["scan"](case, a0)
            Ps = [r["P_S"] for _, r in sc]
            w = ns["word"](r0["P_S"], min(Ps), max(Ps))
            ws.append(w)
            fz = f_patch(case, ns["Z"])
            rows.append({"Om": om, "P_S": r0["P_S"], "slope_resid": r0["slope"], "P_L": r0["P_L"], "Pmin": min(Ps),
                         "Pmax": max(Ps), "word": w, "f_bins": list(map(float, fz))})
            say(f"  2a {cs} {ft:9s} Om {om:.3f}: f(bins) {', '.join(f'{v:.3f}' for v in fz)}; residual slope "
                f"{r0['slope']:+.4f} +- {r0['sigma_slope']:.4f}; P_S {r0['P_S']:.2f} (grid {min(Ps):.2f}-{max(Ps):.2f}); "
                f"P_L {r0['P_L']:.2f} (printed, not graded) -> {w}")
        wi = "DEAD" if all(w == "EXCLUDES" for w in ws) else ("SURVIVES" if all(w == "AGREES" for w in ws) else "NOT DECIDED")
        J["item2"][cs][ft] = {"rows": rows, "word": wi}
        say(f"  -> item 2 {cs} {ft}: {wi}")
for cs, oms in CASES.items():
    for om in oms:
        r233 = float(ratio_siv(om, 2.33))
        say(f"  2b {cs} Om {om:.3f}: a0_SIV(2.33)/a0_SIV(0) = {r233:.3f} (AZ2 band [0.90, 1.10] printed beside) -> NOT EVALUATED")
EZ = math.sqrt(0.315 * 3.5 ** 3 + 0.685)
for cs, oms in CASES.items():
    for om in oms:
        D = {zz: float(np.log10(ratio_siv(om, zz))) for zz in (1.68, 1.844, 2.07, 2.54, 2.5)}
        Db = max(D.values())
        gapL, gapH = 0.23 - Db, math.log10(EZ) - Db

        def wd(g):
            return "SEPARATES" if g >= 0.26 else ("SEPARATES AT 0.10 ONLY" if g >= 0.20 else "DOES NOT SEPARATE")
        say(f"  2c {cs} Om {om:.3f}: Delta(z) " + ", ".join(f"{k_} {v:+.3f}" for k_, v in D.items())
            + f"; vs LCDM +0.23 gap {gapL:.3f} {wd(gapL)}; vs a0~H(z) gap {gapH:.3f} {wd(gapH)} (information)")
say()

# ------------------------------------------------------------------ item 3
say("ITEM 3  Solar System (SI). eps = psi0/tau0 = adot/a; mappings M-a Gdot/G = -adot/a, M-n Gdot/G = (ndot/n)/2 = -eps/2")
GDOT = 2e-13
BODIES = {"Moon": (3.844e8, 1022.0), "Earth": (AU, 29780.0), "Mars": (1.524 * AU, 24077.0), "Saturn": (9.54 * AU, 9680.0)}
J["item3"] = {}
for cs, oms in CASES.items():
    ws = []
    J["item3"][cs] = {"rows": []}
    for om in oms:
        e = eps_SI(om)
        ga, gn = -e * YR, -e * YR / 2
        w = "FAILS" if min(abs(ga), abs(gn)) > GDOT else ("PASSES" if max(abs(ga), abs(gn)) <= GDOT else "NOT DECIDED")
        ws.append(w)
        J["item3"][cs]["rows"].append({"Om": om, "eps_per_yr": e * YR, "Gdot_Ma": ga, "Gdot_Mn": gn, "word": w,
                                       "factor_over_line": min(abs(ga), abs(gn)) / GDOT})
        say(f"  3a {cs} Om {om:.3f}: psi0 {psi0(om):.4f}; adot/a {e * YR:+.3e} /yr ({e:+.3e} /s); Gdot/G M-a {ga:+.3e}, M-n {gn:+.3e} /yr; "
            f"line 2e-13 -> {min(abs(ga), abs(gn)) / GDOT:.0f} to {max(abs(ga), abs(gn)) / GDOT:.0f} x the line -> {w}")
        for b_, (rr, vv) in BODIES.items():
            say(f"      {b_:6s} da/dt {e * rr * YR:+.4e} m/yr; along-track eps*v {e * vv:+.3e} m/s^2")
    wi = agg(ws, "FAILS", "PASSES") if len(set(ws)) == 1 else "NOT DECIDED"
    J["item3"][cs]["word"] = wi
    say(f"  -> item 3 {cs}: {wi}")
say("  screened variant (printed only; no SIV source states a condition that removes the drift in bound systems, and the")
say("  SIV papers apply the full term to the Earth-Moon system): drift 0, Gdot/G 0 -> would read PASSES")
# 3b: S2 by letter under both readings
for om in (0.315, 0.045):
    a0 = a0_siv(om)
    for b_, rr, line in (("Mars", 1.524 * AU, 1.4e-15), ("Saturn", 9.54 * AU, 7.0e-15)):
        gN = G * MSUN / rr ** 2
        say(f"  3b Om {om}: {b_}: R-EoM static radial anomaly 0 (PASSES S2's letter); R-RATIO sqrt(a0 g_N) = {math.sqrt(a0 * gN):.2e} m/s^2 "
            f"vs {line:.1e} (FAILS S2's letter) -> S2 NOT DECIDED (D2)")
# 3c lunar budgets at Om 0.30 (the SIV papers' own) and the cases
say("  3c lunar (FROM THE LITERATURE (PROVISIONAL); information):")
for om in (0.30, 0.315, 0.045):
    e = eps_SI(om)
    rs = e * 3.844e8 * YR * 100          # cm/yr
    lod_res = 3.83 - (2.85 - 0.33) - rs   # review eqs. 36-40 budget
    llr_res = 38.05 - 38.05 - rs * 10     # mm/yr: LLR tides account for all of 38.05 +- 0.2 (S5)
    rt = 38.05 - rs * 10
    Od = -25.74 * ((rs * 10) + 1.5 * rt) / (1.5 * 38.0)
    say(f"    Om {om}: SIV term {rs:+.3f} cm/yr. LOD budget residual {lod_res:+.3f} cm/yr (tidal-estimate error not quoted) "
        f"-> NOT EVALUATED; LLR-tide budget residual {llr_res:+.2f} mm/yr vs 0.2 -> {abs(llr_res) / 0.2:.0f} sigma WIDENS THE GAP; "
        f"Omega_dot (S5 eq. 4) {Od:.2f} vs -25.80 +- 0.03 arcsec/cy^2 ({abs(Od + 25.80) / 0.03:.0f} sigma, statistical only)")
    J.setdefault("item3_lunar", []).append({"Om": om, "siv_cm_yr": rs, "lod_resid": lod_res, "llr_resid_mm": llr_res, "Omegadot": Od})
say()

# ------------------------------------------------------------------ item 4
say("ITEM 4  wide binaries 2-30 kAU, total mass 1.5 Msun, in gamma_v (velocity ratio)")
J["item4"] = {}
seps = np.array([2, 5, 10, 20, 30]) * 1e3 * AU
grid = np.exp(np.linspace(np.log(2e3), np.log(3e4), 400)) * AU
for om in (0.315, 0.045):
    a0 = a0_siv(om)
    gN = G * 1.5 * MSUN / seps ** 2
    gv = np.sqrt(1 + np.sqrt(a0 / gN))
    gm = float(np.mean(np.sqrt(1 + np.sqrt(a0 / (G * 1.5 * MSUN / grid ** 2)))))
    xe = abs(eps_SI(om)) * seps / np.sqrt(G * 1.5 * MSUN / seps)
    J["item4"][str(om)] = {"R_EoM": 1.0, "R_EoM_x": xe.tolist(), "R_RATIO_points": gv.tolist(), "R_RATIO_logmean": gm}
    say(f"  Om {om}: R-EoM gamma_v = 1 (v^2 = GM/r at every epoch; term size x {xe[0]:.1e}-{xe[-1]:.1e}); "
        f"R-RATIO (no external field) sqrt(1 + sqrt(a0/g_N)) at 2/5/10/20/30 kAU: {', '.join(f'{v:.3f}' for v in gv)}; "
        f"log-uniform mean {gm:.3f} (not the frozen estimator)")
    for ft, (gh, sg) in {"canonical": (1.1375, 0.0629), "alt": (1.1575, 0.0572)}.items():
        say(f"     {ft}: registered gamma-hat {gh} (sigma {sg}), LABEL UNDECIDED: R-EoM distance {(1 - gh) / sg:+.2f} sigma; "
            f"R-RATIO mean distance {(gm - gh) / sg:+.2f} sigma -> NOT DECIDED (by rule)")
J["item4"]["word"] = "NOT DECIDED"
say()

# ------------------------------------------------------------------ overall (per case)
J["overall"] = {}
for cs in CASES:
    i2 = [J["item2"][cs][ft]["word"] for ft in FOOT]
    i3 = J["item3"][cs]["word"]
    if "DEAD" in i2:
        ov = "DEAD AT item 2"
    elif i3 == "FAILS":
        ov = "DEAD AT item 3"
    else:
        ov = "NOT DECIDED"
    J["overall"][cs] = ov
    say(f"OVERALL {cs}: item 2 {i2[0]} / {i2[1]} (canonical / alt); item 3 {i3}; item 4 NOT DECIDED -> {ov}")
ovs = set(J["overall"].values())
if len(ovs) == 1:
    J["overall_lane"] = ovs.pop()
elif all(o.startswith("DEAD") for o in J["overall"].values()):
    J["overall_lane"] = sorted(J["overall"].values())[0]
else:
    J["overall_lane"] = "NOT DECIDED"
say(f"OVERALL (lane, D1): {J['overall_lane']} (gates are graded in GATES.md; a gate can only move this to an earlier DEAD AT "
    f"if it comes before the deciding item in the frozen order, and no gate does)")

suf = f"_{TWIN}" if TWIN else ""
open(os.path.join(lane, f"siv1_grade{suf}.out"), "w").write("\n".join(out) + "\n")
json.dump(J, open(os.path.join(lane, f"siv1_grade{suf}.json"), "w"), indent=1, default=float)
print("\n".join(out))
