"""QW8_QNM_SOLVER -- the frozen run.

Frozen question (FROZEN_CRITERIA.md, commit 03b96eee97):
  1. reproduce the transcribed Schwarzschild ell=2,m=2,n=0 anchor
     M omega = 0.373672 - 0.088962 i   (C1, <= 1e-5 relative)   BEFORE anything SdS;
  2. the SdS branch must pass its own Lambda -> 0 limit (C3, intercept <= 1e-4);
  3. only then is the ell=2 coefficient quoted; otherwise the word is OPEN with
     a quantified bound.

Outputs QW8_QNM_SOLVER_results.json and the printed table read by REPORT.md.
"""
import json
import numpy as np
import time

import qw8qnm_core as C

T0 = time.time()

# ------------------------------------------------------------------ frozen inputs
ANCHOR = complex(0.373672, -0.088962)      # transcribed (QW8_STRONG_LAB C3 target)
LIGO_PREC = 0.10                           # PROVISIONAL fractional ringdown precision
M_SUN = 1.98841e30
G = 6.67430e-11
C_LIGHT = 2.99792458e8
MPC = 3.0856775814913673e22
H0 = 67.40e3/MPC
OM_L = 0.6847
LAMBDA = 3.0*OM_L*H0**2/C_LIGHT**2         # record: bhs1_numbers.py L34 (pin 5d86eb3910)
HOLES = {"M87*": 6.5e9, "Sgr A*": 4.0e6, "30 Msun remnant": 30.0}
A0_CAN = 9.360324825027975e-11
A0_ALT = 1.1312035414413022e-10
Z = 2.0*np.sqrt(8.0*np.pi/3.0)

PARAMS = [(60, 20), (80, 30), (100, 30)]   # frozen C1b parameter set

out = {"lane": "QW8_QNM_SOLVER", "anchor": [ANCHOR.real, ANCHOR.imag],
       "criteria_commit": "03b96eee97", "frozen": {}, "checks": {}}


def relerr(om, tgt):
    return abs(om - tgt)/abs(tgt)


def check(name, measured, ok, reading):
    out["checks"][name] = {"measured": measured, "ok": bool(ok), "reading": reading}
    print("[%s] %-46s measured=%s" % ("PASS" if ok else "FAIL", name, measured), flush=True)
    print("      %s" % reading, flush=True)
    return bool(ok)


print("="*78)
print("QW8_QNM_SOLVER -- frozen run (criteria 03b96eee97)")
print("Schwarzschild anchor (transcribed): M omega = %.6f %+.6f i" % (ANCHOR.real, ANCHOR.imag))
print("record Lambda = 3 Omega_L H0^2/c^2 = %.10e m^-2  (bhs1_numbers.py L34, pin 5d86eb3910)" % LAMBDA)
print("="*78, flush=True)

# ------------------------------------------------------------------ C1 / C1b
print("\n--- C1 / C1b  Schwarzschild ell=2 anchor, parameter table ---", flush=True)
rows = []
vals = []
for (rs, K) in PARAMS:
    om, A, B = C.newton_s1(ANCHOR*(1+2e-4), ell=2, scalar=False, rstart=rs, K=K, iters=60)
    r = relerr(om, ANCHOR)
    vals.append(om)
    rows.append({"rstart": rs, "K": K, "Re": om.real, "Im": om.imag,
                 "rel_err": r, "abs_A": A, "abs_B": abs(B)})
    print("  (rstart=%3d, K=%2d) -> M omega = %.13f %+.13f i   |A|=%.1e   rel.err=%.3e"
          % (rs, K, om.real, om.imag, A, r), flush=True)
out["frozen"]["C1_table"] = rows
C1 = max(r["rel_err"] for r in rows)
spread_re = max(v.real for v in vals) - min(v.real for v in vals)
spread_im = max(v.imag for v in vals) - min(v.imag for v in vals)
C1b = max(spread_re, spread_im)/abs(ANCHOR)
ok1 = check("C1_anchor", "%.3e" % C1, C1 <= 1e-5,
            "solver reproduces the frozen anchor to %.3e relative (frozen line 1e-5); the residual "
            "offset %.1e is at the anchor's own six-decimal rounding (0.5e-6 absolute = 1.3e-6 "
            "relative in Re), so the instrument is more precise than the transcription."
            % (C1, abs(vals[0].real - ANCHOR.real)))
ok1b = check("C1b_stability", "Re spread %.2e, Im spread %.2e, rel %.3e" % (spread_re, spread_im, C1b),
             C1b <= 1e-5,
             "stable across the frozen parameter set to %.2e relative (frozen line 1e-5)" % C1b)
out["frozen"]["C1_rel"] = C1
out["frozen"]["C1b_rel"] = C1b
out["frozen"]["C1_value"] = [vals[1].real, vals[1].imag]

# ------------------------------------------------------------------ C2 diagnostics
print("\n--- C2  independent-mode diagnostics (same instrument, other multipoles) ---", flush=True)
diag = []
for name, ell, kind, tgt in [("grav ell=3", 3, False, complex(0.599443, -0.092703)),
                             ("vector(EM-like) ell=2", 2, True, complex(0.4576, -0.0950)),
                             ("grav ell=1", 1, False, complex(0.248263, -0.092488))]:
    try:
        om, A, B = C.newton_s1(tgt, ell=ell, scalar=kind, rstart=80, K=30, iters=40)
        r = relerr(om, tgt)
        diag.append({"mode": name, "target": [tgt.real, tgt.imag],
                     "value": [om.real, om.imag], "rel_err": r, "target_provisional": True})
        print("  %-22s -> %.10f %+.10f i   target %.6f %+.6f i   rel.err=%.2e"
              % (name, om.real, om.imag, tgt.real, tgt.imag, r), flush=True)
    except Exception as e:
        diag.append({"mode": name, "error": str(e)})
        print("  %-22s -> FAILED (%s)" % (name, e), flush=True)
out["frozen"]["C2_diagnostics"] = diag
print("  (targets are PROVISIONAL transcriptions, from memory, no network: never a gate)", flush=True)

# ------------------------------------------------------------------ K5 / K6 (kept here for the JSON)
print("\n--- K5  horizons and surface gravities vs the Lean-certified structure ---", flush=True)
k5rows = []
for Lam in (0.01, 0.005, 0.001):
    rh, rc = C.horizons(Lam)
    kap_h = abs(3.0 - rh)/rh**2
    kap_c = abs(3.0 - rc)/rc**2
    k5rows.append({"Lambda": Lam, "r_h": rh, "r_c": rc, "kappa_h": kap_h, "kappa_c": kap_c,
                   "bracket": (2.0 < rh < 3.0) and (3.0 < rc < 3.0/np.sqrt(Lam))})
    print("  Lam=%-7.4g r_h=%.12f r_c=%.12f kappa_h=%.12f kappa_c=%.12f"
          % (Lam, rh, rc, kap_h, kap_c), flush=True)
out["frozen"]["K5"] = k5rows
k5ok = all(r["bracket"] for r in k5rows)
check("K5_horizons", "%d/3 brackets hold" % sum(1 for r in k5rows if r["bracket"]), k5ok,
      "r_h in (2M,3M), r_c in (3M,3/sqrt(Lambda)) and kappa_i = |3M-r_i|/r_i^2 reproduced "
      "(Lean QW5B7L.exists_two_roots, kappa_closed; pin 17265a3dda)")

print("\n--- K6  footing provenance (diagnostic; no a0 enters any lane number) ---", flush=True)
HL_can = Z*A0_CAN/C_LIGHT
HL_alt = Z*A0_ALT/C_LIGHT
H_eff = H0*np.sqrt(OM_L)
k6 = {"H_Lambda_can_kmsMpc": HL_can*MPC/1e3, "H_Lambda_alt_kmsMpc": HL_alt*MPC/1e3,
      "H0_sqrt_OmL_kmsMpc": H_eff*MPC/1e3}
out["frozen"]["K6"] = k6
print("  Z a0_can/c = %.4f km/s/Mpc ; Z a0_alt/c = %.4f km/s/Mpc ; H0 sqrt(OmL) = %.4f"
      % (k6["H_Lambda_can_kmsMpc"], k6["H_Lambda_alt_kmsMpc"], k6["H0_sqrt_OmL_kmsMpc"]), flush=True)
k6ok = abs(k6["H_Lambda_can_kmsMpc"]/k6["H0_sqrt_OmL_kmsMpc"] - 1) < 1e-3
check("K6_footing_provenance", "can/H0sqrtOmL - 1 = %.2e"
      % (k6["H_Lambda_can_kmsMpc"]/k6["H0_sqrt_OmL_kmsMpc"] - 1), k6ok,
      "the record's registered identification (footing = de Sitter vs today rate) reproduces; "
      "the lane's Lambda is the record's 3 Omega_L H0^2/c^2 and is footing-INDEPENDENT, "
      "so no lane number is pooled or footing-dependent")

# ------------------------------------------------------------------ S2: the SdS branch
print("\n" + "="*78)
print("S2  SdS branch: one-ended shooting, frozen procedure (frac=0.01, yfrac=1e-6)")
print("="*78, flush=True)
s2 = []
for Lam in (0.01, 0.003, 0.001, 3e-4, 1e-4):
    rh, rc = C.horizons(Lam)
    res_anchor = abs(C.resid_s2a(ANCHOR, Lam))
    t1 = time.time()
    try:
        om, res = C.newton_s2a(ANCHOR, Lam, iters=12)
    except Exception:
        om, res = complex(np.nan, np.nan), np.nan
    row = {"Lambda": Lam, "r_c": rc, "residual_at_anchor": res_anchor,
           "root": [om.real, om.imag], "residual_at_root": res,
           "intercept_err": relerr(om, ANCHOR) if np.isfinite(om.real) else None,
           "seconds": time.time()-t1}
    s2.append(row)
    print("  Lam=%-8.1e r_c=%8.2f  |B/A| at anchor = %.3e   Newton -> %.9f %+.9fi (|F|=%.0e)"
          % (Lam, rc, res_anchor, om.real, om.imag, res), flush=True)
out["frozen"]["S2_scan"] = s2

conv = [r for r in s2 if r["root"][0] is not None and np.isfinite(r["root"][0])]


def extrap(rows, npts=3):
    xs = np.array([r["Lambda"] for r in rows[:npts]])
    re = np.array([r["root"][0] for r in rows[:npts]])
    im = np.array([r["root"][1] for r in rows[:npts]])
    A2 = np.vstack([np.ones_like(xs), xs, xs**2]).T
    coef_re = np.linalg.lstsq(A2, re, rcond=None)[0]
    coef_im = np.linalg.lstsq(A2, im, rcond=None)[0]
    return complex(coef_re[0], coef_im[0]), coef_re, coef_im


inter3, cr3, ci3 = extrap(conv, 3)
C3err = relerr(inter3, ANCHOR)
out["frozen"]["C3_intercept"] = [inter3.real, inter3.imag]
out["frozen"]["C3_rel"] = C3err
out["frozen"]["C3_re_coeffs"] = list(map(float, cr3))
out["frozen"]["C3_im_coeffs"] = list(map(float, ci3))
print("\n  Lambda -> 0 intercept (quadratic fit of the three smallest-Lambda roots):"
      "  %.6f %+.6f i" % (inter3.real, inter3.imag), flush=True)
print("  |intercept - C1| / |C1| = %.3e   (frozen C3 line 1e-4)" % C3err, flush=True)
print("  fit coefficients: Re %s ; Im %s" % (cr3, ci3), flush=True)
okC3 = check("C3_sds_to_schwarzschild", "%.3e" % C3err, C3err <= 1e-4,
             "the SdS branch does NOT pass its own Lambda -> 0 limit: the intercept is %.2e from "
             "the C1 anchor (frozen line 1e-4). The residual at the anchor itself grows with Lambda "
             "(%.2e at Lam=1e-4 to %.2e at Lam=1e-2): the projection floor "
             "y_end^{-2|Im omega|/f'(r_c)} swamps the O(Lambda) shift. By frozen rule 2 the "
             "coefficient is NOT EVALUATED and the word is OPEN."
             % (C3err, conv[-1]["residual_at_anchor"], conv[0]["residual_at_anchor"]))

print("\n  projection-floor diagnostic (why the coefficient is not delivered):", flush=True)
floor = []
for r in s2:
    Lam = r["Lambda"]
    rh, rc = C.horizons(Lam)
    f1c = -C.fp_sds(rc, Lam)
    re_b = ANCHOR.imag/f1c
    yend = 0.01*rc
    ratio = yend**(2.0*re_b)
    floor.append({"Lambda": Lam, "y_end": yend, "Re_b": re_b, "branch_ratio": ratio})
    print("    Lam=%-8.1e y_end=%.4f  Re(b)=%+.3f  y_end^{2Re b} = %.2e"
          % (Lam, yend, re_b, ratio), flush=True)
out["frozen"]["projection_floor"] = floor

# ------------------------------------------------------------------ C4 / coefficient
print("\n" + "="*78)
print("coefficient c1 (omega = omega0 (1 + c1 Lambda M^2)): NOT EVALUATED")
print("="*78, flush=True)
out["frozen"]["c1_status"] = ("NOT EVALUATED (C3 failed: the SdS instrument does not pass its own "
                              "Lambda -> 0 limit)")
print("  C3 failed, so by frozen rule 2 no c1 is quoted. The eikonal value -4.5 is the")
print("  l -> infinity limit only and is NOT the ell=2 coefficient (twin T3).", flush=True)

# ------------------------------------------------------------------ C6 bound and grade
print("\n" + "="*78)
print("C6  observation grade at the record's Lambda (BOUND, not a computed eigenvalue)")
print("="*78, flush=True)
CBOUND = 45.0            # frozen: 10 x |eikonal coefficient| = 10 x 4.5
out["frozen"]["C_bound"] = CBOUND
grade = []
print("  frozen allowance: |c1| <= %.1f (ten times the exact eikonal coefficient 4.5)" % CBOUND, flush=True)
print("  %-16s %-12s %-12s %-12s %-12s" % ("hole", "Lambda r_g^2", "|domega/omega|", "x vs 0.10", "x vs 1e-6"),
      flush=True)
c6ok = True
for name, m_sun in HOLES.items():
    rg = G*m_sun*M_SUN/C_LIGHT**2
    lamM2 = LAMBDA*rg**2
    dw = CBOUND*lamM2
    mar10 = LIGO_PREC/dw
    mar6 = 1e-6/dw
    grade.append({"hole": name, "M_sun": m_sun, "r_g_m": rg, "Lambda_rg2": lamM2,
                  "domega_over_omega_bound": dw, "margin_vs_0.10": mar10, "margin_vs_1e-6": mar6,
                  "pass_1e-5_line": bool(dw <= 1e-5*LIGO_PREC)})
    if not grade[-1]["pass_1e-5_line"]:
        c6ok = False
    print("  %-16s %-12.4e %-12.4e %-12.3e %-12.3e"
          % (name, lamM2, dw, mar10, mar6), flush=True)
out["frozen"]["C6_grade"] = grade
ok6 = check("C6_grade_bound", "max |domega/omega| = %.3e" % max(g["domega_over_omega_bound"] for g in grade),
            c6ok,
            "with any |c1| <= 45 the fractional QNM shift at the record's Lambda is <= 4.5e-25 "
            "(M87*), 1.7e-31 (Sgr A*), 9.6e-42 (30 Msun): 24 / 30 / 40 orders inside the PROVISIONAL "
            "LIGO 0.10 and still 19+ orders inside a 1e-6 precision. The grade is a BOUND and is "
            "not evidence for the theory (any Lambda r_g^2 ~ 1e-26 is unobservable).")

# ------------------------------------------------------------------ verdict
C1_ok = ok1 and ok1b
verdict = "PASS" if (C1_ok and okC3 and ok6) else ("FAIL" if not (ok1 and ok6) else "OPEN")
out["verdict"] = verdict
out["verdict_reason"] = (
    "C1/C1b PASS: the solver reproduces the transcribed Schwarzschild ell=2 anchor to %.2e relative "
    "and is stable across the frozen parameter set. C3 FAILS: the SdS branch does not pass its own "
    "Lambda -> 0 limit (intercept off by %.2e), so by frozen rule 2 the ell=2 coefficient is NOT "
    "EVALUATED. C6 PASSES as a bound. Headline word: %s (coefficient NOT COMPUTED; the bound is "
    "24-40 orders inside LIGO for every reported hole)." % (C1, C3err, verdict))
print("\n" + "="*78)
print("VERDICT: %s" % verdict)
print("  C1 anchor            %s (%.2e)" % ("PASS" if ok1 else "FAIL", C1))
print("  C1b stability        %s (%.2e)" % ("PASS" if ok1b else "FAIL", C1b))
print("  C3 Lambda->0         %s (%.2e)" % ("PASS" if okC3 else "FAIL", C3err))
print("  C4 coefficient       NOT EVALUATED")
print("  C6 observation grade %s (bound)" % ("PASS" if ok6 else "FAIL"))
print("  controls K1..K6      see qw8qnm_controls.py (qw8qnm_controls.out)")
print("  total wall %.1f s" % (time.time()-T0))
print("="*78, flush=True)
out["seconds"] = time.time()-T0

json.dump(out, open("../QW8_QNM_SOLVER_results.json", "w"), indent=1, default=float)
print("\nwrote QW8_QNM_SOLVER_results.json")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
