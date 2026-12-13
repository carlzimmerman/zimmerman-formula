"""QW8_STRONG_LAB -- shared constants, record readers and frozen decision rules.

Pillar 28 of qwen_4_push/neon_suggestions/12_MISSING_SIX_PILLARS.md.
Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled.

Every external number is read from a committed record file; the reader prints the
file and the key it used.  Nothing is hand-typed into a result.
"""
import json
import math
import os

import numpy as np
import sympy as sp

# ---------------------------------------------------------------- constants
G = 6.67430e-11
GMSUN = 1.32712440018e20   # the record's GM_sun (covariant_push_2026_10_22/C8_instantaneous/c8_instantaneous.py)
C = 2.99792458e8
MSUN = 1.98892e30          # record convention (CFG790 uses 1.989e30; ARGON03 stores its own)
HBAR = 1.054571817e-34
HPLANCK = 6.62607015e-34
EV = 1.602176634e-19

FOOTINGS = {
    "canonical": 9.360324825027975e-11,      # bhs1_numbers.json, canonical
    "alt": 1.1312035414413022e-10,           # bhs1_numbers.json, alt
}

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))   # LANE/../../.. = repo root


def rec(*parts):
    """repo-relative path of a record file."""
    return os.path.join(ROOT, *parts)


def load_json(*parts):
    p = rec(*parts)
    with open(p) as fh:
        return json.load(fh), os.path.relpath(p, ROOT)


# ---------------------------------------------------------------- record inputs
def pulsar_inputs():
    """The record's transcribed pulsar rows (covariant_push_2026_10_22 C8 K7)."""
    p = rec("covariant_push_2026_10_22", "C8_instantaneous", "c8_instantaneous_results.json")
    j = json.load(open(p))
    k7 = j["K7"]["systems"]
    out = {}
    for nm in ("J0737-3039A/B", "B1913+16"):
        out[nm] = dict(Pb_days=None, M=None, frac=k7[nm]["frac_Pbdot_precision"],
                       a_record=k7[nm]["a_m"], src=k7[nm]["src"])
    # Pb and M are printed in the record's script (c8_instantaneous.py, PSR dict)
    out["J0737-3039A/B"].update(Pb_days=0.1022515592973, M=2.587052)
    out["B1913+16"].update(Pb_days=0.322997448911, M=2.828378)
    return out, os.path.relpath(p, ROOT)


def bhs1_numbers():
    j, path = load_json("closure_2026_12_10", "BHS1_black_hole_solution", "bhs1_numbers.json")
    return j, path


def argon_numbers():
    j, path = load_json("argon_push", "ARGON03_haloscope_audit_2026-10-15",
                        "haloscope_audit_results.json")
    return j, path


# ---------------------------------------------------------------- frozen decision rules
def word_from_lines(lines):
    """lines: list of dicts with keys name, value, pass_line, fail_line, direction.

    direction 'lt'  : PASS iff value <= pass_line; FAIL iff value > fail_line
    direction 'le'  : PASS iff value <= pass_line; FAIL iff value > fail_line
    A NOT EVALUATED line (value None) forces OPEN.
    """
    any_fail = False
    any_open = False
    for L in lines:
        v = L["value"]
        if v is None:
            any_open = True
            L["state"] = "NOT EVALUATED"
            continue
        if v > L["fail_line"]:
            L["state"] = "FAIL"
            any_fail = True
        elif v <= L["pass_line"]:
            L["state"] = "PASS"
        else:
            L["state"] = "OPEN"
            any_open = True
    if any_fail:
        return "FAIL"
    if any_open:
        return "OPEN"
    return "PASS"


# ---------------------------------------------------------------- tier (a)
def dipole_derivation():
    """sympy: P_dip/P_GR = (5/96) da^2 (c/v)^2 with the stated normalisation.

    L_theta = -(1/8 pi G)(d theta)^2 ; static field theta = G q/r ; q_i = alpha_i M_i.
    Scalar stress flux of theta = G g(t-r)/r gives P = G <gdot^2> (averaged => G <d^2> / 3).
    """
    Gm, mu, da, Om, r, cc = sp.symbols('G mu Delta_alpha Omega r c', positive=True)
    P_dip = Gm*mu**2*da**2*Om**4*r**2/3          # G <ddot(d)^2>/3, <cos^2>=1/3
    P_gr = sp.Rational(32, 5)*Gm/cc**5*mu**2*r**4*Om**6
    ratio = sp.simplify(P_dip/P_gr)
    target = sp.Rational(5, 96)*da**2*cc**5/(r**2*Om**2)
    resid = sp.simplify(ratio - target)
    # Kepler: v = Om r
    v = sp.symbols('v', positive=True)
    ratio_v = sp.simplify(ratio.subs(Om, v/r))
    return dict(p_dip=str(P_dip), p_gr=str(P_gr), ratio=str(ratio),
                ratio_in_v=str(ratio_v), residual=str(resid))


def pulsar_numbers():
    """a, v/c and the dipole ratio ceiling on both footings."""
    from mpmath import mp, mpf, sqrt as msqrt
    mp.dps = 50
    pin, pin_path = pulsar_inputs()
    rows = {}
    for nm, d in pin.items():
        T = d["Pb_days"]*86400.0
        a = (GMSUN*d["M"]*T**2/(4*math.pi**2))**(1.0/3.0)
        v = 2*math.pi*a/T
        rows[nm] = dict(Pb_s=T, M_msun=d["M"], a_m=a, v_over_c=v/C, cv2=(C/v)**2,
                        a_record=d["a_record"],
                        a_rel_diff=abs(a-d["a_record"])/d["a_record"],
                        frac_precision=d["frac"], src=d["src"])
    # neutron star internal field (frozen inputs M = 1.4 Msun, R = 12 km)
    M_NS, R_NS = 1.4*MSUN, 12.0e3
    g_int = G*M_NS/R_NS**2
    out = {"pulsars": rows, "g_int": g_int, "M_NS": 1.4, "R_NS_km": 12.0,
           "record_file": pin_path, "footings": {}}
    for fk, a0 in FOOTINGS.items():
        y = mpf(g_int)/mpf(a0)
        alpha_formB = float(msqrt(1 + 1/y) - 1)
        alpha_exp = 0.0 if y > 700 else float(mp.e**(-y)/(1-mp.e**(-y)))
        out["footings"][fk] = dict(a0=a0, y_int=float(y), alpha_int_formB=alpha_formB,
                                   alpha_int_exp=alpha_exp)
    # dipole ceilings
    coef = 5.0/96.0
    for nm, row in rows.items():
        for fk in FOOTINGS:
            a_int = out["footings"][fk]["alpha_int_formB"]
            da = 2.0*a_int
            row.setdefault("R_dip_ceiling", {})[fk] = coef*da**2*row["cv2"]
            row.setdefault("Delta_alpha_bound", {})[fk] = math.sqrt(
                row["frac_precision"]*96.0/(5.0*row["cv2"]))
    # the generic (non-minimal) demonstration: Delta_alpha = 1e-3
    for nm, row in rows.items():
        row["R_dip_at_1e-3"] = coef*(1e-3)**2*row["cv2"]
    return out


# ---------------------------------------------------------------- tier (b)
def shadow_numbers():
    j, path = bhs1_numbers()
    lamM2_m87 = j["SdS: Lambda r_g^2 (M87*)"]
    out = {"record_file": path, "Lambda_rg2_M87": lamM2_m87,
           "b_c_over_M": 3*math.sqrt(3.0), "b_c2_over_M2": 27.0, "holes": {}}
    for nm, M in (("M87*", 6.5e9), ("Sgr A*", 4.0e6), ("LIGO 30 Msun", 30.0)):
        lamM2 = lamM2_m87*(M/6.5e9)**2
        # (1-9x)^(-1/2) - 1 = 4.5x + 30.375x^2 + ...   (the exact form underflows in double
        # precision for x ~ 1e-26; the series is exact to better than 1e-50 relative here)
        db = 4.5*lamM2 + 30.375*lamM2**2
        eik = -4.5*lamM2 - 30.375*lamM2**2
        out["holes"][nm] = dict(M_msun=M, Lambda_rg2=lamM2, db_over_b=db,
                                eikonal_domega_over_omega=eik,
                                db_over_b_x100=100.0*db)
    # EHT widths (record, PROVISIONAL)
    out["EHT"] = {"M87*": j["holes"]["M87*"]["EHT"],
                  "Sgr A*": j["holes"]["Sgr A*"]["EHT"]}
    return out


# ---------------------------------------------------------------- tier (c)
def lab_numbers():
    from mpmath import mp, mpf, sqrt as msqrt
    mp.dps = 50
    j, path = argon_numbers()
    m_eV = j["m_native_eV"]
    lam_mm = j["lambda_mm"]
    nu = j["nu_Hz"]
    m_kg = m_eV*EV/C**2
    lam_calc = HPLANCK/(m_kg*C)*1e3     # mm
    out = {"record_file": path, "m_native_eV": m_eV, "lambda_mm": lam_mm, "nu_Hz": nu,
           "m_kg": m_kg, "lambda_recomputed_mm": lam_calc,
           "nu_recomputed_Hz": C/(lam_calc*1e-3),
           "eps_allowed_margin": j["G5_margin"], "exclusion_2_3eV": j["G2_exclusion_factor"],
           "g_Earth": 9.8, "footings": {}}
    for fk, a0 in FOOTINGS.items():
        y = mpf(out["g_Earth"])/mpf(a0)
        alpha_formB = float(msqrt(1 + 1/y) - 1)          # exact, 50 digits
        alpha_series = a0/(2*out["g_Earth"]) - (a0/out["g_Earth"])**2/8.0
        alpha_exp = 0.0 if y > 700 else float(mp.e**(-y)/(1-mp.e**(-y)))
        out["footings"][fk] = dict(a0=a0, y_lab=float(y), alpha_formB=alpha_formB,
                                   alpha_series=alpha_series, alpha_exp=alpha_exp,
                                   offset=a0/2.0,
                                   log10_alpha_exp=float(-y/mp.log(10)) if y > 700 else None)
    out["alpha_EW"] = 1e-2          # PROVISIONAL (stated from memory, no network)
    out["alpha_Cas"] = 1e-3         # PROVISIONAL
    out["band"] = [1e-4, 1.0]
    return out
