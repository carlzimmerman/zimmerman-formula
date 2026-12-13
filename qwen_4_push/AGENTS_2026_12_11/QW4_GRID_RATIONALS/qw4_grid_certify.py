#!/usr/bin/env python3
"""QW4_GRID_RATIONALS: certify the grid inputs of the 99% acceleration certificate under
EXACT RATIONAL ENCLOSURES (astra_63_push/CHAIN.md step 4; instructions_from_astra/01_TASKS.md
section 2, second bullet).

Reproduces astra_63_push/unheld.py at log10 M_b = 10.75, z = 0.3 (node LMG[75], ZG[6] of
closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz) and replaces its
floating inputs with rational enclosures: grid node parameters (exact bit-pattern Fractions,
plus a 12-significant-digit robustness interval), the NFW logs m_nfw(x/xs) at the three
evaluation radii (dyadic-reduction artanh series, proven tails < 2^-120), the SI conversion
MPC = 3.0857e22 m as the exact decimal rational 30857*10^18, and both endpoint values of the
last 4% of R (T(0.96R) and T(R)). Certifies mode 1 beyond xset and the derivative sign
throughout [0.96R, R] by the exact rational bound

    dM3/dx = (t X / (xs mt)) * y/(1+y)^2,  y = x/xs in [y_lo, y_hi],

with y >= 1 certified on the annulus so y/(1+y)^2 is decreasing there; the certified
pointwise lower bound L > 0 is printed per case. All six cases (footing x variant) are
output SEPARATELY; footings are never pooled.

Modes:
  (default)            certify the six cases (exact-float point pass + 12-digit robust
                       pass), run the verification-only cross-checks K12, run both planted
                       mutants internally (each MUST be caught), write
                       QW4_GRID_RATIONALS_results.json, exit 0 iff everything holds.
  --mutate low-muR     T1: rM scaled by 97/100; the muR >= 200 premise must FAIL and be
                       caught. Exits 0 iff caught (a twin that passes = criteria wrong).
  --mutate outer-jump  T2: a thin shell of mass 1/20 deposited just inside R raises the
                       outer endpoint only, T'(R) = T(R) + 1/20; the annulus-increment
                       budget premise T(R)-T(0.96R) <= 104/100 must FAIL and be caught.
                       Exits 0 iff caught.

No floating point enters any proved inequality; floats appear only in verification-only
cross-checks (quarantined, marked K12/V). Printed decimal expansions of exact rationals are
outward-rounded at the stated digits, so every printed bound CONTAINS the exact value.

Scope (kept in every verdict): the 99% floor applies only for muR >= 200 and the stated
force assumptions of astra_63_push/THEORY.md; it is neither an infall speed nor an
early-coldness claim at z = 0.3; mu = 198/Mpc is MKV1's conditional constant-stiffness
benchmark, not a measurement at z = 0.3.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
"""
import hashlib
import json
import os
import re
import resource
import sys
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
from qw4_rational_enclose import (F, Iv, LIMIT, cosh_enclose, exp_enclose,  # noqa: E402
                                  ln_enclose, m_nfw_iv, m_nfw_point,
                                  robust_decimal_enclose)

TERMINATION = ("qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings "
               "never\npooled; adopts nothing; changes no gate word.")

GRID_REL = ("closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz")
EVAL_REL = ("closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py")
UNHELD_REL = "astra_63_push/unheld.py"
LEAN_REL = "astra_63_push/Unheld.lean"
COMP_RES_REL = "astra_63_push/compensated_results.json"
COMP_REL = "astra_63_push/compensated.json"
CONTROL_CAPTURE = HERE / "control_C0_unheld_replay.out"

KEYS = ("X", "xs", "xta", "xf", "rM", "mt", "xset", "Cin", "CRs", "t", "mode")
FOOTS = ("canonical", "alt")
VARS = ("c", "m", "p")
MPC_EXACT = F(30857) * 10 ** 18          # 3.0857e22 m, exact decimal convention
MU_BENCH = F(198)                        # mu = 198/Mpc, MKV1 conditional benchmark
FRACTIONS_EVAL = (F(4, 5), F(24, 25), F(1))   # 0.8R, 0.96R, R (last 4% endpoints included)


def rel(p):
    return os.path.relpath(str(p), str(REPO))


def sha256_16(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()[:16]


# ---------------------------------------------------------------- formatting helpers
def _decimal_exp(a):
    """exact decimal exponent e with 10^(e-1) <= a < 10^e for a > 0 (Fraction)."""
    bl = a.numerator.bit_length() - a.denominator.bit_length()
    e = max(0, (bl * 77) // 256)
    while a < F(10) ** e:
        e -= 1
    while a >= F(10) ** (e + 1):
        e += 1
    return e


def fmt_outward(fr, sig=40, direction=0):
    """Decimal string of an exact Fraction with `sig` significant digits.
    direction: -1 floor (outward down), +1 ceil (outward up), 0 nearest.
    Compact exact num/den printed when direction == 0 and the fraction is small.
    No floating point is used in the rendering."""
    fr = F(fr)
    if fr == 0:
        return "0"
    if direction == 0 and abs(fr.numerator) <= 10 ** 15 and fr.denominator <= 10 ** 12:
        return f"{fr.numerator}/{fr.denominator}"
    sgn = "-" if fr < 0 else ""
    a = abs(fr)
    e = _decimal_exp(a)
    p = sig - e                       # keep digits down to place 10^(e-sig)
    if p >= 0:
        scaled = a * F(10) ** p
    else:
        scaled = a / F(10) ** (-p)
    fl = scaled.numerator // scaled.denominator
    rem = scaled - fl
    if direction > 0:
        m = fl + (1 if rem > 0 else 0)
    elif direction < 0:
        m = fl
    else:
        m = fl + (1 if rem >= F(1, 2) else 0)
    # render m * 10^(e-sig) = m / 10^p exactly as a decimal string
    if p >= 0:
        s = str(m).rjust(p + 1, "0")
        body = (s[:-p] + "." + s[-p:]) if p > 0 else s
    else:
        body = str(m) + "0" * (-p)
    # normalize leading zeros of the integer part only
    if "." in body:
        ip, fp = body.split(".")
        ip = ip.lstrip("0") or "0"
        body = ip + "." + fp
    else:
        body = body.lstrip("0") or "0"
    return sgn + body


def fmt_iv(iv, sig=40):
    """printed interval bracket CONTAINING the exact interval (lo floored, hi ceiled)"""
    return f"[{fmt_outward(iv.lo, sig, -1)}, {fmt_outward(iv.hi, sig, +1)}]"


def fmt_dec(fr, sig=17):
    """compact decimal view of an exact rational for human reading (verification only)"""
    return format(float(fr), f".{sig}g")


# ---------------------------------------------------------------- enclosure chains
def cosh_iv(z):
    """cosh over an interval, z >= 0 certified (cosh increasing on [0, inf))."""
    assert z.lo >= 0, "cosh interval needs z >= 0"
    return Iv(cosh_enclose(z.lo).lo, cosh_enclose(z.hi).hi)


def g_decreasing_min(y_rng):
    """min of g(y) = y/(1+y)^2 over an interval contained in [1, inf): g decreasing there,
    so the min is at the right endpoint. Returns (g_min, certified_y_lo_ge_1)."""
    assert y_rng.lo >= 1, "derivative-sign method needs y >= 1 on the annulus"
    yh = y_rng.hi
    gmin = yh / ((1 + yh) * (1 + yh))
    return gmin, True


def chain(params, robust=False, mutation=None):
    """Run the certificate chain on one case. params: dict of exact Fractions (grid values).
    robust=False -> point pass at exact float bit patterns; robust=True -> 12-significant-
    digit outward intervals for the grid inputs (mode stays an exact discrete label).
    mutation: None | 'low-muR' | 'outer-jump'.
    Returns dict with every check's measured interval/value, threshold, slack, PASS/FAIL."""
    P = {}
    for k in KEYS:
        if robust and k != "mode":
            P[k] = robust_decimal_enclose(params[k], 12)
        else:
            P[k] = Iv.point(params[k])
    out = {"inputs": {k: (params[k] if k == "mode" else params[k]) for k in KEYS}}

    def chk(cid, desc, ok, measured, threshold, slack=None):
        out[cid] = {"desc": desc, "pass": bool(ok), "measured": measured,
                    "threshold": threshold, "slack": slack}
        return bool(ok)

    # --- structural: mode is a discrete label, exact in both passes
    chk("K1", "mode == 1 (exact)", params["mode"] == 1,
        f"mode = {params['mode']}", "1")

    xta, xs, mt = P["xta"], P["xs"], P["mt"]
    X, t, xset = P["X"], P["t"], P["xset"]
    Cin, CRs, rM = P["Cin"], P["CRs"], P["rM"]

    # --- K2: mode 1 beyond xset; the whole annulus [(24/25)xta, xta] and the 0.8R
    # evaluation point lie outside xset, and min(x, xta) = x on the evaluation points.
    inner = F(24, 25) * xta
    ok_k2 = (xset.hi < inner.lo) and (xset.hi < (F(4, 5) * xta).lo)
    chk("K2", "annulus and 0.8R point beyond xset: hi(xset) < lo((24/25) xta)",
        ok_k2, f"hi(xset) = {fmt_dec(xset.hi)} vs lo((24/25) xta) = {fmt_dec(inner.lo)}",
        "xset < (24/25) xta", fmt_dec(inner.lo - xset.hi))

    # --- K3: positivity of the derivative-sign ingredients
    pos = {"X": X.lo > 0, "xs": xs.lo > 0, "mt": mt.lo > 0, "t": t.lo > 0}
    chk("K3", "min(X, xs, mt, t) > 0", all(pos.values()),
        ", ".join(f"lo({k}) = {fmt_dec(v.lo)}" for k, v in
                  (("X", X), ("xs", xs), ("mt", mt), ("t", t))), "> 0",
        fmt_dec(min(v.lo for v in (X, xs, mt, t))))

    # --- endpoint totals T(f xta) = 1 + X + M3, mode 1 outside xset:
    # M3 = Cin + t (X m_nfw(x/xs)/mt - CRs), x <= xta so min(x, xta) = x.
    T = {}
    m_nfw = {}
    for f in FRACTIONS_EVAL:
        y = f * xta / xs                      # interval div; xs excludes 0 (lo > 0 by K3)
        assert y.lo > 0
        mn = m_nfw_iv(y)
        m_nfw[f] = mn
        M3 = Cin + t * (X * mn / mt - CRs)
        T[f] = 1 + X + M3
    A, B, Tend = T[F(4, 5)], T[F(24, 25)], T[F(1)]

    # --- mutation hooks (planted inputs; applied AFTER the smooth chain, BEFORE K9+)
    mutated = {"planted": None}
    if mutation == "low-muR":
        rM = rM * Iv.point(F(97, 100))
        mutated["planted"] = "rM' = rM * 97/100 (exact rational)"
    if mutation == "outer-jump":
        delta = Iv.point(F(1, 20))
        Tend = Tend + delta
        mutated["planted"] = ("thin shell of mass 1/20 (units of M) just inside R: "
                              "T'(R) = T(R) + 1/20, B unchanged")

    # --- SI conversion and benchmark stiffness
    R = xta * rM / Iv.point(MPC_EXACT)
    b = Iv.point(MU_BENCH) * R

    # --- K4: derivative sign throughout [0.96R, R] (pointwise certified bound)
    # dM3/dx = (t X/(xs mt)) * g(y), g(y) = y/(1+y)^2, y = x/xs running over the
    # annulus image [ (24/25) xta_lo / xs_hi , xta_hi / xs_lo ]. g is DECREASING for
    # y >= 1 (g' = (1-y)/(1+y)^3), so its minimum on the annulus is at the LARGEST y;
    # the coefficient's worst (smallest) corner uses lo(t) lo(X) / (hi(xs) hi(mt)).
    y_lo = F(24, 25) * xta.lo / xs.hi
    y_hi = xta.hi / xs.lo
    y_rng = Iv(y_lo, y_hi)
    gmin, yge1 = g_decreasing_min(y_rng)
    coeff_lo = (t.lo * X.lo) / (xs.hi * mt.hi)   # positive factors; worst corner
    L = Iv.point(coeff_lo * gmin)
    chk("K4", "derivative sign on [0.96R, R]: certified pointwise lower bound L > 0 "
        "(dM3/dx = (t X/(xs mt)) y/(1+y)^2, y>=1 certified, g decreasing)",
        L.lo > 0,
        f"L = {fmt_dec(L.lo)} (y range [{fmt_dec(y_rng.lo)}, {fmt_dec(y_rng.hi)}], "
        f"y >= 1: {yge1})", "> 0", fmt_dec(L.lo))
    out["K4_detail"] = {"L": L.lo, "y_lo": y_rng.lo, "y_hi": y_rng.hi}

    # --- K5..K9 endpoint premises
    chk("K5", "x = xta >= 112", xta.lo >= 112, f"x = [{fmt_dec(xta.lo)}, {fmt_dec(xta.hi)}]",
        "112", fmt_dec(xta.lo - 112))
    chk("K6", "muR >= 200: b = 198 R >= 200 (MKV1 conditional benchmark)",
        b.lo >= 200, f"b = [{fmt_dec(b.lo)}, {fmt_dec(b.hi)}]  (R = [{fmt_dec(R.lo)}, "
        f"{fmt_dec(R.hi)}] Mpc)", "200", fmt_dec(b.lo - 200))
    chk("K7", "T(R) >= 119", Tend.lo >= 119,
        f"T(R) = {fmt_iv(Tend)}", "119", fmt_dec(Tend.lo - 119))
    q = B - 1
    chk("K8", "q = B - 1 <= 120 (q >= 0 reported for the retention lemma)",
        q.hi <= 120, f"q = {fmt_iv(q)}  (lo(q) = {fmt_dec(q.lo)} >= 0: {q.lo >= 0})",
        "120", fmt_dec(120 - q.hi))
    gap = Tend - B
    chk("K9", "annulus increment 0 <= T(R) - T(0.96R) <= 104/100 (lower side = discrete "
        "derivative sign consumed as hmin; upper side = gap budget)",
        gap.lo >= 0 and gap.hi <= F(104, 100),
        f"T(R) - T(0.96R) = {fmt_iv(gap)}", "[0, 104/100]",
        f"lo slack {fmt_dec(gap.lo)}, hi slack {fmt_dec(F(104, 100) - gap.hi)}")

    # --- K10/K11: retention term, admissibility proxy, conclusion
    z = b / 25
    assert z.lo >= 0
    ch = cosh_iv(z)
    ret = q / ((F(24, 25) * ch))
    h = gap + ret
    x2_lo = xta.lo * xta.lo
    chk("K10", "admissibility proxy for |p| < 1: 0 <= h and h < x^2",
        h.lo >= 0 and h.hi < x2_lo,
        f"h = {fmt_iv(h)}  vs x^2 >= {fmt_dec(x2_lo)}", "[0, x^2)",
        fmt_dec(x2_lo - h.hi))
    # f = 1 - h/(T (1 - h/x^2)); on the certified domain f is minimized at
    # (h max, T min, x min) - monotone in each argument; the independent box is a
    # valid (slightly conservative) lower bound because widths are ~1e-30.
    # The domain h >= 0, h < x^2 is K10; if K10 fails there is no meaningful f and
    # K11 is reported FAIL rather than computed on a violated domain.
    if h.lo >= 0 and h.hi < x2_lo and Tend.lo > 0:
        denom = Tend.lo * (1 - h.hi / x2_lo)
        assert denom > 0
        f_worst = 1 - h.hi / denom
        fw_exact = (f"{f_worst.numerator}/{f_worst.denominator}"
                    if f_worst.denominator <= 10 ** 12 else "see json (outward 60-digit)")
        k11_meas = (f"f_worst = {fmt_dec(f_worst)} (exact rational {fw_exact})")
        k11_ok = f_worst >= F(99, 100)
        k11_slack = fmt_dec(f_worst - F(99, 100))
    else:
        f_worst = None
        k11_meas = "domain of f violated (K10 FAIL): h outside [0, x^2) or T <= 0"
        k11_ok = False
        k11_slack = "n/a"
    chk("K11", "conclusion f >= 99/100 (worst corner h_max, T_min, x_min)",
        k11_ok, k11_meas, "99/100", k11_slack)
    out["_vals"] = {"A": A, "B": B, "Tend": Tend, "q": q, "gap": gap, "h": h,
                    "b": b, "R": R, "f_worst": f_worst, "m_nfw": m_nfw,
                    "L": L.lo, "ch": ch, "mutated": mutated}
    return out


# ---------------------------------------------------------------- K12 verification only
def k12_checks(key, res, rows, unheld_lines):
    """Verification-only cross-checks; never part of a proof. Returns list of dicts."""
    v = res["_vals"]
    out = []

    def add(name, ok, detail):
        out.append({"name": name, "pass": bool(ok), "detail": detail})

    # V1: recomputed A, T vs prior export at unheld.py's own tolerance (rtol 0, atol 1e-10)
    exp_T = rows[key]["static"]["T"]
    dA = abs(float(v["A"].midpoint()) - exp_T[0])
    dT = abs(float(v["Tend"].midpoint()) - exp_T[1])
    add("V1 export match |A - static.T[0]|, |T(R) - static.T[1]| <= 1e-10",
        dA <= 1e-10 and dT <= 1e-10, f"dA = {dA:.3e}, dT = {dT:.3e}")
    # V2: fresh m_nfw(xta/xs) vs stored grid mt (rgk1_layout.py builds mt = m_nfw(xta/xs))
    # done by the caller with exact params; here we compare the chain's midpoint
    # V3: unheld.py stdout f values (rounded to 6 decimals there) vs our exact point value
    f_print = unheld_lines.get(key)
    if f_print is not None:
        df = abs(float(v["f_worst"]) - f_print)
        add("V3 unheld.py stdout f agreement <= 1e-6 (frozen tolerance; their print "
            "rounds to 6 decimals)", df <= 1e-6, f"|f_mine - f_printed| = {df:.3e}")
    else:
        add("V3 unheld.py stdout f agreement", None, "control capture not found; SKIP")
    # V4: MPC float literal vs exact decimal convention
    mpf = F(float(3.0857e22))
    dev = abs(mpf - MPC_EXACT)
    # 3.0857e22 lies in [2^74, 2^75): ulp = 2^(74-52) = 2^22, half-ulp = 2^21 m
    add("V4 MPC deviation |float(3.0857e22) - 30857*10^18| <= 2^21 m and relative "
        "impact on b <= 1e-12", dev <= F(2) ** 21 and dev / MPC_EXACT <= F(1, 10 ** 12),
        f"dev = {float(dev):.6e} m, relative = {float(dev / MPC_EXACT):.3e}")
    return out


def parse_unheld_capture(path):
    """parse the control capture: key -> (R, b, B, T, f) as floats (verification only)"""
    lines = {}
    if not Path(path).exists():
        return lines
    for ln in Path(path).read_text().splitlines():
        m = re.match(r"^([cmp]\|(?:canonical|alt))\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$",
                     ln.strip())
        if m:
            k = m.group(1)
            lines[k] = float(m.group(6))
    return lines


# ---------------------------------------------------------------- main
def main(argv):
    import numpy as np
    mutate = None
    if "--mutate" in argv:
        mutate = argv[argv.index("--mutate") + 1]
    assert mutate in (None, "low-muR", "outer-jump"), f"unknown mutation {mutate}"

    grid = np.load(REPO / GRID_REL)
    LMG, ZG = grid["LMG"], grid["ZG"]
    i, = np.flatnonzero(LMG == 10.75)
    j, = np.flatnonzero(np.isclose(ZG, .3, rtol=0, atol=1e-12))
    assert LMG[i] == 10.75 and abs(float(ZG[j]) - 0.3) <= 1e-12

    # structural asserts replicated from unheld.py (bin/tenths/shell/donor)
    w = json.loads((REPO / COMP_REL).read_text())
    k_bin = int(np.searchsorted(w["log10_Mb_edges"], 10.75, side="right")) - 1
    assert w["shell_edges"][-1] <= 0.8 and w["donor_edges"][0] == 1
    assert sum(w["tenths_of_XMb"][k_bin]) == 10

    rows = json.loads((REPO / COMP_RES_REL).read_text())["rows"]
    unheld_f = parse_unheld_capture(CONTROL_CAPTURE)

    anchors = {rel(p): sha256_16(REPO / rel_p) for rel_p, p in
               [(GRID_REL, REPO / GRID_REL), (EVAL_REL, REPO / EVAL_REL),
                (UNHELD_REL, REPO / UNHELD_REL), (LEAN_REL, REPO / LEAN_REL),
                (COMP_RES_REL, REPO / COMP_RES_REL), (COMP_REL, REPO / COMP_REL)]}

    print(f"QW4_GRID_RATIONALS certification run (mutation: {mutate or 'none'})")
    print(f"node: LMG[{i}] == 10.75 exactly, ZG[{j}] == {float(ZG[j])!r} "
          f"(|ZG-0.3| <= 1e-12 as in unheld.py); bin k = {k_bin}, tenths sum = 10")
    print(f"method: exact rational interval arithmetic; series tails < 2^-120; "
          f"MPC = 30857*10^18 m exact; printed decimals outward-rounded")
    print(f"anchors sha256[0:16]: " + ", ".join(f"{k}={v}" for k, v in anchors.items()))
    print()

    results = {"six_cases": [], "mutants": {}, "controls": {}, "anchors_sha256_16": anchors}
    all_ok = True

    if mutate is None:
        # ---- six cases, two passes each
        for foot in FOOTS:
            fi = list(grid["foots"]).index(foot)
            for var in VARS:
                vi = list(grid["variants"]).index(var)
                key = f"{var}|{foot}"
                params = {kk: F(float(grid[kk][fi, vi, i, j])) for kk in KEYS}
                res_pt = chain(params, robust=False)
                res_rb = chain(params, robust=True)
                v12 = k12_checks(key, res_pt, rows, unheld_f)
                # V2: stored mt vs fresh log enclosure (relative)
                mt_stored = params["mt"]
                mn_fresh = res_pt["_vals"]["m_nfw"][F(1)]
                rel_dev = abs(float(mn_fresh.midpoint()) - float(mt_stored)) / float(mt_stored)
                v12.append({"name": "V2 stored mt vs fresh m_nfw(xta/xs) relative "
                                    "difference <= 1e-12",
                            "pass": rel_dev <= 1e-12, "detail": f"rel dev = {rel_dev:.3e}"})
                case_ok = all(res_pt[c]["pass"] for c in
                              ("K1", "K2", "K3", "K4", "K5", "K6", "K7", "K8", "K9",
                               "K10", "K11"))
                rob_ok = all(res_rb[c]["pass"] for c in
                             ("K1", "K2", "K3", "K4", "K5", "K6", "K7", "K8", "K9",
                              "K10", "K11"))
                v12_ok = all(x["pass"] for x in v12 if x["pass"] is not None)
                # FROZEN_CRITERIA sec 6: the VERDICT rests on K1-K11 (both passes);
                # K12 is verification-only but still gates the run's exit code.
                verdict = "ENCLOSED" if (case_ok and rob_ok) else "NOT ENCLOSED"
                all_ok &= (verdict == "ENCLOSED") and v12_ok
                print_case(key, foot, var, params, res_pt, res_rb, v12, verdict)
                results["six_cases"].append(serialize_case(key, foot, var, params, res_pt,
                                                           res_rb, v12, verdict))
        # ---- mutants run internally; each MUST be caught
        for m_name, expect_cid in (("low-muR", "K6"), ("outer-jump", "K9")):
            caught, detail = run_mutant_internal(m_name, expect_cid)
            results["mutants"][m_name] = detail
            all_ok &= caught
            print()
            print(f"MUTANT {m_name}: {'CAUGHT' if caught else 'NOT CAUGHT (twin passed - '
                                                          'criteria wrong!)'}: {detail}")
        results["controls"] = {
            "C0": {"what": "python3 -B astra_63_push/unheld.py replay capture",
                   "file": rel(CONTROL_CAPTURE), "status": "see run log"},
            "C1": {"what": "this script exits 0 with six ENCLOSED and both mutants caught",
                   "status": "computed below"},
            "C2": {"what": "qw4_rational_enclose.py --selftest agrees with math.*",
                   "file": rel(HERE / "control_C2_enclosure_selftest.out"),
                   "status": "captured by runner"}}
    else:
        caught, detail = run_mutant_internal(mutate,
                                             "K6" if mutate == "low-muR" else "K9")
        print(f"MUTANT {mutate}: {'CAUGHT' if caught else 'NOT CAUGHT'}: {detail}")
        results["mutants"][mutate] = detail
        all_ok = caught

    # ---- C0 control verification: the unheld.py replay capture must hold six rows
    # whose printed f values span THEORY.md's quoted range 0.990827 to 0.991111.
    c0_rows = {}
    if CONTROL_CAPTURE.exists():
        for ln in CONTROL_CAPTURE.read_text().splitlines():
            m = re.match(r"^([cmp]\|(?:canonical|alt))\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$",
                         ln.strip())
            if m:
                c0_rows[m.group(1)] = [float(m.group(g)) for g in range(2, 7)]
    c0_ok = (len(c0_rows) == 6 and
             all(0.990827 - 5e-7 <= r[4] <= 0.991111 + 5e-7 for r in c0_rows.values()))
    print(f"C0 control (unheld.py replay capture): {'VERIFIED' if c0_ok else 'FAIL'} "
          f"- {len(c0_rows)} rows parsed, f range check vs THEORY.md 0.990827..0.991111")
    all_ok &= c0_ok

    # post-run anchors identical?
    anchors_after = {rel(p): sha256_16(REPO / rel_p) for rel_p, p in
                     [(GRID_REL, REPO / GRID_REL), (EVAL_REL, REPO / EVAL_REL),
                      (UNHELD_REL, REPO / UNHELD_REL), (LEAN_REL, REPO / LEAN_REL),
                      (COMP_RES_REL, REPO / COMP_RES_REL), (COMP_REL, REPO / COMP_REL)]}
    same = anchors_after == anchors
    print(f"\nanchors unchanged before/after run: {same}")
    all_ok &= same
    mem = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # macOS reports ru_maxrss in BYTES; Linux in KiB
    mem_mib = mem / (1024 * 1024) if sys.platform == "darwin" else mem / 1024
    print(f"peak resident memory: {mem_mib:.1f} MiB (ru_maxrss={mem}, platform={sys.platform})")

    if mutate is None:
        results["all_ok"] = bool(all_ok)
        results["controls"]["C0"]["status"] = "VERIFIED" if c0_ok else "FAIL (see run log)"
        results["controls"]["C1"]["status"] = ("PASS" if all_ok else
                                               "FAIL (see run log; exit code mirrors this)")
        results["scope"] = ("99% floor applies only for muR >= 200 and the stated force "
                            "assumptions (THEORY.md); neither an infall speed nor an "
                            "early-coldness claim at z = 0.3; mu = 198/Mpc is MKV1's "
                            "conditional constant-stiffness benchmark.")
        results["termination_line"] = TERMINATION
        jp = HERE / "QW4_GRID_RATIONALS_results.json"
        jp.write_text(json.dumps(results, indent=1, default=str) + "\n")
        print(f"wrote {rel(jp)}")
        print()
        print(TERMINATION)
        return 0 if all_ok else 1
    else:
        print()
        if caught:
            print("VERDICT: PREMISE FAILS (planted) - the twin fails on content; "
                  "nonzero exit per FROZEN_CRITERIA section 7. The catching number "
                  "is printed above per case.")
            print(TERMINATION)
            return 2
        print("VERDICT: TWIN PASSED ON PLANTED CONTENT - the criteria were wrong; "
              "this must be said in DEPARTURES.md, never silently relaxed.")
        print(TERMINATION)
        return 4


def run_mutant_internal(m_name, expect_cid):
    """Run one planted mutant over all six cases; caught iff the expected premise fails
    in EVERY case (and nothing contradicts the planting). Returns (caught, detail)."""
    import numpy as np
    grid = np.load(REPO / GRID_REL)
    i, = np.flatnonzero(grid["LMG"] == 10.75)
    j, = np.flatnonzero(np.isclose(grid["ZG"], .3, rtol=0, atol=1e-12))
    caught_all = True
    per_case = []
    for foot in FOOTS:
        fi = list(grid["foots"]).index(foot)
        for var in VARS:
            vi = list(grid["variants"]).index(var)
            key = f"{var}|{foot}"
            params = {kk: F(float(grid[kk][fi, vi, i, j])) for kk in KEYS}
            res = chain(params, robust=False, mutation=m_name)
            failed = [c for c in ("K1", "K2", "K3", "K4", "K5", "K6", "K7", "K8", "K9",
                                  "K10", "K11") if not res[c]["pass"]]
            hit = (expect_cid in failed)
            caught_all &= hit
            num = res[expect_cid]
            per_case.append({"key": key, "expected_premise_failed": hit,
                             "failed_checks": failed,
                             "catching_number": num["measured"],
                             "threshold": num["threshold"]})
            print(f"  [{m_name}] {key}: premise {expect_cid} {'FAILS as planted' if hit else 'still passes - NOT CAUGHT'}"
                  f" | measured {num['measured']} | threshold {num['threshold']}")
    detail = {"planted": ("rM' = rM * 97/100" if m_name == "low-muR" else
                          "shell 1/20 just inside R: T'(R) = T(R) + 1/20"),
              "expected_premise": expect_cid,
              "per_case": per_case, "caught_in_all_six": caught_all}
    return caught_all, detail


def print_case(key, foot, var, params, res_pt, res_rb, v12, verdict):
    print(f"=== case {key}  (footing {foot}, variant {var}) ===")
    print("  inputs (exact float64 bit-pattern rationals; robust 12-digit enclosures "
          "bracketed):")
    for kk in KEYS:
        rb = robust_decimal_enclose(params[kk], 12) if kk != "mode" else None
        extra = f"  robust [{fmt_dec(rb.lo, 12)}, {fmt_dec(rb.hi, 12)}]" if rb else ""
        print(f"    {kk:5s} = {fmt_dec(params[kk])}{extra}")
    for cid in ("K1", "K2", "K3", "K4", "K5", "K6", "K7", "K8", "K9", "K10", "K11"):
        c = res_pt[cid]
        rb_ok = res_rb[cid]["pass"]
        print(f"  {cid:3s} [{'PASS' if c['pass'] else 'FAIL'} | robust {'PASS' if rb_ok else 'FAIL'}] "
              f"{c['desc']}")
        print(f"       measured: {c['measured']}")
        print(f"       threshold: {c['threshold']}   slack: {c['slack']}")
    print("  K12 verification-only (never part of a proof):")
    for x in v12:
        st = "PASS" if x["pass"] else ("SKIP" if x["pass"] is None else "FAIL")
        print(f"    [{st}] {x['name']}: {x['detail']}")
    print(f"  VERDICT {key}: {verdict}")
    print()


def serialize_case(key, foot, var, params, res_pt, res_rb, v12, verdict):
    def iv_ser(iv):
        return {"lo": fmt_outward(iv.lo, 60, -1), "hi": fmt_outward(iv.hi, 60, +1),
                "lo_dec": fmt_dec(iv.lo, 25), "hi_dec": fmt_dec(iv.hi, 25)}
    v = res_pt["_vals"]
    return {
        "key": key, "footing": foot, "variant": var, "verdict": verdict,
        "inputs_exact_float_bitpatterns": {kk: str(params[kk]) for kk in KEYS},
        "checks": {cid: {"desc": res_pt[cid]["desc"], "pass": res_pt[cid]["pass"],
                         "measured": res_pt[cid]["measured"],
                         "threshold": res_pt[cid]["threshold"],
                         "slack": res_pt[cid]["slack"],
                         "robust_pass": res_rb[cid]["pass"]}
                   for cid in ("K1", "K2", "K3", "K4", "K5", "K6", "K7", "K8", "K9",
                               "K10", "K11")},
        "bounds": {
            "R_Mpc": iv_ser(v["R"]), "b": iv_ser(v["b"]), "A_T08R": iv_ser(v["A"]),
            "B_T096R": iv_ser(v["B"]), "T_R": iv_ser(v["Tend"]), "q": iv_ser(v["q"]),
            "gap_T_minus_B": iv_ser(v["gap"]), "h": iv_ser(v["h"]),
            "cosh_b_over_25": iv_ser(v["ch"]),
            "derivative_lower_bound_L": fmt_outward(v["L"], 60, -1),
            "f_worst_outward_60": (fmt_outward(v["f_worst"], 60, -1)
                                   if v["f_worst"] is not None else None),
            "f_worst_dec": (fmt_dec(v["f_worst"], 25)
                            if v["f_worst"] is not None else None),
            "m_nfw_enclosures": {str(f): iv_ser(mn) for f, mn in v["m_nfw"].items()},
        },
        "verification_only_K12": v12,
    }


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))

# The termination line, verbatim, at the physical end of this deliverable:
"""
qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
"""
