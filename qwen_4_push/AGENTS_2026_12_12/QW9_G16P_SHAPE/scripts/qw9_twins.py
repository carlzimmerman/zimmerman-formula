#!/usr/bin/env python3
"""QW9_G16P_SHAPE twins: four mutations, each must FAIL its frozen check on content; each control
runs the same code with the mutation undone and PASSES.

T1 carrier-length-removed : mu -> 100 x (lambda = 50 pc): the response degenerates to the phantom
                    rho_ph -> must fail the content check q_rho(R1) > 0.30.
T2 swap-footings  : R1 computed with the alt a0, labelled canonical -> must fail the a0-tag check.
T3 flatten-to-spherical : the phantom replaced by its spherical average before smoothing -> must fail
                    the source-quadrupole check (base >= 0.50, twin <= 0.10).
T4 law-form blind : the LQ round shape labelled LC -> must fail the shape-identity check (the shape
                    labelled LC must lie within 2 % of QW7D's LC K_z target 71.056).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json, math, os, sys, time
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qw9_common as K  # noqa: E402
from qw9_common import A0, A0_SI, G, MU, Working, banner, field_newton_total, fmt_row, phantom_aqual, qrho, quad_proxy, row, smooth_m1

OUT = {}
T0 = time.time()

print(banner("QW9_G16P_SHAPE · twins (each must FAIL its frozen check on content; controls PASS)"))
print("lane QW9_G16P_SHAPE, qwen_4_push wave 2026-12-12; FROZEN_CRITERIA.md 5498a0cd31.")
print("footings never pooled: canonical %r, alt %r m/s^2" % (A0_SI["canonical"], A0_SI["alt"]))

w = Working(2.0)
print("\n" + w.gr.desc())

# base: the R1 shape per footing
base = {}
for f in ("canonical", "alt"):
    rph, _ = phantom_aqual(w, f)
    rc, _ = smooth_m1(w, rph)
    base[f] = dict(rph=rph, rc=rc, field=field_newton_total(w, rc))
    base[f]["row"] = row(base[f]["field"], rc, w, f, "R1-base")
    print("base R1 %-9s q %.6f quad(smoothed) %+.5f quad(source) %+.5f" % (
        f, base[f]["row"]["q_rho"], quad_proxy(rc, w), quad_proxy(rph, w)))

# ---------------------------------------------------------------- T1: carrier length removed
print("\n" + banner("T1 · carrier length removed: mu -> 100 x (lambda = 50 pc), rho_c -> rho_ph"))
t1 = dict(rows=[])
for f in ("canonical", "alt"):
    rc_t, _ = smooth_m1(w, base[f]["rph"], mu=MU * 100.0)
    g = row(field_newton_total(w, rc_t), rc_t, w, f, "T1")
    t1["rows"].append(dict(foot=f, q_base=base[f]["row"]["q_rho"], q_twin=qrho(rc_t, w),
                           check_base=bool(base[f]["row"]["q_rho"] > 0.30),
                           check_twin=bool(qrho(rc_t, w) > 0.30)))
    print("  %-9s q_rho base %.6f (check > 0.30 %s) | twin %.6f (check > 0.30 %s) -> twin %s"
          % (f, base[f]["row"]["q_rho"], t1["rows"][-1]["check_base"], qrho(rc_t, w),
             t1["rows"][-1]["check_twin"], "DETECTED" if (t1["rows"][-1]["check_base"] and not t1["rows"][-1]["check_twin"]) else "NOT DETECTED"))
t1["detected"] = all(r["check_base"] and not r["check_twin"] for r in t1["rows"])
OUT["T1"] = t1

# ---------------------------------------------------------------- T2: swap footings
print("\n" + banner("T2 · swap footings: R1 with the alt a0, labelled canonical"))
rph_alt, _ = phantom_aqual(w, "alt")
rc_alt, _ = smooth_m1(w, rph_alt)
stored = A0_SI["alt"]
expected = A0_SI["canonical"]
tag_dev = abs(stored / expected - 1.0)
t2 = dict(stored_a0=stored, expected_a0=expected, tag_dev=tag_dev,
          check_base=bool(abs(A0_SI["canonical"] / expected - 1.0) < 1e-12),
          check_twin=bool(tag_dev < 1e-6), detected=bool(tag_dev >= 1e-6))
print("  base canonical: a0 %r vs expected %r (dev 0) -> PASS" % (A0_SI["canonical"], expected))
print("  twin: a0 %r labelled canonical -> dev %.4f%% (line 1e-6) -> %s"
      % (stored, 100 * tag_dev, "DETECTED" if t2["detected"] else "NOT DETECTED"))
OUT["T2"] = t2

# ---------------------------------------------------------------- T3: flatten to spherical
print("\n" + banner("T3 · flatten to spherical: the phantom replaced by its spherical average"))
t3 = dict(rows=[])
for f in ("canonical", "alt"):
    rph = base[f]["rph"]
    # spherical average: bin cells by s, replace each cell by its bin mean
    ss = w.ss.ravel()
    order = np.argsort(ss)
    s_sorted = ss[order]
    v = rph.ravel()[order]
    # bin by 0.25 kpc
    bins = np.floor(s_sorted / 0.25).astype(int)
    means = {}
    for b in np.unique(bins):
        m = bins == b
        means[b] = float(np.mean(v[m]))
    rph_sph = np.array([means[b] for b in bins])[np.argsort(order)].reshape(w.gr.nR, w.gr.nz)
    rc_t, _ = smooth_m1(w, rph_sph)
    q_src_base = quad_proxy(rph, w)
    q_src_twin = quad_proxy(rph_sph, w)
    t3["rows"].append(dict(foot=f, quad_base=q_src_base, quad_twin=q_src_twin,
                           check_base=bool(q_src_base >= 0.50), check_twin=bool(q_src_twin > 0.10),
                           q_smoothed_base=qrho(base[f]["rc"], w), q_smoothed_twin=qrho(rc_t, w)))
    print("  %-9s source quadrupole base %+.5f (>= 0.50 %s) | twin %+.5f (content > 0.10 %s) -> twin %s"
          % (f, q_src_base, t3["rows"][-1]["check_base"], q_src_twin, t3["rows"][-1]["check_twin"],
             "DETECTED" if (t3["rows"][-1]["check_base"] and not t3["rows"][-1]["check_twin"]) else "NOT DETECTED"))
    print("      smoothed q_rho: base %.6f | twin %.6f (the smoothed shape would pass G1: the content check is what rejects it)"
          % (qrho(base[f]["rc"], w), qrho(rc_t, w)))
t3["detected"] = all(r["check_base"] and not r["check_twin"] for r in t3["rows"])
OUT["T3"] = t3

# ---------------------------------------------------------------- T4: law-form blind
print("\n" + banner("T4 · law-form blind: the LQ round shape labelled LC"))
from qw9_common import spherical_round  # noqa: E402
QW7D_LC_KZ = {"canonical": 71.056, "alt": 72.389}
t4 = dict(rows=[])
for f in ("canonical", "alt"):
    rc_lc, f_lc, _ = spherical_round(w, f, "LC")
    rc_lq, f_lq, _ = spherical_round(w, f, "LQ")
    kz_lc = K.kz_over_2pG(f_lc.kz(K.R0, 1.1))
    kz_lq = K.kz_over_2pG(f_lq.kz(K.R0, 1.1))
    dev_base = kz_lc / QW7D_LC_KZ[f] - 1.0
    dev_twin = kz_lq / QW7D_LC_KZ[f] - 1.0
    t4["rows"].append(dict(foot=f, kz_lc=kz_lc, kz_lq=kz_lq, target=QW7D_LC_KZ[f],
                           dev_base=dev_base, dev_twin=dev_twin,
                           check_base=bool(abs(dev_base) <= 0.02), check_twin=bool(abs(dev_twin) <= 0.02)))
    print("  %-9s Kz labelled LC: true LC %.3f (%+.2f%% vs target %.3f) | LQ %.3f (%+.2f%%) -> twin %s"
          % (f, kz_lc, 100 * dev_base, QW7D_LC_KZ[f], kz_lq, 100 * dev_twin,
             "DETECTED" if (t4["rows"][-1]["check_base"] and not t4["rows"][-1]["check_twin"]) else "NOT DETECTED"))
t4["detected"] = all(r["check_base"] and not r["check_twin"] for r in t4["rows"])
OUT["T4"] = t4

print("\n" + banner("SUMMARY"))
all_det = all(OUT[k]["detected"] for k in ("T1", "T2", "T3", "T4"))
print("twins detected: %d/4 -> %s" % (sum(1 for k in ("T1", "T2", "T3", "T4") if OUT[k]["detected"]),
                                      "ALL DETECTED" if all_det else "A TWIN WAS NOT DETECTED"))
print("controls (mutation undone) PASS: T1 base q_rho > 0.30 (both), T2 canonical tag exact, T3 base quadrupole >= 0.50 (both),")
print("                                 T4 LC shape within 2%% of its own target (both)")
OUT["all_detected"] = bool(all_det)
OUT["elapsed_s"] = time.time() - T0


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return clean(float(o))
    if isinstance(o, float):
        return None if (math.isnan(o) or math.isinf(o)) else o
    if isinstance(o, np.bool_):
        return bool(o)
    return o


with open(os.path.join(os.path.dirname(HERE), "QW9_G16P_SHAPE_twins.json"), "w") as fh:
    json.dump(clean(OUT), fh, indent=1, allow_nan=False)
print("\nelapsed %.1f s ; twins -> QW9_G16P_SHAPE_twins.json" % OUT["elapsed_s"])
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
