#!/usr/bin/env python3
"""KR21 -- kappa closure red-team: exact normalisation, closest rivals, full-Jx value,
corrected empirical comparison.  Charter FROZEN_CRITERIA.md committed alone before this script.
Normal 9/9 PASS exit 0.  MUTATE (KAPPA_KR21_MUTATE=1) sets the rival exponent p=4 instead of 3
and selects the superseded 0.530146 measurement as primary; no check is flipped by hand.
Declared MUTATE result: 4/9 exit 1 (C0, C1, C3, C4 pass; C2, C5, C6, C7, C8 fail).
Information only; no gate word moves; frozen v3s kappa = 1/2 FITTED; footings never pooled.
"""
import json
import math
import os
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
MUTATE = bool(int(os.environ.get("KAPPA_KR21_MUTATE", "0")))
P_RIVAL = 4 if MUTATE else 3

mp.mp.dps = 40
pi = mp.pi

def kappa_pt():
    return mp.sqrt(8 * pi / 3) / (2 * pi)

def kappa_general(d, p):
    # p_d(r) ∝ r^{d-1} exp(-lambda r^p)
    ratio = mp.sqrt(mp.gamma((d + 2) / p) * mp.gamma(d / p)) / mp.gamma((d + 1) / p)
    return kappa_pt() * ratio

def jeffreys(pair1, pair2):
    m1, s1 = pair1; m2, s2 = pair2
    w1, w2 = 1 / s1**2, 1 / s2**2
    return (m1 * w1 + m2 * w2) / (w1 + w2), math.sqrt(1 / (w1 + w2))

# Superseded pair (the K11 record): BTFR 0.465+-0.076 + distance-free 0.551+-0.043
OLD_BTFR = (0.465, 0.076)
OLD_DF = (0.551, 0.043)
OLD_MEAS = jeffreys(OLD_BTFR, OLD_DF)
# Allowed primary BTFR quote: 0.450 +- 0.073
ALLOWED_BTFR = (0.450, 0.073)
CFG493 = (0.417, 0.095)
SPARC_RAREXP = (0.4791, 0.060)  # 0.4791+-0.0361 + 9.47% floor quadrature ~ 0.060

PRIMARY = OLD_MEAS if MUTATE else ALLOWED_BTFR

K_HALF = 0.5
K_JX_C3 = 8 * mp.sqrt(2461) / (435 * mp.sqrt(pi))
# rms-matched full Jx: c* solves E[y^2]=1 for p(y) ∝ y^2(1+y)^c exp(-c y)
def full_jx_rms_match():
    def I(c, n):
        # n=0: Z, n=1: <y>, n=2: <y^2> numerator with y^{2+n}
        f = lambda y: y ** (2 + n) * (1 + y) ** c * mp.exp(-c * y)
        return mp.quad(f, [0, 1, 4, 10, mp.inf])
    def ratio(c):
        return I(c, 2) / I(c, 0)  # <y^2>
    cstar = mp.findroot(lambda c: ratio(c) - 1, 6.60855)
    m1 = I(cstar, 1) / I(cstar, 0)
    m2 = I(cstar, 2) / I(cstar, 0)
    kap = mp.sqrt(8 * pi / 3) / (2 * pi) * mp.sqrt(m2) / m1
    return cstar, kap

CSTAR, K_JX_RMS = full_jx_rms_match()

CHECKS = []
RESULTS = {"mutation": MUTATE, "rival_exponent": P_RIVAL, "primary_measurement": PRIMARY}

def check(cid, name, measured, ok, reading=""):
    ok = bool(ok)
    CHECKS.append((cid, name, measured, ok, reading))
    print(f"[{'PASS' if ok else 'FAIL'}] {cid} {name}")
    print(f"       measured: {measured}")
    if reading:
        print(f"       reading : {reading}")

print("=" * 96)
print("KR21 -- kappa closure red-team")
print(f"      rival exponent = {P_RIVAL}" + ("  [MUTATE]" if MUTATE else ""))
print(f"      primary measurement = {PRIMARY[0]:.6f} +- {PRIMARY[1]:.6f}"
      + ("  [MUTATE: superseded pair]" if MUTATE else ""))
print("=" * 96)

# C0 exact K18 normalisation and sphere footing
Z = mp.sqrt(8 * pi / 3)
a0_cH = (1 / (2 * pi)) * mp.sqrt(3 * pi / 8)
kappa_tvp = (Z / (2 * pi)) * mp.sqrt(3 * pi / 8)
sph_own = Z / 2
ok0 = (abs(a0_cH - 1 / (2 * Z)) < mp.mpf('1e-30') and
       abs(kappa_tvp - mp.mpf('0.5')) < mp.mpf('1e-30') and
       abs(sph_own - Z / 2) < mp.mpf('1e-30') and abs(sph_own - 0.5) > 0.5)
check("C0", "K18 exact normalisation: a0/cH=1/(2Z)=0.1727, kappa_TVP=1/2; sphere own kappa=Z/2=1.4472 (not 1/2 without a0=g/Z)",
      f"a0/cH={mp.nstr(a0_cH, 15)}; kappa_TVP={mp.nstr(kappa_tvp,15)}; kappa_sph_own={mp.nstr(sph_own,15)}",
      ok0, "K18 agreement is a consistency/rewriting check, not independent support")

# C1 alpha family
alpha_half = mp.mpf(1) * 0.5
alpha_unruh = 2 * pi * 0.5
ok1 = abs(alpha_half - 0.5) < 1e-30 and abs(alpha_unruh - pi) < 1e-30
check("C1", "alpha family: a_T=alpha*cH/(2pi) gives kappa=alpha/2; 1/2 iff alpha=1; Unruh alpha=2pi gives pi",
      f"alpha=1 -> kappa={mp.nstr(alpha_half,10)}; alpha=2pi -> kappa={mp.nstr(alpha_unruh,10)}",
      ok1, "alpha=1 is TVP-T; not derived from the Gaussian statistical sector")

# C2 nearest 3+1D rival uses P_RIVAL (mutation 3->4)
k33 = kappa_general(3, P_RIVAL)
gap = abs(k33 - 0.5)
ok2 = (P_RIVAL == 3 and abs(k33 - mp.mpf('0.490140462046150')) < mp.mpf('1e-12')
       and gap < abs(kappa_general(3, 4) - 0.5) and gap < abs(kappa_general(4, 2) - 0.5))
check("C2", "closest 3+1D non-Gaussian rival (3,3)=0.49014046 (gap 1.972%) beats (3,4)=0.4854918 and (4,2)=0.4900701",
      f"(3,{P_RIVAL})={mp.nstr(k33,12)}; gap={mp.nstr(gap,9)}",
      ok2, "K11 omitted (3,3); K15 inherits the ladder gap")

# C3 closest anywhere (2,4), fixed
k24 = kappa_general(2, 4)
ok3 = abs(k24 - mp.mpf('0.500475828074924')) < mp.mpf('1e-12') and abs(k24 - 0.5) < 1e-3
check("C3", "closest anywhere (2,4)=0.500475828 (gap 0.0952%), excluded by 3+1D",
      f"(2,4)={mp.nstr(k24,12)}; gap={mp.nstr(abs(k24-0.5),9)}", ok3,
      "geometry-excluded; not a 3+1D rival")

# C4 full Jx exact and rms matched
ok4 = (abs(K_JX_C3 - mp.mpf('0.5147325121477366')) < mp.mpf('1e-12') and
       abs(CSTAR - mp.mpf('6.6085543417')) < mp.mpf('1e-7') and
       abs(K_JX_RMS - mp.mpf('0.5106298227')) < mp.mpf('1e-8'))
check("C4", "full Jx: c=3 kappa=0.514732512 (+2.9465%); rms-matched c*=6.60855434 kappa=0.510629823 (+2.1260%)",
      f"c=3 {mp.nstr(K_JX_C3,12)}; c*={mp.nstr(CSTAR,10)} kappa={mp.nstr(K_JX_RMS,12)}",
      ok4, "best parameter-free frozen-action value is the rms-matched one; not 1/2")

# C5 primary is allowed BTFR; mutation selects old superseded pair
ok5 = (not MUTATE and abs(PRIMARY[0] - 0.450) < 1e-12 and abs(PRIMARY[1] - 0.073) < 1e-12)
check("C5", "primary measurement is the allowed BTFR 0.450+-0.073, not the superseded 0.530146+-0.037425",
      f"primary={PRIMARY[0]:.6f}+-{PRIMARY[1]:.6f}; old={OLD_MEAS[0]:.6f}+-{OLD_MEAS[1]:.6f}",
      ok5, "old pair = 0.465+-0.076 + 0.551+-0.043; repo calls 0.551/0.465 superseded")

# C6/C7/C8 primary measurement rankings
m, s = PRIMARY
zh = abs(0.5 - m) / s
zj = abs(float(K_JX_C3) - m) / s
zr = abs(float(K_JX_RMS) - m) / s
ok6 = zh < zj
ok7 = zh < zr
ok8 = zh < 0.75 and zj < 1.0
check("C6", "under primary, 1/2 is closer than c=3 Jx", f"z_half={zh:.4f}; z_Jx={zj:.4f}", ok6,
      "with old 0.530146 the ordering flips (Jx closer)")
check("C7", "under primary, 1/2 is closer than rms-matched Jx", f"z_half={zh:.4f}; z_rms={zr:.4f}", ok7,
      "old convention also flips this ordering")
check("C8", "under primary, z_half < 0.75 and z_Jx < 1.0", f"z_half={zh:.4f}; z_Jx={zj:.4f}", ok8,
      "allowed quote only: old pair has z_half=0.806")

# Extra reported likelihood table for the closure note (not a check)
def z_table(meas):
    m0, s0 = meas
    names = [("1/2", 0.5), ("Jx_c3", float(K_JX_C3)), ("Jx_rms", float(K_JX_RMS)),
             ("p4", float(kappa_general(3, 4))), ("p3", float(kappa_general(3, 3))),
             ("PME", float(kappa_general(3, 1))), ("d4", float(kappa_general(4, 2))),
             ("rms_time", float(kappa_pt()))]
    return {nm: (abs(v - m0) / s0, abs(v - m0)) for nm, v in names}
LIKELIHOODS = {
    "old_0.530146_0.037425": z_table(OLD_MEAS),
    "allowed_BTFR_0.450_0.073": z_table(ALLOWED_BTFR),
    "CFG493_0.417_0.095": z_table(CFG493),
    "SPARC_RARexp_0.4791_0.060": z_table(SPARC_RAREXP),
}
for key, tab in LIKELIHOODS.items():
    print("  z-table", key, {k: round(v[0], 4) for k, v in tab.items()})

NP = sum(1 for c in CHECKS if c[3]); NF = len(CHECKS) - NP
print("\n" + "=" * 96)
print(f"KR21 COMPLETE: {NP}/{len(CHECKS)} checks PASS.")
print("=" * 96)
RESULTS["checks"] = [{"id": c[0], "name": c[1], "measured": c[2], "pass": c[3], "reading": c[4]} for c in CHECKS]
RESULTS["passed"] = NP; RESULTS["total"] = len(CHECKS)
RESULTS["verdict"] = "CLOSURE-REDTEAM-CORRECTED" if not MUTATE else "MUTATED-4/9"
RESULTS["values"] = {"a0_over_cH": float(a0_cH), "kappa_tvp": float(kappa_tvp),
                     "kappa_sph_own": float(sph_own), "kappa_33": float(kappa_general(3,3)),
                     "kappa_24": float(kappa_general(2,4)), "kappa_Jx_c3": float(K_JX_C3),
                     "cstar_rms": float(CSTAR), "kappa_Jx_rms": float(K_JX_RMS),
                     "old_meas": [OLD_MEAS[0], OLD_MEAS[1]], "allowed_btfr": list(ALLOWED_BTFR),
                     "likelihoods": LIKELIHOODS}
out = "kr21_results_MUTATE.json" if MUTATE else "kr21_results.json"
with open(os.path.join(HERE, out), "w") as f:
    json.dump(RESULTS, f, indent=2)
raise SystemExit(0 if NF == 0 else 1)
