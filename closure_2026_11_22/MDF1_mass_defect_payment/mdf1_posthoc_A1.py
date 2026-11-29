"""MDF1 POST HOC amendment A1 (AMENDMENTS.md; written after the as-frozen numbers). The frozen KA-W compared the law-layout
E_W (held charge C_law(R_k), C*'s S3) with ACT2's L2 U_P, but ACT2's L2 holds C_R(<R_k) on the law profile:
X2(x) = min(X_law(x), C_R_k) (act2_numbers.py:87). This script (i) reproduces ACT2's L2 U_P with ACT2's own definition and
this lane's integrator (KA-W'), (ii) checks that KA-W's failure sits only in cells where C_R_k < C_law(R_k), and (iii)
re-grades M2 with the frozen thresholds (the M2 values themselves are unchanged). Reported, not a frozen grade.
Usage: nice -n 19 python3 -I -B mdf1_posthoc_A1.py RRG1_JSON ACT2_JSON NUMBERS_JSON OUT.json
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, math, time
from scipy.integrate import quad
T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
RRG, ACT, NUM, OUTF = sys.argv[1:5]
rrg = json.load(open(RRG))["rows"]; act = json.load(open(ACT))["cells"]; num = json.load(open(NUM))
def Xlaw(x): return 2 * x * x / (math.sqrt(1 + 4 * x * x) + 1)
def w(s): return -s - math.log1p(-s)
qd = lambda f, a, b: quad(f, a, b, limit=500, epsabs=1e-13, epsrel=1e-11)[0]
rows = []; mx = 0.0; fail_only_short = True
for a in act:
    if a["logMb"] not in (9.4, 10.45): continue
    r = rrg["%s|z%.1f|k%d|%s" % (a["footing"], a["z"], a["k"], a["logMb"])]
    xk = r["x_k"]; Ck = r["C_R_k"]
    U2 = qd(lambda x: x * x * w(min(Xlaw(x), Ck) / x**2), 0, xk)
    Ulaw = qd(lambda x: x * x * w(Xlaw(x) / x**2), 0, xk)
    rel = abs(U2 / a["L2"]["U_P"] - 1); mx = max(mx, rel)
    short = Ck < Xlaw(xk)
    if abs(Ulaw / a["L2"]["U_P"] - 1) > 1e-6 and not short: fail_only_short = False
    rows.append(dict(footing=a["footing"], z=a["z"], k=a["k"], logMb=a["logMb"], C_R_k=Ck, C_law=Xlaw(xk), short=bool(short),
                     U_ACT2_L2=a["L2"]["U_P"], U_mine_ACT2_def=U2, rel=rel, U_law_layout=Ulaw))
    P(f"  {a['footing'][:5]} z {a['z']} k {a['k']} {a['logMb']:5.2f}: C_R_k {Ck:7.3f} C_law {Xlaw(xk):7.3f} | ACT2 L2 U_P {a['L2']['U_P']:.10f} "
      f"mine (ACT2 def) {U2:.10f} rel {rel:.1e} | law layout {Ulaw:.6f}")
kaw2 = mx <= 1e-6
P(f"KA-W' (ACT2's own L2 definition, this lane's integrator): max |rel| {mx:.2e} over {len(rows)} cells -> {'PASS' if kaw2 else 'FAIL'}")
P(f"KA-W's frozen mismatch sits only in cells with C_R_k < C_law(R_k): {fail_only_short}")
out = {"lane": "MDF1", "amendment": "A1 POST HOC", "KA_W_prime": dict(max_rel=mx, ok=bool(kaw2)), "mismatch_only_where_supply_short": bool(fail_only_short),
       "rows": rows, "M2_regraded": {}}
cos = num["cosmic"]["dN_N_max"]; clus = num["clusters"]["dN_N_max"]
for fo in ("canonical", "alt"):
    pf = num["per_footing"][fo]
    gal = max(pf[k][1] for k in ("dN_N_held", "dN_N_local_max", "dN_N_per_galaxy", "dN_N_held_x3"))
    readings = [gal, cos, clus]
    if not kaw2:
        word = "NO VERDICT"
    elif max(readings) <= 1.1e-5:
        word = "NOT VISIBLE"
    elif gal >= 0.1 * 0.259 or cos >= 0.1 * 0.0011 or clus >= 0.1 * 0.1:
        word = "VISIBLE"
    else:
        word = "MARGINAL"
    own = dict(galaxy_over_budget_line=gal / 0.259, galaxy_over_late_charge_line=gal / 0.01, cosmic_over_xi_line=cos / 0.0011,
               cluster_over_RB1_line=clus / 0.1)
    out["M2_regraded"][fo] = dict(word_frozen_thresholds=word, max_galaxy=gal, cosmic_max=cos, cluster_max=clus, fraction_of_own_line=own)
    P(f"[{fo}] M2 under A1 (frozen thresholds): {word}; max galaxy {gal:.2e}, cosmic {cos:.2e}, clusters {clus:.2e}")
    P(f"       each reading over its own line (reported): galaxy/0.10 dex {own['galaxy_over_budget_line']:.1e}, galaxy/1 % {own['galaxy_over_late_charge_line']:.1e}, "
      f"cosmic/xi {own['cosmic_over_xi_line']:.1e}, clusters/RB1 {own['cluster_over_RB1_line']:.1e}")
out["seconds"] = round(time.time() - T0, 2); out["log"] = LOG
json.dump(out, open(OUTF, "w"), indent=1)
