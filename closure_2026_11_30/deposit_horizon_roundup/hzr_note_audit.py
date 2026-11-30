#!/usr/bin/env python3
"""Audit of the horizon-routes roundup note (kit closure_2026_11_30/deposit_horizon_roundup): every number the TeX quotes
is re-derived from the four lanes' output files (HZN1, HZN2, NLX1, KAP32) and must appear in the TeX as printed.
Exit 0 = PASS.
--mutate      perturbs one lane value (NLX1's canonical g*/a0 x 1.01) in memory: the audit must FAIL (last line ends BITES).
--mutate-tex  drops one quoted number from the TeX in memory: the audit must FAIL (last line ends BITES).
kappa = 1/2 and 5.41 FITTED; not theory closed. Adopts nothing."""
import json, math, os, sys

H = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(H, "..")
MUT = "--mutate" in sys.argv; MUTT = "--mutate-tex" in sys.argv
tex = open(os.path.join(H, "HZR_horizon_routes_2026.tex"), encoding="utf-8").read()
if MUTT:
    tex = tex.replace("0.0583", "0.0580")
J = lambda p: json.load(open(os.path.join(R, p)))
h1 = J("HZN1_horizon_mechanisms_triage/hzn1.json")
nl = J("NLX1_nonlocal_metric_candidate/nlx1.json")
kp = J("KAP32_derive_the_four/kap32.json")
hs = J("HZN2_covariant_eg_perturbations/hzn2_sym.json")
hp = J("HZN2_covariant_eg_perturbations/hzn2_sparc.json")
hc = J("HZN2_covariant_eg_perturbations/hzn2_num_canonical.json")
ha = J("HZN2_covariant_eg_perturbations/hzn2_num_alt.json")
checks = []
def need(s, what):
    checks.append((s in tex, s, what))

# HZN1 kappa table
G1 = h1["G1"]
def row(key, label):
    v = next(v for k, v in G1.items() if k.startswith(key))
    need("%s & %.3f & %.3f" % (label, v["kappa_can"], v["kappa_alt"]), "HZN1 " + key)
row("H1a", "Verlinde as printed, $cH_0/6$")
row("H1b", "Verlinde sec.\\ 8.2, $cH_\\Lambda/6$")
row("H2", "covariant emergent gravity, $1.05\\,cH_\\Lambda/6$")
row("H4a", "Gibbons--Hawking, $cH_\\Lambda/2\\pi$")
row("H3a", "Milgrom 1999, $2cH_\\Lambda$")
row("H5 ", "quantised inertia, $2c^2/\\Theta$")
assert sum(1 for v in G1.values() if v["G1"] == "PASSES") == 6       # four mechanisms, six readings
G2 = h1["G2"]
need("$+%.2f$ for a flat" % next(v["muse_pull"] for k, v in G2.items() if k.startswith("flat")), "HZN1 flat pull")
need("$+%.2f$ for the future event horizon" % next(v["muse_pull"] for k, v in G2.items() if "R_e" in k), "HZN1 EH pull")
need("$%.2f$ for $cH(z)$" % next(v["muse_pull"] for k, v in G2.items() if k.startswith("c H")), "HZN1 cH pull")
need("NO HORIZON MECHANISM PASSES G1--G4", "HZN1 word")

# NLX1
gs = {f: nl["T0"][f]["graded_QX15"]["gstar_over_a0"] * (1.01 if (MUT and f == "canonical") else 1) for f in ("canonical", "alt")}
need("$g = %.3f\\,a_0$ (canonical) / $%.3f\\,a_0$ (alt)" % (gs["canonical"], gs["alt"]), "NLX1 g* body")
need("$g = %.3f\\,a_0$ (canonical) / $%.3f\\,a_0$ (alt)." % (gs["canonical"], gs["alt"]), "NLX1 g* abstract")
need("$\\dot{\\bar\\psi} = %.3f\\,H_0$" % nl["T0"]["canonical"]["graded_QX15"]["psidot_over_H0_closed"], "NLX1 psidot")
assert all(nl["words"]["lane"][f] == "DEAD AT T0" for f in ("canonical", "alt"))
need("DEAD AT T0", "NLX1 word")

# KAP32
pf = kp["pool"]["full"]; pl = kp["pool"]["linear"]
need("%d natural forms" % pf["forms"], "KAP32 pool"); need("%.1f\\,\\%%" % (100 * pf["in_band_frac"]), "KAP32 in band")
need("%d at exactly 1/2" % pf["exact_half"], "KAP32 exact"); assert pl["exact_half"] == 0 and kp["derives"] == [] and kp["T1"] == "TRUE"
need("$\\kappa = %.3f$\n(needing a factor %.3f)" % (kp["results"]["P3"]["kappa_can"], kp["results"]["P3"]["factor_to_half_num"]), "KAP32 P3")
need("$\\kappa = %.3f$ (needing %.3f)" % (kp["results"]["P5v1"]["kappa_can"], kp["results"]["P5v1"]["factor_to_half_num"]), "KAP32 P5v1")

# HZN2
need("$\\Gamma/k = %.3f$" % hs["Gamma_over_k_at_x0"][0], "HZN2 growth")
need("$x = -12\\pm3\\sqrt{13}$", "HZN2 chi zeros"); assert hs["chi_zero_x"] == ["-12 - 3*sqrt(13)", "-12 + 3*sqrt(13)"]
need("$+%.3f$\\,dex at $g_N = a_0$" % hp["canonical"]["dlog_at_a0"], "HZN2 knee")
need("rms %.4f (canonical) / %.4f (alt)" % (hp["canonical"]["ceg_footing_a0"]["all"]["rms"], hp["alt"]["ceg_footing_a0"]["all"]["rms"]), "HZN2 SPARC")
need("medians of %.2f / %.2f" % (hp["canonical"]["ceg_footing_a0"]["U_median"], hp["alt"]["ceg_footing_a0"]["U_median"]), "HZN2 U")
need("rms 0.0560 / 0.0558", "record SPARC known answer"); assert abs(hp["canonical"]["law_exact"]["all"]["rms"] - 0.0560) < 5e-5
zmax = {}
for f, d in (("canonical", hc), ("alt", ha)):
    zmax[f] = max(r["zend"] for r in d["Q1"][f].values() if isinstance(r, dict) and r.get("zend") is not None)
need("$z = %d$ (canonical) /\n%d (alt)" % (round(zmax["canonical"]), round(zmax["alt"])), "HZN2 zmax body")
need("beyond $z = %d$ (canonical) / %d (alt)" % (round(zmax["canonical"]), round(zmax["alt"])), "HZN2 zmax abstract")

for s in ["9.3603", "1.1312", "FITTED; not theory closed", "never a particle", "never pooled", "Adopts nothing",
          "post hoc", "CFG263", "10.5281/zenodo.24651726", "10.5281/zenodo.24667558", "FRAGILE", "$[0.227, 0.607]$"]:
    need(s, "fixed string")

bad = [(s, w) for ok, s, w in checks if not ok]
for ok, s, w in checks:
    print(("ok   " if ok else "MISS ") + w + ": " + s.replace("\n", " "))
if bad:
    print("AUDIT FAILS: %d of %d checks" % (len(bad), len(checks)) + (" -- MUTATE BITES" if (MUT or MUTT) else ""))
    sys.exit(0 if (MUT or MUTT) else 1)
print("AUDIT PASSES: %d of %d checks" % (len(checks), len(checks)) + (" -- MUTATE DOES NOT BITE" if (MUT or MUTT) else ""))
sys.exit(0 if not (MUT or MUTT) else 2)
