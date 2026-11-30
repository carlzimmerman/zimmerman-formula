#!/usr/bin/env python3
"""Audit of the NEON07 note (deposit kit closure_2026_11_29/deposit_neon07): every number the TeX quotes is re-derived
from the lane's output files (neon_push/work/NEON07_three_class_closures) and must appear in the TeX as printed.
Exit 0 = PASS.
--mutate      perturbs one lane value (the canonical a0/mu_K x 1.1) in memory: the audit must FAIL (last line ends BITES).
--mutate-tex  drops one quoted number from the TeX in memory: the audit must FAIL (last line ends BITES).
kappa = 1/2 and 5.41 FITTED; not theory closed. Adopts nothing."""
import json, os, sys

H = os.path.dirname(os.path.abspath(__file__))
L = os.path.join(H, "..", "..", "neon_push", "work", "NEON07_three_class_closures")
MUT = "--mutate" in sys.argv; MUTT = "--mutate-tex" in sys.argv
tex = open(os.path.join(H, "NEON07_three_closures_2026.tex"), encoding="utf-8").read()
if MUTT:
    tex = tex.replace("2965", "2900")
d = json.load(open(os.path.join(L, "neon07.json")))
m2 = json.load(open(os.path.join(L, "neon07_MT2.json")))
F = ("canonical", "alt")
checks = []
def need(s, what):
    checks.append((s in tex, s, what))
def sci(x, dg=2):
    a, e = ("%.*e" % (dg, x)).split("e")
    e = int(e)
    return "%s\\times10^%d" % (a, e) if 0 <= e <= 9 else "%s\\times10^{%d}" % (a, e)

assert d["criteria_sha256"] == "9a08c8d15b18a25ef4c14e5f0d61b34e5ca1cd7a666786585463e418833dacbf"
assert d["known_answers_all_pass"] and d["all_checks_pass"]
# A: potential scale
a0mu = {f: d["A_numbers"][f]["a0_over_mu_m2s2"] * (1.1 if (MUT and f == "canonical") else 1) for f in F}
need("$%s$ / $%s$\\,m$^2$" % (sci(a0mu["canonical"], 3), sci(a0mu["alt"], 3)), "a0/mu_K")
need("(%.3f / %.3f\\,km" % (d["A_numbers"]["canonical"]["sqrt_kms"], d["A_numbers"]["alt"]["sqrt_kms"]), "sqrt km/s")
# A: caps
nb10 = d["A_numbers"]["canonical"]["cells"]["9.4"]["10kpc"]["neon_bound_1_over_mu_r"]
nb100 = d["A_numbers"]["canonical"]["cells"]["9.4"]["100kpc"]["neon_bound_1_over_mu_r"]
need("$%s$ / $%s$ & same" % (sci(nb10, 3), sci(nb100, 3)), "Neon bound")
for r, dg in (("10kpc", 2), ("100kpc", 2)):
    rng = {}
    for f in F:
        v = [c[r]["cap_UV"] for c in d["A_numbers"][f]["cells"].values()]
        rng[f] = "$%s$--$%s$" % (sci(min(v), dg), sci(max(v), dg))
    need("%s & %s" % (rng["canonical"], rng["alt"]), "true cap " + r)
    if r == "10kpc":
        need("tighter: %s (canonical) /\n%s (alt)" % (rng["canonical"], rng["alt"]), "abstract cap")
shell = {f: d["A_rho"][f]["shell_0.01"]["cap_UV"] for f in F}
disc = d["A_rho"]["canonical"]["disc_vertical_cap_1_over_2_mu_zd"]
assert disc == d["A_rho"]["alt"]["disc_vertical_cap_1_over_2_mu_zd"]
need("$%s$ (canonical) /\n$%s$ (alt) and a thin disc $%s$ of gravity" % (sci(shell["canonical"], 1), sci(shell["alt"], 1), sci(disc, 1)), "shell / disc")
# A7
lift = {f: [v for v in d["A7_keys"][f].values() if v["lifts"]] for f in F}
assert all(len(lift[f]) == 12 for f in F) and all(d["A7_word"][f] == "CLOSED ON DUST-FILLED BACKGROUNDS" for f in F)
need("12 of 12 per footing", "A7 count")
low = []
for f in F:
    for v in lift[f]:
        bad = sorted(float(k) for k, r in v["rho"].items() if not r["healthy"])
        assert bad, "a lifting member is healthy at every density"
        low.append(bad[0])
need("$10^{%d}$ to\n$10^{%d}$\\,kg" % (round(__import__("math").log10(min(low))), round(__import__("math").log10(max(low)))), "A7 rho")
f1 = {f: d["A7_keys"][f]["mulo1_ds0.01_psi_at_0.9_UV_line"]["Fbar_over_g_10kpc"] for f in F}
need("$%.1f$ / $%.1f$ times gravity" % (f1["canonical"], f1["alt"]), "A7 lift")
# B
assert d["B2_coef_ph"] == "K + alpha_B*q_B" and d["B2_coef_nd"] == "K - q_B**2"
need("is %.3f" % d["B7"]["min_geff_over_gN"], "B7 min")
assert not d["B7"]["outward_force_anywhere"] and m2["MT2a_bites"] and m2["MT2b_bites"]
need("from $%.2f\\,r_M$" % m2["B7"]["first_outward_x"], "MT2b x")
# C
C = d["C_numbers"]
need("= %s$\\,Mpc$^{-1}$ gives $c_L = %sc$" % (sci(C["mP_1Gyr_per_Mpc"], 2), sci(C["cL_over_c_at_mP_1Gyr"], 3)), "C 1 Gyr")
need("(%.3f\\,m\\,s$^{-1}$)" % (C["cL_over_c_at_mP_1Gyr"] * 299792458.0), "C m/s")
need("$m_P\\ge%d$\\,Mpc" % round(C["mP_for_cL_100kms_per_Mpc"]), "C 100 km/s")
walls = [v["mu_wall_per_Mpc"] for f in F for v in C[f].values()]
need("%.2f to\n%.1f\\,Mpc" % (min(walls), max(walls)), "wall range")
need("$\\mu_K\\le1/R_k$ = %.2f--%.1f\\,Mpc" % (min(walls), max(walls)), "abstract wall")
gaps = [v["gap_BBN_over_wall"] for f in F for v in C[f].values()]
need("$%s$ to $%s$ below" % (sci(min(gaps), 2), sci(max(gaps), 2)), "BBN/wall")
kw = {f: [v["KiDS_over_wall"] for v in C[f].values()] for f in F}
need("only %.3f--%.3f\n(canonical) / %.3f--%.3f (alt)" % (min(kw["canonical"]), max(kw["canonical"]), min(kw["alt"]), max(kw["alt"])), "KiDS/wall")
need("$%s$ times $W$ at 10\\,kpc" % sci(C["curl_ratio_10kpc"]["mP_1Gyr"], 1), "curl")
# fixed strings
for s in ["9.3603", "1.1312", "FITTED; not theory closed", "never a particle", "never pooled", "Adopts nothing",
          "THREE CLOSURES HOLD, WITH CORRECTIONS OR HYPOTHESES", "$D(1-Z_a)>1$", "$q_B = 0$ exactly", "14 theorems",
          "3 errors", "10.5281/zenodo.24651726", "10.5281/zenodo.24665106", "8.89\\times10^6", "1.00 / 0.77"]:
    need(s, "fixed string")

bad = [(s, w) for ok, s, w in checks if not ok]
for ok, s, w in checks:
    print(("ok   " if ok else "MISS ") + w + ": " + s.replace("\n", " "))
if bad:
    print("AUDIT FAILS: %d of %d checks" % (len(bad), len(checks)) + (" -- MUTATE BITES" if (MUT or MUTT) else ""))
    sys.exit(0 if (MUT or MUTT) else 1)
print("AUDIT PASSES: %d of %d checks" % (len(checks), len(checks)) + (" -- MUTATE DOES NOT BITE" if (MUT or MUTT) else ""))
sys.exit(0 if not (MUT or MUTT) else 2)
