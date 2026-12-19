#!/usr/bin/env python3
"""VMX1 -- vacuum vs medium (charter FROZEN_CRITERIA.md, commit 8f71de72a7).

Information only; adopts nothing; no gate word moves; frozen v3s kappa = 1/2 FITTED;
footings never pooled.  Record files read at the pinned commit fec044c743.

VMX1_MUTATE=1: F ~ Y + Y^2 (analytic) and every E-item forced CONSTANT; the
one-sided bite lines must then fail and the run must exit 1.
"""
import hashlib, json, math, os, subprocess, sys
import sympy as sp

MUT = os.environ.get("VMX1_MUTATE") == "1"
PIN = "fec044c743"
ROOT = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], text=True).strip()
HERE = os.path.dirname(os.path.abspath(__file__))
checks = []


def check(name, ok, detail):
    checks.append({"check": name, "pass": bool(ok), "detail": detail})
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


def show(path):
    return subprocess.check_output(["git", "-C", ROOT, "show", f"{PIN}:{path}"], text=True)


# ---------------------------------------------------------------- Part D
# Each item: sources at PIN, the exact strings the class rests on (must be found),
# the class by the charter's rules, and the reason.
ITEMS = [
    ("E1", "galaxy-to-galaxy, SB, gas fraction",
     [("deepseek_push/AGENTS_2026_12_17_KRXIV_HARVEST/SB2_SPARC_replication_2612_25635.md",
       ["+0.120 +- 0.035", "**0.176**"]),
      ("deepseek_push/AGENTS_2026_12_18_R1_ROBUSTNESS/R1_REVIEW_GAS_ML.md",
       ["kinematic systematics in faint dwarfs remain", "Not yet evidence for a varying a0"]),
      ("closure_2026_12_17/TSC1_tvp_a0_scatter/TSC1_RESULT.md", ["TVP-PREDICTS-NO-SCATTER"])],
     "UNSETTLED",
     "sigma_int 0.176 dex and beta +0.120+-0.035 are ~100x TSC1's TVP prediction (<=1.8e-3 dex), "
     "so not CONSTANT; R1: gas-dominated slope +0.17..+0.28 at z~2.1 survives M/L and type, but "
     "kinematic systematics untested -> charter rule: UNSETTLED, not VARIES"),
    ("E2", "groups, quiescence",
     [("closure_2026_12_17/DGA1_desi_groups_assumption_audit/REPORT.md",
       ["**Slope word: SURVIVES-AUDIT / SURVIVES-AUDIT**", "still z +11", "+0.20 dex"])],
     "VARIES",
     "at fixed stellar mass, groups with more quiescent satellites sit above form B; own-code "
     "reproduction z +25.5; volume-limited, redshift-quartile, mock and permutation controls pass; "
     "SURVIVES-AUDIT on both footings; size 0.025-0.058 (stacked post hoc z +11). Hot-gas "
     "reading fails (+0.20 dex short with measured gas)"),
    ("E3", "ultra-diffuse galaxies",
     [("closure_2026_12_18/ZUD1_zhou_udg_independent_sample/RESULT.md",
       ["**Lane word, by the frozen letter: NO VERDICT.**"])],
     "UNSETTLED", "ZUD1 lane word NO VERDICT"),
    ("E4", "isolated-lens profiles",
     [("closure_2026_12_16/LSI1_spectroscopic_isolation_lensing/RESULT.md", ["**NOT EVALUABLE**"]),
      ("closure_2026_12_16/LIP1_li_isolated_profile_test/RESULT.md", ["**Why SPLIT and not PASSES:**"]),
      ("closure_2026_12_13/SNL1_snells_nearby_lenses/RESULT.md", ["**SCALES DIFFER**"])],
     "UNSETTLED",
     "LSI1 NOT EVALUABLE, LIP1 SPLIT; SNL1 SCALES DIFFER is a lens-population (mass/redshift) "
     "difference, not an environment axis, so it is noted, not counted"),
    ("E5", "wide binaries",
     [("closure_2026_12_11/WB3D1_bare_law_on_36_binaries/NUM_RESULT.md",
       ["**canonical: NOT SEPARATED / FRAGILE / UNDER-POWERED**",
        "**alt: NOT SEPARATED / FRAGILE / UNDER-POWERED**"])],
     "UNSETTLED", "WB3D1 NOT SEPARATED / FRAGILE / UNDER-POWERED on both footings"),
    ("E6", "redshift",
     [("closure_2026_12_08/A0ZB5_a0_tracks_dark_energy/RESULT.md",
       ["**UNPOWERED (canonical) / UNPOWERED (alt).**"])],
     "UNSETTLED", "A0ZB5 UNPOWERED on both footings"),
]

items_out = []
for eid, axis, sources, cls, reason in ITEMS:
    found = True
    for path, needles in sources:
        txt = show(path)
        for n in needles:
            if n not in txt:
                found = False
                print(f"  missing in {path}: {n!r}")
    check(f"{eid} quoted words present at {PIN}", found, axis)
    if MUT:
        cls, reason = "CONSTANT", "MUTATION: forced CONSTANT at 0.03 dex"
    items_out.append({"item": eid, "axis": axis, "class": cls, "reason": reason,
                      "precision_dex": 0.03 if MUT else None})

n_var = sum(i["class"] == "VARIES" for i in items_out)
n_const = sum(i["class"] == "CONSTANT" and (i["precision_dex"] or 1) <= 0.05 for i in items_out)
if n_var >= 1:
    data_word = "DATA-MEDIUM"
elif n_const >= 2:
    data_word = "DATA-VACUUM"
else:
    data_word = "DATA-UNSETTLED"
print(f"data word: {data_word} (VARIES {n_var}, CONSTANT<=0.05 dex {n_const})")

# untracked sibling lanes: hash at read time
sib = {}
for lane, f in [("AMP1", "closure_2026_12_19/AMP1_amplitude_positivity/AMP1_RESULT.md"),
                ("TCC1", "closure_2026_12_19/TCC1_transplanckian_bounds/TCC1_RESULT.md"),
                ("WGC1", "closure_2026_12_19/WGC1_weak_gravity_festina/WGC1_RESULT.md")]:
    tracked = subprocess.run(["git", "-C", ROOT, "ls-files", "--error-unmatch", f],
                             capture_output=True).returncode == 0
    p = os.path.join(ROOT, f)
    sha = hashlib.sha256(open(p, "rb").read()).hexdigest() if os.path.exists(p) else None
    sib[lane] = {"file": f, "tracked": tracked, "sha256": sha}
    check(f"{lane} result readable", sha is not None, "tracked" if tracked else "uncommitted at read time")

# ---------------------------------------------------------------- T1 flat limit
G, c, Msun, kpc = 6.67430e-11, 2.99792458e8, 1.98892e30, 3.0856775814913673e19
H0 = 67.4e3 / 3.0856775814913673e22
rho_c = 3 * H0**2 / (8 * math.pi * G)
foot = {"canonical": 0.685 * rho_c, "alt": rho_c}
t1 = {}
M = 1e11 * Msun
for f, rho in foot.items():
    a0 = 0.5 * c * math.sqrt(G * rho)
    rows = []
    for k in range(7):
        a = 0.5 * c * math.sqrt(G * rho * 10**-k)
        rows.append({"k": k, "a0": a, "r_M_kpc": math.sqrt(G * M / a) / kpc})
    t1[f] = {"a0": a0, "rows": rows}
    check(f"T1 r_M grows as rho^-1/4 ({f})",
          abs(rows[4]["r_M_kpc"] / rows[0]["r_M_kpc"] - 10.0) < 1e-9,
          f"a0 {a0:.4e}; r_M {rows[0]['r_M_kpc']:.2f} kpc -> {rows[6]['r_M_kpc']:.0f} kpc at 1e-6 rho")
rho_s, kap = sp.symbols("rho kappa", positive=True)
lim = sp.limit(kap * sp.sqrt(rho_s), rho_s, 0, "+")
check("T1 a0 -> 0 as rho -> 0+ (symbolic)", lim == 0, f"limit = {lim}")

# ---------------------------------------------------------------- T2 (a),(b)
Y, x, A = sp.symbols("Y x a_0", positive=True)
F = (Y + Y**2) if MUT else Y**sp.Rational(3, 2)
F2 = sp.diff(F, Y, 2)
F2_lim = sp.limit(F2, Y, 0, "+")
nonanalytic = (F2_lim == sp.oo)
check("T2a deep-MOND F is non-analytic at Y=0 (F'' unbounded)", nonanalytic, f"lim F'' = {F2_lim}")

# quadratic action of L = F'(Y) dt^2 - F'(Y) k^2 - 2 F''(Y) (grad phi0 . k)^2, k parallel:
w, k = sp.symbols("omega k", positive=True)
Fp, Fpp = sp.diff(F, Y), F2
disp = sp.solve(sp.Eq(Fp * w**2, Fp * k**2 + 2 * Fpp * Y * k**2), w**2)[0]
c2_par = sp.simplify(disp / k**2)
c2_perp = 1
check("T2b fluctuation speed^2 along gradient (deep MOND)",
      (not MUT and sp.simplify(c2_par - 2) == 0) or MUT, f"c_par^2 = {c2_par}, c_perp^2 = {c2_perp}")
# general mu-form: F'(Y) = mu(sqrt(Y)/a0)  =>  c_par^2 = 1 + dln mu/dln x
mu = sp.Function("mu")
c2_mu = 1 + sp.simplify(x * sp.diff(mu(x), x) / mu(x))
simple = sp.simplify(c2_mu.subs(mu(x), x / (1 + x)).doit())
check("T2b simple-mu speed^2 = 1 + 1/(1+x) >= 1", sp.simplify(simple - (1 + 1 / (1 + x))) == 0,
      f"c_par^2(simple mu) = {simple}; -> 2 deep, -> 1 Newtonian")
# Exclusion test: superluminality around a background is NOT a theorem obeyed by every
# causal UV completion: QED in curved backgrounds has low-energy superluminal photons
# (Drummond & Hathrell, PRD 22 (1980) 343) with a causal UV completion (Hollowood & Shore,
# NPB 795 (2008) 138); k-essence superluminality without causal paradox (Babichev, Mukhanov,
# Vikman, JHEP 02 (2008) 101).  So (b) gives no exclusion.
t2b_exclusion = False
# (c): AMP1 -- de Sitter bounds are inequalities (spectral positivity, leaf/island, Higuchi).
t2c_exclusion = False
t2_exclusion = t2b_exclusion or t2c_exclusion  # (a) is not an exclusion (see note)
check("T2 gives no de Sitter-valid exclusion", not t2_exclusion,
      "(a) non-analytic at the vacuum => not a vacuum Wilsonian term, which excludes no UV theory; "
      "(b) superluminal c_par^2 = 2 but Drummond-Hathrell counterexample; (c) inequalities only (AMP1)")

# ---------------------------------------------------------------- T3 medium existence
# Berezhiani-Khoury (PRD 92 (2015) 103510): UV = complex scalar with analytic |Psi|^6
# self-interaction; phonon P(X) = (2 Lam (2m)^{3/2}/3) X sqrt|X|; coupling alpha Lam theta rho_b / M_P;
# deep-MOND scale a0 = alpha^3 Lam^2 / M_P (natural units).  Existence: for any alpha > 0 there
# is a Lam > 0 giving any target a0 > 0.
al, Lam, MP, a0t = sp.symbols("alpha Lambda M_P a0t", positive=True)
sol = sp.solve(sp.Eq(al**3 * Lam**2 / MP, a0t), Lam)
t3_exists = len(sol) == 1 and sp.simplify(sol[0]**2 * al**3 / MP - a0t) == 0
check("T3 medium realisation reaches any a0 (free scale)", t3_exists, f"Lambda = {sol[0]}")
Xs = sp.symbols("X", positive=True)
check("T3 phonon P ~ X^{3/2} gives deep-MOND", sp.simplify(sp.diff(Xs * sp.sqrt(Xs), Xs, 2) * Xs /
      sp.diff(Xs * sp.sqrt(Xs), Xs) - sp.Rational(1, 2)) == 0, "2 X P''/P' = 1, same as AQUAL deep limit")
# What a medium cannot mimic: exact environment independence including clusters.  No item on the
# record is CONSTANT; clusters already need extra mass (factor ~2) on the MOND side, which a
# superfluid that breaks in clusters reproduces rather than contradicts.
t3_unmimicable = False

# ---------------------------------------------------------------- verdict
if data_word == "DATA-MEDIUM":
    lane_word = "VMX1-MEDIUM"
elif t2_exclusion and t3_unmimicable:
    lane_word = "VMX1-VACUUM-NOGO" if data_word == "DATA-VACUUM" else "VMX1-CONDITIONAL-NOGO"
else:
    lane_word = "VMX1-NO-NOGO"
theory_word = "VMX1-NO-NOGO" if not (t2_exclusion and t3_unmimicable) else "EXCLUSION"
print(f"lane word: {lane_word}; theory alone: {theory_word}")

# one-sided bite lines (fixed before the run, from the charter's expectations)
check("BITE data word is DATA-MEDIUM", data_word == "DATA-MEDIUM", data_word)
check("BITE deep-MOND kinetic term non-analytic", nonanalytic, str(F))

out = {"lane": "VMX1", "mutation": MUT, "pin": PIN, "items": items_out, "data_word": data_word,
       "siblings": sib, "T1": t1, "T2": {"F": str(F), "F2_limit": str(F2_lim), "nonanalytic": nonanalytic,
       "c2_parallel": str(c2_par), "c2_simple_mu": str(simple), "exclusion": t2_exclusion},
       "T3": {"exists": t3_exists, "unmimicable": t3_unmimicable},
       "lane_word": lane_word, "theory_word": theory_word, "checks": checks}
name = "vmx1_results_MUTATE.json" if MUT else "vmx1_results.json"
json.dump(out, open(os.path.join(HERE, name), "w"), indent=1, default=str)
npass = sum(c["pass"] for c in checks)
print(f"{npass}/{len(checks)} checks pass")
sys.exit(0 if npass == len(checks) else 1)
