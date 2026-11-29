#!/usr/bin/env python3
"""DR4OC1 v1.1 audit: every quoted number and phrase of the addendum is checked against the file it comes from.

Each entry is (fragment that must be in the TeX, file, literal that must be in that file). Files and the TeX are
compared after removing markdown asterisks and backticks and collapsing whitespace. Also: the PDF is newer than the
TeX; no home path in the TeX or in the two files it carries; the pre-registration has 22 amendments and no 23rd.
  python3 DR4OC1_v1_1_audit.py            audit (exit 1 on any failure)
  python3 DR4OC1_v1_1_audit.py --mutate   twin: every file literal altered by one character; every entry must fail
ESA's web page is not a repository file: its quoted sentence is checked against Amendment A2, which records it.
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.
"""
import re, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TEX = HERE / "DR4OC1_v1_1_addendum_2026.tex"
PDF = HERE / "DR4OC1_v1_1_addendum_2026.pdf"
SB1 = "closure_2026_11_25/SB1_self_built_dr4_curve/"
A2 = SB1 + "AMENDMENT_A2.md"
PRE = "prep_2026/gaia_dr4_prep/"
DEC = PRE + "OWNER_DECISION_2026-11-28_DR4_LAST_PREDATA_ITEMS.md"
FALL = PRE + "OWNER_DECISION_2026-11-24_DR4_SEED_MEAN_FALLBACK.md"
MWB = "closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py"
DPR = "closure_2026_11_12/DPR1_distinctive_predictions/"
DPRO = DPR + "dpr1_candidates.out"
DPRR = DPR + "RESULT.md"
P72 = "qwen_claude_field_theory/papers_2026/PAPER72_law_with_cold_dark_energy_counted_once_2026.tex"
P46 = "qwen_claude_field_theory/papers_2026/PAPER46_prediction_ledger_2026.tex"
SBP = "closure_2026_11_25/SBP1_seal_paper/"
ROW32 = "campaign_fresh_gravity/OWNER_DECISION_2026-11-12b_ROW32_KILL.md"
C514 = "campaign_fresh_gravity/CFG514_directional_milky_way/README.md"
C513 = "campaign_fresh_gravity/CFG513_milky_way_cold_energy_profile/README.md"
DWARF = "real_research/papers/DWARF_ORBITAL_HISTORY_PREDICTION_2026.md"
OPENC = "hunt_2026/k_cross-scale_opencluster.out"
H41 = "hunt_2026/h41_wide_binary_eccentricity.out"
V10 = "closure_2026_11_15/DR4REC1_gaia_dr4_predata_record/DR4REC1_gaia_dr4_predata_record_2026.zenodo.json"
V11 = "closure_2026_11_24/DR4REC1_v1_1_fallback_note/DR4REC1_v1_1.zenodo.json"
OC = "closure_2026_11_25/DR4OC1_outcome_complete_paper/DR4OC1.zenodo.json"
MAP = "dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py"
REH = "closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_dr3_rehearsal.out"
ST = "closure_2026_11_28/DR4LP1_last_predata_items/dr4lp1_name_stopped_selftest"

E = [
    # the records
    ("DOI 10.5281/zenodo.24540577, 2026-11-25", OC, '"doi": "10.5281/zenodo.24540577"'),
    ("DOI 10.5281/zenodo.24540577, 2026-11-25", OC, '"date": "2026-11-25"'),
    ("10.5281/zenodo.24517096", V11, '"doi": "10.5281/zenodo.24517096"'),
    ("10.5281/zenodo.24548465", SBP + "SBP1_v1_2.zenodo.json", '"doi": "10.5281/zenodo.24548465"'),
    ("held by 10.5281/zenodo.24248715", V10, '"doi": "10.5281/zenodo.24248715"'),
    # section 2, Amendment A2
    ("``For the DR4 run: the same columns from Gaia DR4 by the same query''", SB1 + "FROZEN_CRITERIA.md",
     "For the DR4 run: the same columns from Gaia DR4 by the same query."),
    ("2a8f29f9e7c8f587", SB1 + "GATE_SEAL.md", "2a8f29f9e7c8f587414664858544603d1300d5dd4e78254c04e82753b741db34 sb1_curve.py"),
    ("must not simply extract the record from DR4 having the same source identifier.''", A2,
     "must not simply extract the record from DR4 having the same source identifier."),
    ("each of the 120,309 stars", SB1 + "AMENDMENT_A1.md", "120,309 rows"),
    ("every row of ESA's cross-match table is a candidate; no flag or ranking column is used", A2, "No flag or ranking column is used"),
    ("The candidate with the smallest angular distance is taken", A2, "the one with the smallest angular distance is taken"),
    ("a tie is broken by the smallest magnitude difference", A2, "A tie is broken by the smallest absolute magnitude difference"),
    ("A star with a null value in both is dropped", A2, "if any is null there too, the star is dropped"),
    ("a star still tied, or with no row, is dropped", A2, "A star with no row in the table is dropped."),
    ("otherwise from \\texttt{all\\_source\\_astrometry}", A2, "they are read from all_source_astrometry"),
    ("No quality cut on the DR4 astrometry, no zero point, no frame correction", A2,
     "No quality cut on the DR4 astrometry (no RUWE cut, no cut on astrometric errors or on the number of observations), no proper-motion zero point and no frame correction."),
    ("below 0.1 mas/yr in each component", A2, "0.1 mas/yr in each component"),
    ("K4 can never be the reason the curve does not count", A2, "K4 can never be the reason SB1 does not count."),
    ("There is no match fraction below which the curve does not count", A2,
     "There is no match-fraction threshold below which SB1 does not count."),
    ("3\\,\\% of $V$ for $R \\le 22$ kpc and 15\\,\\% beyond", A2, "3 % of V for R <= 22 kpc and 15 % of V beyond"),
    ("3\\,\\% of $V$ for $R \\le 22$ kpc and 15\\,\\% beyond", MWB, "np.where(ouR <= 22.0, 0.03, 0.15)"),
    ("a correlated normalisation of 0.03", A2, "curve.norm_frac 0.03"),
    ("a correlated normalisation of 0.03", MWB, '"norm_frac": 0.03'),
    ("bins with $R \\le 27.5$ kpc only", A2, "SB1's bins with R <= 27.5 kpc"),
    ("it matched 47,106 of 120,309 stars and went on with no error", SB1 + "sb1_a2_check.out", "A the sealed code matched 47106 of 120309 stars"),
    ("it matched 47,106 of 120,309 stars and went on with no error", A2, "it matched 47,106 of 120,309 stars and went on with no error"),
    ("4b431be25cfdf0e8", SB1 + "sb1_a2_check.out", "sb1_curve_a2.py sha256 4b431be25cfdf0e84a4327b8faf38b35d69234ff1fc45fed66640d52a337ecfa"),
    ("4b431be25cfdf0e8", A2, "4b431be25cfdf0e84a4327b8faf38b35d69234ff1fc45fed66640d52a337ecfa"),
    ("reproduces the sealed DR3 gate outputs byte for byte", SB1 + "sb1_a2_check.out", "equal to the sealed file: True; sb1_dr3.out equal: True -> PASS"),
    ("matches all 120,309 stars and returns the DR3 gate curve exactly", SB1 + "sb1_a2_check.out", "finite astrometry, parallax > 0, rv, alpha: 120309; disc sample: 33743"),
    ("matches all 120,309 stars and returns the DR3 gate curve exactly", SB1 + "sb1_a2_check.out", "equal to the DR3 gate run exactly: True"),
    ("built from 39\\,\\% of the stars with no warning", A2, "from 39 % of the stars with no warning"),
    ("reads NOT DIAGNOSTIC on every P2 row on both footings", REH, "P2_slope_15_27.5 NOT DIAGNOSTIC"),
    ("$-0.3251 \\pm 0.0737$ against form B's band $-0.1573$ to $-0.1374$ (canonical)", REH, "P2_slope_15_27.5: data -0.3251 +- 0.0737; RM-v band -0.1573..-0.1374"),
    ("$\\chi^2$ 8.3 for form B and 6.6 for the fitted halo over 37 points", REH, "P2 vector: N 37 (dropped 0), chi2 RM-v 8.3 (p 1.00e+00, s 1.064), NFW 6.6"),
    ("``already reads Z -3.63 / -3.90 against form B''", OC, "the DR3 outer slope already reads Z -3.63 / -3.90 against form B"),
    ("for two published curves combined under that lane's own convention", "closure_2026_11_24/MWB1_milky_way_dr4_scorer/FROZEN_CRITERIA.md", "(CFG532: Z -3.63 / -3.90 on Ou+Jiao)"),
    ("A variant with random errors only is scored and printed beside it, with no weight", A2, "random errors only, CFG532's S1 convention"),
    ("the numbers the scorer's frozen DR3 rehearsal already uses", A2, "systematic fraction 3% at R <= 22 kpc and 15% beyond"),
    ("the numbers the scorer's frozen DR3 rehearsal already uses", "campaign_fresh_gravity/CFG532_mw_gaia_rotation_curves/FROZEN_CRITERIA.md", "the authors state 1-5% to 22 kpc and 15% beyond"),
    # section 3, the owner's words
    ("``Accept option (a) on all four items, D1 to D4?''", DEC, 'Asked "Accept option (a) on all four items, D1 to D4?"'),
    ("\\textbf{``Accept all (a)''}", DEC, 'the owner answered: "Accept all (a)"'),
    ("the owner answered: ``Yes, as written''", DEC, 'the owner answered on 2026-11-28: "Yes, as written"'),
    ("the owner answered: ``Yes, as written''", A2, 'answered "Yes, as written"'),
    # D1
    ("stated: ``Nothing was sealed.''", DPRR, "Nothing was sealed."),
    ("300 kpc & 376 / 394 & 383 & 376 / 392", DPRO, "speed to climb from 30 kpc to 300 kpc: B 376, R1 383, R2 (crude) 376 km/s"),
    ("300 kpc & 376 / 394 & 383 & 376 / 392", DPRO, "speed to climb from 30 kpc to 300 kpc: B 394, R1 383, R2 (crude) 392 km/s"),
    ("460 kpc & 408 / 427 & 401 & 401 / 416", DPRO, "speed to climb from 30 kpc to 460 kpc: B 408, R1 401, R2 (crude) 401 km/s"),
    ("460 kpc & 408 / 427 & 401 & 401 / 416", DPRO, "speed to climb from 30 kpc to 460 kpc: B 427, R1 401, R2 (crude) 416 km/s"),
    ("infinity & 490 / 507 & 451 & 443 / 457", DPRO, "speed to climb from 30 kpc to infinity: B 490, R1 451, R2 (crude) 443 km/s"),
    ("infinity & 490 / 507 & 451 & 443 / 457", DPRO, "speed to climb from 30 kpc to infinity: B 507, R1 451, R2 (crude) 457 km/s"),
    # D2
    ("``A hot system holds 5.41 times the baryons that fell into it. A body that brought no charge has no halo.''", P72,
     "A hot system holds 5.41 times the baryons that fell into it. A body that brought no charge has no halo."),
    ("Which clause applies to a star cluster has not been worked out", DEC, "Which clause applies to a star cluster has not been worked out"),
    ("binaries out to 30 kAU only", "closure_2026_11_15/CQB1_cq2_under_blend/FROZEN_CRITERIA.md", "s 2-30 kAU"),
    ("a non-Newtonian one carries no registered label", DEC, "a non-Newtonian one carries no registered label"),
    # D3
    ("the wide-binary word is UNDECIDED", FALL, "is UNDECIDED on each footing"),
    ("fixed 0.02 and does not read the missing error", "campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r.py",
     "SIG_FIT_N0, SIG_FIT, SIG_SYS = 30000., 0.019, 0.02"),
    ("\\textbf{A branch is named only if every such label gives the same branch.}", DEC, "A branch is named only if every such label gives the same branch."),
    ("names form B's branch at $\\hat\\gamma$ 1.25, 0.80 and 1.10", ST + "_MUTATE.out", "[canonical] Newtonian profile at gamma-hat 1.25 (guard zone): branch BN"),
    ("names form B's branch at $\\hat\\gamma$ 1.25, 0.80 and 1.10", ST + "_MUTATE.out", "[canonical] Newtonian profile at gamma-hat 0.80 (sub-Newtonian if the error is small): branch BN"),
    ("names form B's branch at $\\hat\\gamma$ 1.25, 0.80 and 1.10", ST + "_MUTATE.out", "[canonical] Newtonian profile at gamma-hat 1.10 (Newton excluded if the error is small): branch BN"),
    ("where the registered order names none", ST + ".out", "[canonical] Newtonian profile at gamma-hat 1.25 (guard zone): no branch, for every label the missing term allows"),
    ("where the registered order names none", ST + ".out", "[canonical] Newtonian profile at gamma-hat 0.80 (sub-Newtonian if the error is small): NOT NAMEABLE"),
    ("where the registered order names none", ST + ".out", "[canonical] Newtonian profile at gamma-hat 1.10 (Newton excluded if the error is small): NOT NAMEABLE"),
    ("on the primary catalogue and on the NSS-off rung", "closure_2026_11_25/DR4BR1_outcome_branch_registry/README.md", "Run DP8's dp8_sepbins.py also on the NSS-off rung catalogue"),
    ("the rung is built on DR3", DEC, "The rung's state is REPRODUCED on DR3"),
    ("which the decision of 2026-11-24 rules out", FALL, "nor with the rung left out"),
    ("the one made with the frozen labels is the record's", DEC, "the one made with the frozen labels is the record's"),
    # D4
    ("0.85, 1.01, 1.17 and 1.38 $\\times 10^{12}\\,M_\\odot$", SBP + "SBP1_lcdm_inputs.json",
     "850000000000.0, 1010000000000.0, 1170000000000.0, 1380000000000.0"),
    ("marked post hoc and informational", SBP + "SBP1_milky_way_seal_2026_v1_2.tex", "(post hoc, informational)"),
    ("($1.17\\times10^{12}\\,M_\\odot$, 5 to 60 kpc)", SBP + "fig_curves_v1_2_predicted.json", '"R": [ 5.0,'),
    ("($1.17\\times10^{12}\\,M_\\odot$, 5 to 60 kpc)", SBP + "fig_curves_v1_2_predicted.json", '60.0 ], "predicted_contracted_1p17e12"'),
    ("The deposited script cannot score a DR4 curve as it stands", DEC, "it cannot score a DR4 curve as it stands"),
    # section 4, other theory versions
    ("$d\\ln M/d\\ln r \\le 0.75$", ROW32, "d ln M / d ln r <= 0.75"),
    ("status ARMED", ROW32, "Status: ARMED."),
    ("the framework line gives 0.964 / 0.967", DPRR, "| 0.964 / 0.967 |"),
    ("0.77 / 0.89 / 0.94 / 0.97 at 10 / 20 / 30 / 50 kpc", C514, "0.77 / 0.89 / 0.94 / 0.97 at r = 10 / 20 / 30 / 50 kpc"),
    ("against 0.88 / 0.96 / 0.98 / 0.995 for a round halo", C514, "0.88 / 0.96 / 0.98 / 0.995"),
    ("10.5281/zenodo.23303805", "README.md", "10.5281/zenodo.23303805"),
    ("Stream potential flattening, GD-1 / Pal 5", P46, "Round-rule shapes from CFG514"),
    ("$q_F = 0.891$", C513, "q_F = 0.891"),
    ("A conditional row using Gaia orbits", P46, "CANDIDATE-CONDITIONAL; the Local Group dwarf EFE slope"),
    ("$+90$ to 130\\,\\% at a carrier's pericentre peak", DWARF, "+90–130% at a carrier's pericenter peak"),
    ("about $+7$ to 8\\,\\% for the named carriers near apocentre", DWARF, "+7–8%"),
    ("(deposited 2026-07-07), since retired. 10.5281/zenodo.21249302", "README.md", "| 2026-07-07 | [10.5281/zenodo.21249302]"),
    ("August, retired. 10.5281/zenodo.21966646", "README.md", "| 2026-08-16 | [10.5281/zenodo.21966646]"),
    ("(October), retired. 10.5281/zenodo.23142564", "README.md", "| 2026-10-04 | [10.5281/zenodo.23142564]"),
    ("1.11 times the Newtonian value", "hunt_2026/h39_open_cluster_tails.out", "= 1.11 times the Newtonian one"),
    ("Boost 1.269 / 1.344", OPENC, "saturation law 1.269 (canonical) / 1.344 (alt)"),
    ("11.1 / 12.5 sigma against it", OPENC, "vs 1.269: 11.1 sigma"),
    ("11.1 / 12.5 sigma against it", OPENC, "vs 1.344: 12.5 sigma"),
    ("by 0.012 to 0.019 beyond 2 kAU", H41, "by 0.012-0.019 beyond 2 kAU"),
    ("NOT SEPARABLE in practice", H41, "NOT SEPARABLE in practice"),
    ("$3.2\\times10^{9}\\,M_\\odot$ of baryons", "hunt_2026/h37_lmc_bound.out", "3.2e9 Msun of baryons"),
    ("A double null", "predictions_2026/SECOND_LAW_HUNT_2026.md", "double null."),
    # section 5, the pointer
    ("badge pointing to 10.5281/zenodo.21702746", "README.md", "Gaia%20DR4%20Pre--registration-10.5281%2Fzenodo.21702746"),
    ("(10.5281/zenodo.21744811) withdrew the branch", "README.md", "(v6, branch withdrawal + conditional demotion)"),
    ("(10.5281/zenodo.21744811) withdrew the branch", "README.md", "[10.5281/zenodo.21744811]"),
    # provenance
    ("found errors in the draft's wording of D2, D3 and D4", DEC, "Corrected between the draft the owner read and this file"),
]


def norm(s):
    return re.sub(r"\s+", " ", s.replace("*", "").replace("`", ""))


def main():
    mutate = "--mutate" in sys.argv
    tex = norm(TEX.read_text(encoding="utf-8"))
    cache, bad = {}, 0
    for frag, rel, lit in E:
        if rel not in cache:
            cache[rel] = norm((ROOT / rel).read_text(encoding="utf-8"))
        want = norm(lit)
        if mutate:
            i = next(k for k, ch in enumerate(want) if ch.isalnum())
            want = want[:i] + ("#" if want[i] != "#" else "@") + want[i + 1:]
        ok = norm(frag) in tex and want in cache[rel]
        if not ok:
            bad += 1
            if not mutate:
                where = "TeX" if norm(frag) not in tex else rel
                print(f"FAIL ({where}): {frag!r} <- {rel}: {lit!r}")
    extra = []
    if not mutate:
        raw = TEX.read_text(encoding="utf-8")
        carried = [ROOT / A2, ROOT / DEC]
        extra.append(("PDF newer than the TeX", PDF.exists() and PDF.stat().st_mtime >= TEX.stat().st_mtime))
        extra.append(("no home path in the TeX or the two carried files",
                      all("/Users/" not in p.read_text(encoding="utf-8") and str(Path.home()) not in p.read_text(encoding="utf-8")
                          for p in [TEX] + carried)))
        extra.append(("22 amendments and no 23rd", (ROOT / PRE / "AMENDMENT22_HASH.txt").exists()
                      and not (ROOT / PRE / "AMENDMENT23_HASH.txt").exists() and "22 amendments" in raw))
        extra.append(("the two carried files are ASCII", all(p.read_bytes().isascii() for p in carried)))
        import hashlib
        h = lambda q: hashlib.sha256((ROOT / q).read_bytes()).hexdigest()
        extra.append(("the sealed sb1_curve.py is unedited and the corrected copy has the stated sha256",
                      h(SB1 + "sb1_curve.py") == "2a8f29f9e7c8f587414664858544603d1300d5dd4e78254c04e82753b741db34"
                      and h(SB1 + "sb1_curve_a2.py") == "4b431be25cfdf0e84a4327b8faf38b35d69234ff1fc45fed66640d52a337ecfa"))
        extra.append(("47106 / 120309 rounds to 39 %", round(100 * 47106 / 120309) == 39))
        reh = (ROOT / REH).read_text(encoding="utf-8").split("== Ou+24 (Gaia DR3) REHEARSAL")[1].split("\n== ")[0]
        p2 = [l.split() for l in reh.splitlines() if l.strip().startswith("P2_") and ":" not in l]
        extra.append(("the Ou+24 rehearsal prints 10 P2 labels (5 rows, 2 footings), all NOT DIAGNOSTIC",
                      len(p2) == 10 and all(" ".join(x[1:]) == "NOT DIAGNOSTIC" for x in p2)))
        extra.append(("(0.3251 - 0.1573) / 0.0737 rounds to 2.3", round((0.3251 - 0.1573) / 0.0737, 1) == 2.3))
        st = (ROOT / (ST + ".out")).read_text(encoding="utf-8"); stm = (ROOT / (ST + "_MUTATE.out")).read_text(encoding="utf-8")
        extra.append(("the naming script's self-test passes and its twin fails", "SELFTEST PASS\nexit 0" in st and "SELFTEST FAIL\nexit 1" in stm))
        extra.append(("the note lists 13 rows of other theory versions", raw.split("\\section*{4.")[1].split("\\section*{5.")[0].count("\\item ") == 13))
        for name, ok in extra:
            if not ok:
                print(f"EXTRA CHECK FAILED: {name}")
    nbad_extra = sum(1 for _, ok in extra if not ok)
    if mutate:
        print(f"MUTATE: {bad} of {len(E)} entries fail (every one must)")
        sys.exit(0 if bad == len(E) else 1)
    print(f"AUDIT: {len(E) - bad} of {len(E)} entries pass; extra checks failed: {nbad_extra} of {len(extra)}")
    sys.exit(1 if (bad or nbad_extra) else 0)


if __name__ == "__main__":
    main()
