"""CLS1 spec: the closure statement after Gaia DR4 as its own Zenodo record (owner decision 2026-12-02q).
Every number the statement prints is traced here to a committed file: (context in the PDF text, printed value,
sources, rule). Read by CLS1_build.py (gate) and CLS1_audit.py (its own re-reading). kappa = 1/2 FITTED; footings never pooled.
"""
from decimal import Decimal

MD = "closure_2026_12_02/CLOSURE_STATEMENT_GAIA_DR4_2026-12-02.md"
TITLE = "Closure Statement after Gaia DR4 (2026-12-02): What the Registered Results Leave Open"
TITLE_MUST = "Closure Statement after Gaia DR4"
VERSION = "1.0"
PDFNAME = "CLS1_closure_statement_gaia_dr4_2026-12-02.pdf"
KEYWORDS = ["Gaia DR4", "wide binaries", "modified gravity", "MOND", "Milky Way rotation curve", "pre-registration", "closure statement"]
RELATED = [{"identifier": "10.5281/zenodo.24763220", "relation": "references", "resource_type": "publication-workingpaper"},
           {"identifier": "10.5281/zenodo.24760340", "relation": "references", "resource_type": "publication-workingpaper"},
           {"identifier": "10.5281/zenodo.24760341", "relation": "references", "resource_type": "publication-workingpaper"},
           {"identifier": "10.5281/zenodo.22563139", "relation": "references", "resource_type": "publication-workingpaper"}]
RELATED_EXTRA_OK = []
DESCRIPTION = (
    "<p><b>Closure statement after Gaia DR4 (ESA released DR4 on 2026-12-02). AI-assisted research programme; not peer reviewed. "
    "kappa = 1/2 is fitted; the two footings are reported separately and never pooled. It states the status of the theory after "
    "the registered DR4 results; it is a new record, not a version of the results record.</b></p>"
    "<p>The registered primary fit gives gamma-hat = 1.1375 +- 0.0475 (canonical) and 1.1575 +- 0.0487 (alt); the registered "
    "label is UNDECIDED on both footings, the R statistic is UNDECIDED and the Milky Way reads LEVEL / NOT DIAGNOSTIC. Post hoc "
    "lanes find the excess partly linked to astrometric quality and companion indicators; how much is unseen companions is open. "
    "Closed: kappa = 1/2 is fitted, not derived; no relativistic theory in the record gives the wide-binary excess and passes "
    "Saturn's orbit. Left to new data: Gaia DR5 (a pre-registration filed before DR5) and a0 at high redshift.</p>"
    "<p>Every number in the text is read from committed files by script and audited; a Lean certificate checks the printed "
    "arithmetic. Full DR4 results: DOI 10.5281/zenodo.24763220 (concept 10.5281/zenodo.24760340).</p>")

REL = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"
FIT = REL + "/pipeline_dr4_fitlines.out"
OMAP = REL + "/outcome_map_dr4.out"
G14 = REL + "/G14_cfg816_r_dr4.out"
G11S = REL + "/G11S_seed_mean.out"
WB = REL + "/RESULT_WIDE_BINARIES_2026-12-02.md"
MW = REL + "/milky_way/RESULT_MILKY_WAY_2026-12-02.md"
LOG = REL + "/pipeline_dr4.log"
NZ1 = "closure_2026_12_03/DR4NZ1_noise_inflation/RESULT.md"
HC1 = "closure_2026_12_03/DR4HC1_hidden_companion_diagnostics/RESULT.md"
BT1 = "closure_2026_12_03/DR4BT1_boost_or_contamination/RESULT.md"
PMA1 = "closure_2026_12_03/DR4PMA1_motion_change_companion_test/RESULT.md"
VET1 = "closure_2026_12_01/VET1_dr4_information_vetoes/RESULT.md"
KDR4 = "closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/RESULT.md"
REC2 = "closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_record_v2_0.json"
REC1 = "closure_2026_12_02/DR4RES1_results_deposit/early_note/DR4RES1_record_v1.json"
ZREC = "closure_2026_12_02/DR4FRZ_freeze_proof/zenodo_records.json"
PRE4 = "prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md"
FORKS = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-05_DR4_FORKS.md"
PRE5 = "prep_2026/gaia_dr5_prep/PREREGISTRATION_DR5_CLEAN_SUBSET.md"

CAT_C = r"catalog \[a0 canonical\]\s+gamma_inf = [^\n]*\n"
CAT_A = r"catalog \[a0 alt footing\]\s+gamma_inf = [^\n]*\n"
E7_RAW = r"    \[7\(e\)\] raw gamma_hat = \S+, sigma_fit = \S+; distance to Newton 1\.000 = \+(\S+) sigma_fit\n"
E7_A10 = r"    \[7\(e\)\] IN FORCE \(Amdt 10, MG arm, BAND\): canonical \S+ = (\S+) / top \S+ = \S+; alt \S+ = (\S+) / top "
BT1_MEAS = r"^\| measured \| \*\*(\+\S+) \+- (\S+) \(\+(\S+) sigma\)\*\* \| \*\*\+\S+ \+- \S+ \(\+(\S+) sigma\)\*\* \|"
PMA1_Q = r"^\| both quiet \| 2897 \| [^|]+\| [^|]+\| (\S+) \+- (\S+) \([^|]*\| (\S+) \+- (\S+) \("


def F(id, ctx, printed, srcs, rule="exact", n=1, derive=None):
    return dict(id=id, ctx=ctx, printed=printed, srcs=srcs, rule=rule, n=n, derive=derive)


def pct_about(vals, printed):
    """'about 15 % above Newton': 100 (gamma-hat - 1) within 1.5 of the printed percentage on each footing."""
    return all(abs(100 * (Decimal(v) - 1) - Decimal(printed)) <= Decimal("1.5") for v in vals)


def absdiff(vals, printed):
    return abs(Decimal(vals[0]) - Decimal(vals[1])) == Decimal(printed)


def neg_round(vals, printed):
    """a printed unsigned distance equals the source's negative distance rounded half-up to the printed digits."""
    from decimal import ROUND_HALF_UP
    e = Decimal(printed).as_tuple().exponent
    return all(Decimal(v) < 0 and (-Decimal(v)).quantize(Decimal(1).scaleb(e), rounding=ROUND_HALF_UP) == Decimal(printed) for v in vals)


FACTS = [
    F("doi_results", r"full results: DOI (?P<v>10\.5281/zenodo\.\d+)", "10.5281/zenodo.24763220", [(REC2, r'"doi": "([^"]+)"')]),
    F("doi_concept", r"concept (?P<v>10\.5281/zenodo\.\d+); early", "10.5281/zenodo.24760340", [(REC2, r'"concept_doi": "([^"]+)"')]),
    F("doi_early", r"dated before any label: (?P<v>10\.5281/zenodo\.\d+)\)", "10.5281/zenodo.24760341", [(REC1, r'"doi": "([^"]+)"')]),
    F("doi_highz", r"frozen test, DOI (?P<v>10\.5281/zenodo\.\d+)\)", "10.5281/zenodo.22563139",
      [(ZREC, r'"22563139": \{\s*"conceptdoi": "[^"]+",\s*"created": "[^"]+",\s*"doi": "([^"]+)"')]),
    F("n_pairs", r"on (?P<v>7,416) pairs with every cut", "7,416", [(LOG, r"^\[catalog\] \S+: N=(\d+)$")], "int"),
    F("g_can", r"gamma-hat = (?P<v>1\.1375) \+- 0\.0475 \(canonical\)", "1.1375", [(FIT, r"^  catalog \[a0 canonical\]\s+gamma_inf = (\S+) \+- (\S+)  \(")]),
    F("s_can", r"gamma-hat = 1\.1375 \+- (?P<v>0\.0475) \(canonical\)", "0.0475", [(FIT, r"^  catalog \[a0 canonical\]\s+gamma_inf = (\S+) \+- (\S+)  \(", 2)]),
    F("g_alt", r"and (?P<v>1\.1575) \+- 0\.0487 \(alt\)", "1.1575", [(FIT, r"^  catalog \[a0 alt footing\]\s+gamma_inf = (\S+) \+- (\S+)  \(")]),
    F("s_alt", r"and 1\.1575 \+- (?P<v>0\.0487) \(alt\)", "0.0487", [(FIT, r"^  catalog \[a0 alt footing\]\s+gamma_inf = (\S+) \+- (\S+)  \(", 2)]),
    F("pct_excess", r"about (?P<v>15) % above Newton", "15",
      [(FIT, r"^  catalog \[a0 canonical\]\s+gamma_inf = (\S+) "), (FIT, r"^  catalog \[a0 alt footing\]\s+gamma_inf = (\S+) ")], "derived", derive="pct_about"),
    F("d_newton_can", r"(?P<v>2\.9) / 3\.2 sigma_fit from 1\.000", "2.9", [(FIT, CAT_C + E7_RAW)], "round"),
    F("d_newton_alt", r"2\.9 / (?P<v>3\.2) sigma_fit from 1\.000", "3.2", [(FIT, CAT_A + E7_RAW)], "round"),
    F("newton_ref", r"sigma_fit from (?P<v>1\.000), and", "1.000", [(OMAP, r"frozen rows: Newton (\S+);")]),
    F("d_anchor_can", r"(?P<v>0\.5) / 0\.7 sigma_fit from the bare law", "0.5", [(FIT, CAT_C + r"[^\n]*\n" + E7_A10)], "derived", derive="neg_round"),
    F("d_anchor_alt", r"0\.5 / (?P<v>0\.7) sigma_fit from the bare law", "0.7", [(FIT, CAT_A + r"[^\n]*\n" + E7_A10, 2)], "derived", derive="neg_round"),
    F("anchor_can", r"in-force anchors \((?P<v>1\.1614) / 1\.1917\)", "1.1614", [(OMAP, r"law-first anchor = Arm A floor \(canonical (\S+), alt (\S+)\)")]),
    F("anchor_alt", r"in-force anchors \(1\.1614 / (?P<v>1\.1917)\)", "1.1917", [(OMAP, r"law-first anchor = Arm A floor \(canonical (\S+), alt (\S+)\)", 2)]),
    F("prereg_year", r"The July (?P<v>2026) pre-registration", "2026", [(PRE4, r"^\*\*Frozen: (\d{4})-07-\d\d\.")]),
    F("mg_target", r"framework-as-MG target, (?P<v>1\.137), lies", "1.137", [(PRE4, r"^\| framework-as-MG \(AQUAL-EFE point-field, framework nu\) \| (\S+) \(computed")]),
    F("mg_gap", r"lies (?P<v>0\.0005) from the canonical", "0.0005",
      [(PRE4, r"^\| framework-as-MG \(AQUAL-EFE point-field, framework nu\) \| (\S+) \(computed"), (FIT, r"^  catalog \[a0 canonical\]\s+gamma_inf = (\S+) ")],
      "derived", derive="absdiff"),
    F("noise_pct", r"produce about (?P<v>5) % of it", "5", [(NZ1, r"account for about (\d+) % of the excess")]),
    F("nss_can", r"by (?P<v>\+0\.002) / \+0\.005 averaged", "+0.002", [(G11S, r"^  canonical Delta_bar (\S+) ")], "round"),
    F("nss_alt", r"by \+0\.002 / (?P<v>\+0\.005) averaged", "+0.005", [(G11S, r"^  alt\s+Delta_bar (\S+) ")], "round"),
    F("nss_seeds", r"averaged over (?P<v>50) seeds", "50", [(G11S, r"^  canonical Delta_bar \S+  SD \S+  SE \S+  \(K = (\d+)\)"),
                                                          (G11S, r"^  alt\s+Delta_bar \S+  SD \S+  SE \S+  \(K = (\d+)\)")]),
    F("pma1_dd", r"binned excess \((?P<v>3\.0) sigma\)", "3.0",
      [(PMA1, r"^\| r_b \(the lane's word, footing-free\) \| \*\*EXCESS FOLLOWS THE MOTION CHANGE\*\* \| \+\S+ \+- \S+ \(\+(\S+) sigma\)")], "round"),
    F("quiet_g_can", r"give (?P<v>1\.1775) \+- 0\.078 / 1\.1275", "1.1775", [(PMA1, PMA1_Q)]),
    F("quiet_s_can", r"give 1\.1775 \+- (?P<v>0\.078) / 1\.1275", "0.078", [(PMA1, PMA1_Q, 2)]),
    F("quiet_g_alt", r"0\.078 / (?P<v>1\.1275) \+- 0\.076", "1.1275", [(PMA1, PMA1_Q, 3)]),
    F("quiet_s_alt", r"1\.1275 \+- (?P<v>0\.076)\.", "0.076", [(PMA1, PMA1_Q, 4)]),
    F("bt1_zA", r"\((?P<v>2\.9) sigma, DR4BT1\)", "2.9", [(BT1, BT1_MEAS, 3)], "round"),
    F("bt1_template", r"same slope \((?P<v>\+0\.037) against", "+0.037",
      [(BT1, r"^\| companion template \(0\.15 km/s per axis on every top-third pair\) \| (\S+) \(measured")]),
    F("bt1_bA", r"the measured (?P<v>\+0\.030) \+- 0\.011\)", "+0.030", [(BT1, BT1_MEAS, 1)]),
    F("bt1_bA_err", r"the measured \+0\.030 \+- (?P<v>0\.011)\)", "0.011", [(BT1, BT1_MEAS, 2)]),
    F("clean_g_can", r"\(gamma-hat (?P<v>1\.065) \+- 0\.065 /", "1.065",
      [(BT1, r"^\| cleanest third \| canonical \| \*\*(\S+) \+- (\S+)\*\*"), (HC1, r"^\| H2 top / bottom RUWE \| \S+ / (\S+) \(")], "round"),
    F("clean_s_can", r"\(gamma-hat 1\.065 \+- (?P<v>0\.065) /", "0.065", [(BT1, r"^\| cleanest third \| canonical \| \*\*(\S+) \+- (\S+)\*\*", 2)]),
    F("clean_g_alt", r"0\.065 / (?P<v>1\.078) \+- 0\.059\)", "1.078",
      [(BT1, r"^\| cleanest third \| alt \| \*\*(\S+) \+- (\S+)\*\*"), (HC1, r"^\| H2 top / bottom RUWE \| [^|]+\| \S+ / (\S+) \(")], "round"),
    F("clean_s_alt", r"1\.078 \+- (?P<v>0\.059)\)", "0.059", [(BT1, r"^\| cleanest third \| alt \| \*\*(\S+) \+- (\S+)\*\*", 2)]),
    F("bt1_zQ", r"DR4BT1 (?P<v>4\.6) sigma at fixed acceleration", "4.6", [(BT1, BT1_MEAS, 4)], "round"),
    F("mw_a0", r"a0 = (?P<v>1\.09e-10) m/s", "1.09e-10",
      [(KDR4, r"a0 = 9\.36e-11 x 0\.580/0\.5 = (\S+) and"), (KDR4, r"x 0\.4825/0\.5 = (\S+) m/s\^2")], "round"),
    F("full_can", r"lines not reached: (?P<v>\+2\.19) / \+2\.75 sigma", "+2.19", [(OMAP, r"^\[canonical\] D2 rows .*distances \(g-1\)/sigma (\S+),")]),
    F("full_alt", r"lines not reached: \+2\.19 / (?P<v>\+2\.75) sigma", "+2.75", [(OMAP, r"^\[alt\] D2 rows .*distances \(g-1\)/sigma (\S+),")]),
    F("three_sigma_line", r"\((?P<v>3)-sigma lines not reached", "3", [(OMAP, r"sigma = sqrt\(sigma_fit\^2 \+ sigma_sys\^2\); (\d) sigma$")]),
    F("R", r"R statistic UNDECIDED \((?P<v>1\.1033) \+- 0\.1590\)", "1.1033", [(OMAP, r"^\[R\] CFG825 primary: R (\S+)  sigma_R (\S+) "),
                                                                                  (G14, r"^  primary\s+R (\S+) ")]),
    F("sigma_R", r"\(1\.1033 \+- (?P<v>0\.1590)\)", "0.1590", [(OMAP, r"^\[R\] CFG825 primary: R (\S+)  sigma_R (\S+) ", 2),
                                                                 (G14, r"^  primary\s+R \S+ .*-> sigma_R (\S+) ")]),
    F("sealed_1", r"\(sealed (?P<v>1\.000)\)", "1.000", [(FORKS, r"^\| \*\*v3s, screened\*\* \| CQ2 \| = Newton \((\S+)\)")]),
    F("screens_1", r"screens to (?P<v>1\.000);", "1.000", [(FORKS, r"^\| \*\*v3s, screened\*\* \| CQ2 \| = Newton \((\S+)\)")]),
    F("kappa_gal", r"measured at (?P<v>0\.551) \+- 0\.043 by galaxies", "0.551", [(KDR4, r"\(record (\S+) \+- (\S+)\)")]),
    F("kappa_gal_err", r"measured at 0\.551 \+- (?P<v>0\.043) by galaxies", "0.043", [(KDR4, r"\(record (\S+) \+- (\S+)\)", 2)]),
    F("spotcheck", r"the (?P<v>1,047)-pair spot-check", "1,047", [(WB, r"over ([\d,]+) pairs, 0 differences")]),
    F("dr5_year", r"Gaia DR5 \(about (?P<v>2030)\)", "2030", [(PRE5, r"DR5 is expected around (\d{4})")]),
    F("dr5_can", r"gamma = (?P<v>1\.0725) / 1\.0900 in the lowest-RUWE", "1.0725", [(PRE5, r"gamma = (1\.\d+)\. Alt footing")]),
    F("dr5_alt", r"gamma = 1\.0725 / (?P<v>1\.0900) in the lowest-RUWE", "1.0900", [(PRE5, r"Alt footing \(a0 = 1\.13e-10 m/s\^2\): gamma = (1\.\d+)\.")]),
    F("dr5_newton_sigma", r"from Newton at (?P<v>3) sigma\.", "3", [(PRE5, r"gamma-hat - 1 >= (\d) sigma")]),
    # used by the Lean certificate only (not printed in the statement)
    F("sb_can", None, "0.0629", [(OMAP, r"^\[canonical\] gamma-hat .*-> sigma_b (\S+)$")]),
    F("sb_alt", None, "0.0572", [(OMAP, r"^\[alt\] gamma-hat .*-> sigma_b (\S+)$")]),
    F("kbest_can", None, "0.580", [(KDR4, r"^\| canonical \(rho_Lambda\) \| \*\*\S+ - \S+\*\* \| (\S+) \(chi2")]),
    F("kbest_alt", None, "0.4825", [(KDR4, r"^\| alt \(rho_total\) \| \*\*\S+ - \S+\*\* \| (\S+) \(chi2")]),
    F("a0_can", None, "9.360e-11", [(LOG, r"^a0 canonical (\S+) ")]),
    F("a0_alt", None, "1.130e-10", [(LOG, r"\| alt (\S+) \(y_extN")]),
]

# structural numbers: neither data nor results (each with its reason; the count is fixed)
ALLOW = [
    dict(id="title_date", ctx=r"Closure statement after Gaia DR4, (?P<v>2026-12-02)", reason="the date of the statement"),
    dict(id="kappa_half", ctx=r"kappa = (?P<v>1/2)", n=4, reason="the coefficient kappa = 1/2 itself (stated as fitted)"),
    dict(id="law_half", ctx=r"a0 = \((?P<v>1/2)\) c sqrt", reason="the law's own form"),
    dict(id="list_numbers", ctx=r"(?<= )(?P<v>[1-5])\. (?=[A-Za-z])", n=7, reason="list numbering"),
    dict(id="au_10", ctx=r"separates a (?P<v>10) AU orbit", reason="illustrative scale of the posed problem (a planetary orbit), not data"),
    dict(id="au_10000", ctx=r"from a (?P<v>10,000) AU orbit", reason="illustrative scale of the posed problem (a wide binary), not data"),
    dict(id="unit_exponent", ctx=r"1\.09e-10 m/s[^ 0-9]?(?P<v>2) on both", reason="the unit m/s^2"),
    dict(id="z_25", ctx=r"galaxy at z about (?P<v>2\.5) \(frozen test", reason="the redshift of the frozen high-z test, registered in DOI 10.5281/zenodo.22563139"),
]

# quoted words: each must be found in its source
QUOTES = [
    dict(id="nz1_word", ctx=r"DR4NZ1: NOISE NEGLIGIBLE", srcs=[(NZ1, r"\*\*NOISE NEGLIGIBLE\*\*")]),
    dict(id="vet1_word", ctx=r'VET1: "no contamination signal from this veto"', srcs=[(VET1, r'(?i)\*\*"No contamination signal from this veto"\*\*')]),
    dict(id="hc1_word", ctx=r"DR4HC1: MIXED", srcs=[(HC1, r"^\*\*MIXED\.\*\*")]),
    dict(id="mw_words", ctx=r"LFL1 LEVEL; MWB1 NOT DIAGNOSTIC", srcs=[(MW, r"\| every row NOT DIAGNOSTIC \| every row NOT DIAGNOSTIC \|"), (MW, r"\| vector LEVEL \(chi2 form B")]),
    dict(id="wb_label", ctx=r"Wide binaries canonical and alt UNDECIDED", srcs=[(OMAP, r"^\[canonical\] LABEL: UNDECIDED"), (OMAP, r"^\[alt\] LABEL: UNDECIDED")]),
    dict(id="r_label", ctx=r"R statistic UNDECIDED", srcs=[(OMAP, r"^\[R\] CFG825 primary: .*-> UNDECIDED")]),
    dict(id="spot_word", ctx=r"TRANSPORT IDENTICAL", srcs=[(WB, r"read TRANSPORT IDENTICAL")]),
    dict(id="kdr4_word", ctx=r"kappa = 1/2 lies inside the allowed range on both \(KDR4\)", srcs=[(KDR4, r"kappa = 1/2 is INSIDE the B1 envelope on both footings")]),
    dict(id="pma1_word", ctx=r"\(DR4PMA1\), does track the binned excess", srcs=[(PMA1, r"\*\*EXCESS FOLLOWS THE MOTION CHANGE\*\*")]),
]


def L(id_, kind="fact"):
    """a marked Lean literal: the fact's source value (kind fact) or the printed value (kind printed)"""
    f = next(x for x in FACTS if x["id"] == id_)
    v = f["printed"].replace(",", "").lstrip("+")
    return f"(/- {kind} {id_} -/ ({v} : ℚ))"


def _iv(x, p, h):
    """x lies in the half-open rounding interval of printed value p: p - h <= x < p + h"""
    return f"{p} - {h} ≤ {x} ∧ {x} < {p} + {h}"


_g, _s, _G, _S = L("g_can"), L("s_can"), L("g_alt"), L("s_alt")
_one = L("newton_ref")
LEAN = [
    ("distance_to_newton_canonical_prints_2_9", _iv(f"({_g} - {_one}) / {_s}", L("d_newton_can", "printed"), "(0.05 : ℚ)"), "by norm_num"),
    ("distance_to_newton_alt_prints_3_2", _iv(f"({_G} - {_one}) / {_S}", L("d_newton_alt", "printed"), "(0.05 : ℚ)"), "by norm_num"),
    ("distance_to_anchor_canonical_prints_0_5", _iv(f"({L('anchor_can')} - {_g}) / {_s}", L("d_anchor_can", "printed"), "(0.05 : ℚ)"), "by norm_num"),
    ("distance_to_anchor_alt_prints_0_7", _iv(f"({L('anchor_alt')} - {_G}) / {_S}", L("d_anchor_alt", "printed"), "(0.05 : ℚ)"), "by norm_num"),
    ("mg_target_gap_is_0_0005", f"|{_g} - {L('mg_target')}| = {L('mg_gap', 'printed')}", "by norm_num [abs_of_pos]"),
    ("excess_about_15_percent", f"|100 * ({_g} - {_one}) - {L('pct_excess', 'printed')}| ≤ (1.5 : ℚ) ∧ |100 * ({_G} - {_one}) - {L('pct_excess', 'printed')}| ≤ (1.5 : ℚ)",
     "by norm_num [abs_le]"),
    ("full_error_distance_canonical_prints_2_19", _iv(f"({_g} - {_one}) / {L('sb_can')}", L("full_can", "printed"), "(0.005 : ℚ)"), "by norm_num"),
    ("full_error_distance_alt_prints_2_75", _iv(f"({_G} - {_one}) / {L('sb_alt')}", L("full_alt", "printed"), "(0.005 : ℚ)"), "by norm_num"),
    ("mw_a0_canonical_prints_1_09e_10", _iv(f"{L('a0_can')} * {L('kbest_can')} / (0.5 : ℚ)", L("mw_a0", "printed"), "(0.005e-10 : ℚ)"), "by norm_num"),
    ("mw_a0_alt_prints_1_09e_10", _iv(f"{L('a0_alt')} * {L('kbest_alt')} / (0.5 : ℚ)", L("mw_a0", "printed"), "(0.005e-10 : ℚ)"), "by norm_num"),
]

TWIN_FACT = "g_can"
TWIN_NUMBER = ("1.1375 +- 0.0475 (canonical)", "1.1385 +- 0.0475 (canonical)")
