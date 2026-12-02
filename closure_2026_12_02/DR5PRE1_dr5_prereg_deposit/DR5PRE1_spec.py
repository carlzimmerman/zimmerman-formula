"""DR5PRE1 spec: the Gaia DR5 pre-registration (clean-astrometry wide-binary subset) as its own Zenodo record, filed
before Gaia DR5 (owner decision 2026-12-02q). Every number the file prints that refers to data or to an earlier record is
traced to a committed file; the numbers that define the registration itself (its thresholds, list and section numbers,
dates, amendment and cut identifiers) are listed as structural items, each with its reason, and the decision arithmetic
is certified in Lean. Read by DR5PRE1_build.py (gate) and DR5PRE1_audit.py (its own re-reading).
kappa = 1/2 FITTED; footings never pooled.
"""
from decimal import Decimal, ROUND_HALF_UP

MD = "prep_2026/gaia_dr5_prep/PREREGISTRATION_DR5_CLEAN_SUBSET.md"
TITLE = ("Gaia DR5 Pre-registration, Filed Before Gaia DR5: The Clean-Astrometry Wide-Binary Subset "
         "(gamma = 1.0725 / 1.0900)")
TITLE_MUST = "Filed Before Gaia DR5"
VERSION = "1.0"
PDFNAME = "DR5PRE1_preregistration_dr5_clean_subset_2026-12-02.pdf"
KEYWORDS = ["Gaia DR5", "Gaia DR4", "wide binaries", "pre-registration", "modified gravity", "MOND", "RUWE"]
RELATED = [{"identifier": "10.5281/zenodo.24763220", "relation": "references", "resource_type": "publication-workingpaper"}]
RELATED_EXTRA_OK = []
DESCRIPTION = (
    "<p><b>A pre-registration filed on 2026-12-02, before any Gaia DR5 data exist (DR5 is expected around 2030). AI-assisted "
    "research programme; not peer reviewed. kappa = 1/2 is fitted; the two footings are scored separately and never pooled. A "
    "plain empirical prediction, not a prediction of the adopted theory (v3s / form B), whose sealed wide-binary value is "
    "1.000.</b></p>"
    "<p>Prediction for the clean-astrometry subset of the Gaia DR5 wide binaries (the lowest third of the larger component "
    "RUWE): gamma = 1.0725 on the canonical footing and 1.0900 on the alt footing. Decision rule per footing: SUPPORTED if "
    "|gamma-hat - prediction| &lt; 2 sigma and gamma-hat - 1 &gt;= 3 sigma; EXCLUDED if |gamma-hat - prediction| &gt;= 3 sigma; "
    "UNDECIDED otherwise. The subset was motivated post hoc by Gaia DR4 (DOI 10.5281/zenodo.24763220); DR4 is the "
    "motivation, never evidence. Stated in advance: SUPPORTED needs sigma &lt;= about 0.024, and UNDECIDED is the expected "
    "word if DR5 does not reach that.</p>"
    "<p>Deposited as its own record so that its time stamp stands alone. The text is the committed file, unchanged; a Lean "
    "certificate checks the decision arithmetic.</p>")

REL = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"
FIT = REL + "/pipeline_dr4_fitlines.out"
OMAP = REL + "/outcome_map_dr4.out"
A14 = REL + "/amdt14_dr4.out"
G11S = REL + "/G11S_seed_mean.out"
WB = REL + "/RESULT_WIDE_BINARIES_2026-12-02.md"
LOG = REL + "/pipeline_dr4.log"
HC1 = "closure_2026_12_03/DR4HC1_hidden_companion_diagnostics/RESULT.md"
BT1 = "closure_2026_12_03/DR4BT1_boost_or_contamination/RESULT.md"
REC2 = "closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_record_v2_0.json"
FORKS = "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-05_DR4_FORKS.md"
CEIL_C = r"^\[A14\] canonical: .*distance to the chain ceiling (\S+) = "
CEIL_A = r"^\[A14\] alt: .*distance to the chain ceiling (\S+) = "
CLEAN_C = r"^\| cleanest third \| canonical \| \*\*(\S+) \+- (\S+)\*\*"
CLEAN_A = r"^\| cleanest third \| alt \| \*\*(\S+) \+- (\S+)\*\*"
CLEAN_N = r"^\| cleanest third \(q = 0\) \| (\d+) \|"


def F(id, ctx, printed, srcs, rule="exact", n=1, derive=None):
    return dict(id=id, ctx=ctx, printed=printed, srcs=srcs, rule=rule, n=n, derive=derive)


def about_n(vals, printed):
    """'about 2,500 pairs': the measured count within 50 of the printed round number"""
    return all(abs(int(v) - int(printed.replace(",", ""))) <= 50 for v in vals)


def about_sigma(vals, printed):
    """'sigma_fit about 0.06': each footing's measured sigma_fit within 0.006 of the printed value"""
    return all(abs(Decimal(v) - Decimal(printed)) <= Decimal("0.006") for v in vals)


def thr(vals, printed):
    """'sigma <= about 0.024': (prediction - 1) / 3 rounded half-up to the printed digits"""
    e = Decimal(printed).as_tuple().exponent
    return ((Decimal(vals[0]) - 1) / 3).quantize(Decimal(1).scaleb(e), rounding=ROUND_HALF_UP) == Decimal(printed)


def _power(vals):
    """pairs needed for sigma = (prediction - 1)/3 by 1/sqrt(N) scaling of sigma_fit alone: from the measured clean third
    (n, sigma_fit canonical) and from the printed round values (2,500 pairs, 0.06)"""
    p, n, s = Decimal(vals[0]), Decimal(vals[1]), Decimal(vals[2])
    t = (p - 1) / 3
    return [n * (s / t) ** 2, Decimal(2500) * (Decimal("0.06") / t) ** 2]


def power_lo(vals, printed):
    return all(x >= Decimal(printed.replace(",", "")) for x in _power(vals))


def power_hi(vals, printed):
    return all(x <= Decimal(printed.replace(",", "")) for x in _power(vals))


POWER_SRCS = [(A14, CEIL_C), (BT1, CLEAN_N), (BT1, CLEAN_C, 2)]

FACTS = [
    F("pred_can", r"gamma = (?P<v>1\.0725)\b", "1.0725", [(A14, CEIL_C)], n=2),
    F("pred_alt", r"(?:1\.0725 / |gamma = )(?P<v>1\.0900)\b", "1.0900", [(A14, CEIL_A)], "numeq", n=2),
    F("pred_can_round", r"empirical prediction, (?P<v>1\.07) / 1\.09 for", "1.07", [(A14, CEIL_C)], "round"),
    F("pred_alt_round", r"empirical prediction, 1\.07 / (?P<v>1\.09) for", "1.09", [(A14, CEIL_A)], "round"),
    F("pred_can_favour", r"favour (?P<v>1\.07) over 1\.00", "1.07", [(A14, CEIL_C)], "round"),
    F("newton_favour", r"favour 1\.07 over (?P<v>1\.00)\)", "1.00", [(OMAP, r"frozen rows: Newton (\S+);")], "numeq"),
    F("sealed_1", r"sealed wide-binary value is (?P<v>1\.000) \(CQ2\)", "1.000", [(FORKS, r"^\| \*\*v3s, screened\*\* \| CQ2 \| = Newton \((\S+)\)")]),
    F("g_can", r"gamma-hat (?P<v>1\.1375) / 1\.1575 \(canonical / alt\)", "1.1375", [(FIT, r"^  catalog \[a0 canonical\]\s+gamma_inf = (\S+) \+- (\S+)  \(")]),
    F("g_alt", r"gamma-hat 1\.1375 / (?P<v>1\.1575) \(canonical / alt\)", "1.1575", [(FIT, r"^  catalog \[a0 alt footing\]\s+gamma_inf = (\S+) \+- (\S+)  \(")]),
    F("doi_results", r"\(DOI (?P<v>10\.5281/zenodo\.\d+)\)", "10.5281/zenodo.24763220", [(REC2, r'"doi": "([^"]+)"')]),
    F("clean_g_can", r"gave (?P<v>1\.065) \+- 0\.065 / 1\.0775", "1.065",
      [(BT1, CLEAN_C), (HC1, r"^\| H2 top / bottom RUWE \| \S+ / (\S+) \(")], "numeq"),
    F("clean_s_can", r"gave 1\.065 \+- (?P<v>0\.065) / 1\.0775", "0.065", [(BT1, CLEAN_C, 2)]),
    F("clean_g_alt", r"0\.065 / (?P<v>1\.0775) \+- 0\.059\.", "1.0775", [(BT1, CLEAN_A), (HC1, r"^\| H2 top / bottom RUWE \| [^|]+\| \S+ / (\S+) \(")], "numeq"),
    F("clean_s_alt", r"1\.0775 \+- (?P<v>0\.059)\.", "0.059", [(BT1, CLEAN_A, 2)]),
    F("a0_can", r"Canonical footing \(a0 = (?P<v>9\.36e-11) m/s", "9.36e-11", [(LOG, r"^a0 canonical (\S+) ")], "numeq"),
    F("a0_alt", r"Alt footing \(a0 = (?P<v>1\.13e-10) m/s", "1.13e-10", [(LOG, r"\| alt (\S+) \(y_extN")], "numeq"),
    F("ruwe_edge", r"max\(ruwe1, ruwe2\) < (?P<v>1\.0127)", "1.0127", [(HC1, r"\(edges (\S+), \S+\)")]),
    F("rchance", r"R_chance < (?P<v>0\.001)", "0.001", [(WB, r"R_chance < (\S+) rung")]),
    F("ladder_lo", r"(?P<v>3)-20 kAU, the NSS-off", "3", [(WB, r"; (\d+)-\d+ kAU 50/51")]),
    F("ladder_hi", r"3-(?P<v>20) kAU, the NSS-off", "20", [(WB, r"; \d+-(\d+) kAU 50/51")]),
    F("k_seeds", r"as the K = (?P<v>50) seed mean", "50", [(G11S, r"^  canonical Delta_bar \S+  SD \S+  SE \S+  \(K = (\d+)\)")]),
    F("gate_can", r"DR4 gates \((?P<v>0\.048) / 0\.058;", "0.048", [(OMAP, r"gate sigma_sys\(b\) < (\S+) / (\S+);")]),
    F("gate_alt", r"DR4 gates \(0\.048 / (?P<v>0\.058);", "0.058", [(OMAP, r"gate sigma_sys\(b\) < (\S+) / (\S+);", 2)]),
    F("clean_n", r"clean third \(about (?P<v>2,500) pairs\)", "2,500", [(BT1, CLEAN_N)], "derived", derive="about_n"),
    F("clean_sfit", r"gave sigma_fit about (?P<v>0\.06)\.", "0.06", [(BT1, CLEAN_C, 2), (BT1, CLEAN_A, 2)], "derived", derive="about_sigma"),
    F("sigma_needed", r"needs sigma <= about (?P<v>0\.024),", "0.024", [(A14, CEIL_C)], "derived", derive="thr"),
    F("pairs_lo", r"about (?P<v>15,000)-20,000 clean pairs", "15,000", POWER_SRCS, "derived", derive="power_lo"),
    F("pairs_hi", r"about 15,000-(?P<v>20,000) clean pairs", "20,000", POWER_SRCS, "derived", derive="power_hi"),
    # used by the Lean certificate only
    F("clean_n_measured", None, "2472", [(BT1, CLEAN_N)]),
]

# structural numbers: definitions of this registration, identifiers, dates (each with its reason; the count is fixed)
ALLOW = [
    dict(id="dates", ctx=r"(?P<v>2026-1[12]-\d\d)", n=4, reason="dates of filing, of the DR4 release and of the 2026-11-15 retirement"),
    dict(id="dr5_year", ctx=r"DR5 is expected around (?P<v>2030)", reason="the expected date of DR5, stated, not data"),
    dict(id="kappa_half", ctx=r"kappa = (?P<v>1/2) FITTED", reason="the coefficient kappa = 1/2 itself (stated as fitted)"),
    dict(id="sections", ctx=r"(?:^| )(?P<v>[0-4])\. (?=Why|The prediction|The sample|Errors|Power)", n=5, reason="section numbers"),
    dict(id="rule_list", ctx=r"(?<= )(?P<v>[1-3])\. (?=SUPPORTED:|EXCLUDED:|UNDECIDED:)", n=3, reason="the decision rule's list numbers"),
    dict(id="amendments", ctx=r"Amendment (?P<v>1[47])\b", n=2, reason="amendment identifiers of PREREGISTRATION_DR4.md"),
    dict(id="cuts", ctx=r"cut (?P<v>1[23]|7)\b", n=3, reason="cut identifiers of the frozen DR4 builder"),
    dict(id="unit_exponent", ctx=r"m/s[^ 0-9]?(?P<v>2)\)", n=2, reason="the unit m/s^2"),
    dict(id="quadrature", ctx=r"sigma_(?:fit|sys)[^ 0-9]?(?P<v>2)\b", n=2, reason="the squares in sigma = sqrt(sigma_fit^2 + sigma_sys^2)"),
    dict(id="rule_two_sigma", ctx=r"\|gamma-hat - prediction\| < (?P<v>2) sigma", reason="the registered SUPPORTED threshold (definition; Lean)"),
    dict(id="rule_three_sigma", ctx=r"(?:gamma-hat - 1 >= |\|gamma-hat - prediction\| >= )(?P<v>3) sigma", n=2,
         reason="the registered Newton-separation and EXCLUDED thresholds (definition; Lean)"),
    dict(id="rule_newton_one", ctx=r"gamma-hat - (?P<v>1) >= 3 sigma", reason="Newton's gamma = 1 in the registered rule (definition)"),
]

QUOTES = [
    dict(id="dr4_label", ctx=r"label UNDECIDED", srcs=[(OMAP, r"^\[canonical\] LABEL: UNDECIDED"), (OMAP, r"^\[alt\] LABEL: UNDECIDED")]),
    dict(id="gate_word", ctx=r"the word is UNDECIDED_GATE", srcs=[("dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py", r"UNDECIDED_GATE")]),
]


def L(id_, kind="fact"):
    f = next(x for x in FACTS if x["id"] == id_)
    v = f["printed"].replace(",", "").lstrip("+")
    return f"(/- {kind} {id_} -/ ({v} : ℚ))"


_p, _q, _one = L("pred_can"), L("pred_alt"), "(1 : ℚ)"
_t = f"(({_p} - {_one}) / 3)"
LEAN = [
    ("canonical_sigma_max_is_29_over_1200", f"({_p} - {_one}) / 3 = 29 / 1200", "by norm_num"),
    ("canonical_sigma_max_prints_about_0_024", f"{L('sigma_needed', 'printed')} - (0.0005 : ℚ) ≤ {_t} ∧ {_t} < {L('sigma_needed', 'printed')} + (0.0005 : ℚ)", "by norm_num"),
    ("canonical_newton_separation_iff_sigma_le_max", f"∀ σ : ℚ, ({_p} - {_one} ≥ 3 * σ ↔ σ ≤ {_t})", "by intro σ; constructor <;> intro h <;> linarith"),
    ("alt_sigma_max_is_3_over_100", f"({_q} - {_one}) / 3 = 3 / 100", "by norm_num"),
    ("alt_newton_separation_iff_sigma_le_max", f"∀ σ : ℚ, ({_q} - {_one} ≥ 3 * σ ↔ σ ≤ ({_q} - {_one}) / 3)", "by intro σ; constructor <;> intro h <;> linarith"),
    ("supported_and_excluded_are_disjoint", "∀ g p σ : ℚ, 0 < σ → ¬ (|g - p| < 2 * σ ∧ |g - p| ≥ 3 * σ)", "by intro g p σ hσ h; linarith [h.1, h.2]"),
    ("supported_reachable_at_the_max_sigma", f"|{_p} - {_p}| < 2 * {_t} ∧ {_p} - {_one} ≥ 3 * {_t}", "by norm_num"),
    ("not_separated_just_above_the_max_sigma", f"¬ ({_p} - {_one} ≥ 3 * (0.0242 : ℚ))", "by norm_num"),
    ("pairs_needed_round_values_between_15000_and_20000",
     f"{L('pairs_lo', 'printed')} ≤ (2500 : ℚ) * ({L('clean_sfit', 'printed')} / {_t}) ^ 2 ∧ (2500 : ℚ) * ({L('clean_sfit', 'printed')} / {_t}) ^ 2 ≤ {L('pairs_hi', 'printed')}",
     "by norm_num"),
    ("pairs_needed_measured_clean_third_between_15000_and_20000",
     f"{L('pairs_lo', 'printed')} ≤ {L('clean_n_measured')} * ({L('clean_s_can')} / {_t}) ^ 2 ∧ {L('clean_n_measured')} * ({L('clean_s_can')} / {_t}) ^ 2 ≤ {L('pairs_hi', 'printed')}",
     "by norm_num"),
]

TWIN_FACT = "g_can"
TWIN_NUMBER = ("gamma-hat 1.1375 / 1.1575", "gamma-hat 1.1385 / 1.1575")
