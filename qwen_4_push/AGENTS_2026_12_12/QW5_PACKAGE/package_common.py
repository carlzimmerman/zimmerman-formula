"""QW5_PACKAGE · common data and the tally engine.

Read-only inputs: the record's gate words and numbers are copied from
qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/gate_paths.json (commit 9364cf72fe) and from the
wave-5 lane files named in each entry's `source`. Nothing here computes new physics; every number
is either read or is arithmetic on read numbers, and the arithmetic is asserted.

Frozen in FROZEN_CRITERIA.md (commit 53caa06d45). This module implements §2-§6 of it exactly.
"""

LANE = "QW5_PACKAGE"
WAVE = "2026-12-12"
TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never "
               "pooled; adopts nothing; changes no gate word.")

FOOTINGS = {
    "canonical_a0": 9.3603e-11,
    "alt_a0": 1.1312e-10,
    "pooled": False,
    "note": "canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2; never pooled",
}

# ---------------------------------------------------------------------------------------------
# the seventeen tally rows, in order; each parent is represented by its carried sub-row
# ---------------------------------------------------------------------------------------------
ROWS: list[dict] = [
    dict(id="G0", carries="G0b", word_can="NO-GO (PROVEN)", word_alt="NO-GO (PROVEN)",
         cls="framework-movable", requirement="rule 6's charge delivered by the action's own "
         "clock flow at moving R3: D_3 >= 1 on both footings and A5 = 5.41/(C_law/M_b) >= 1",
         record_file="closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md",
         cite="QW5_GATE_PATHS 800891f37d row G0b; QW5_ACTION_TERM a889e7715b"),
    dict(id="G1", carries="-", word_can="PASSES", word_alt="PASSES", cls="regression",
         requirement="|Q2| <= 5.2e-27 s^-2 on both footings with an independent second calculation",
         record_file="rebuild_2026_10_22/AX1_action_for_law/v3s/README.md",
         cite="QW5_GATE_PATHS 800891f37d row G1"),
    dict(id="G2", carries="-", word_can="FAILS", word_alt="FAILS", cls="framework-movable",
         requirement="gamma_v - 1 in [0.1614, 0.1814] canonical, [0.1917, 0.2267] alt",
         record_file="cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md",
         cite="QW5_GATE_PATHS 800891f37d row G2; QW5_G2_PATH 617d9d6c70"),
    dict(id="G3", carries="-", word_can="PASSES", word_alt="PASSES", cls="regression",
         requirement="gamma - 1 <= 9.8e-14 can / 1.3e-13 alt; beta - 1 <= 1.1e-12; Mars within bound",
         record_file="rebuild_2026_10_22/V3W_v3s_weak_spots/README.md",
         cite="QW5_GATE_PATHS 800891f37d row G3"),
    dict(id="G4", carries="-", word_can="PASSES", word_alt="PASSES", cls="regression",
         requirement="c_T = c derived, |c_T/c - 1| inside the GW170817 window",
         record_file="rebuild_2026_10_22/V3W_v3s_weak_spots/README.md",
         cite="QW5_GATE_PATHS 800891f37d row G4"),
    dict(id="G5", carries="-", word_can="PASSES", word_alt="PASSES", cls="regression",
         requirement="Psi_1 = Phi_1 at O(GM) derived; slip <= 5.9e-15; M_lens/M_dyn = 1 to 6.5e-5",
         record_file="rebuild_2026_10_22/V3W_v3s_weak_spots/README.md",
         cite="QW5_GATE_PATHS 800891f37d row G5"),
    dict(id="G6", carries="-", word_can="PASSES", word_alt="PASSES", cls="regression",
         requirement="L* >= 21.7 pc can / 22.9 pc alt, and the L* = 25 pc column not rejected",
         record_file="doors_push_2026_10_22/D10_native_Lstar/README.md",
         cite="QW5_GATE_PATHS 800891f37d row G6"),
    dict(id="G7", carries="-", word_can="PASSES", word_alt="PASSES", cls="regression",
         requirement="no particle species (or a checked non-detection under decision 12-08b)",
         record_file="closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md",
         cite="QW5_GATE_PATHS 800891f37d row G7"),
    dict(id="G8", carries="-", word_can="PASSES", word_alt="PASSES", cls="regression",
         requirement="G8a, G8b within limits L1-L5, G8c by criterion B, criterion-A failure printed",
         record_file="closure_2026_12_04/H2N3_h2_step2_independent_review/REVIEW.md",
         cite="QW5_GATE_PATHS 800891f37d row G8; QW5_HEALTH_SCREEN 0c8ef60c8c"),
    dict(id="G9", carries="-", word_can="PASSES", word_alt="PASSES", cls="regression",
         requirement="alpha1 = alpha2 = 0 derived at beta = 0, within the published bounds",
         record_file="rebuild_2026_10_22/AX1_action_for_law/v3s/README.md",
         cite="QW5_GATE_PATHS 800891f37d row G9"),
    dict(id="G10", carries="G10c", word_can="FAILS", word_alt="FAILS", cls="framework-movable",
         requirement="HUD median and AGC 114905 upper 95% end >= -0.10 dex; and a central dark "
         "fraction inside R_E matching the SLACS median (60.5% Chabrier / 31.0% Salpeter)",
         record_file="closure_2026_12_08/HCR1_hud_joint_corner/RESULT.md",
         cite="QW5_GATE_PATHS 800891f37d row G10c; QW5_MEMBER_VS_LENS fdebbb9ebe; "
               "QW5_LENS_Q2 254b868860"),
    dict(id="G11", carries="G11a", word_can="FAILS", word_alt="FAILS", cls="framework-movable",
         requirement="every radius group within 2 sigma and chi^2 p >= 0.01 at CENTRAL in every "
         "R3 variant",
         record_file="closure_2026_12_03/FBR1_form_b_rows_at_p9/RESULT.md",
         cite="QW5_GATE_PATHS 800891f37d row G11a; QW5_G11A_WITNESS dcc4d55139"),
    dict(id="G12", carries="-", word_can="PASSES", word_alt="PASSES", cls="regression",
         requirement="no MWB1 row EXCLUDED and LFL1 not preferring the rival halo",
         record_file="dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/"
                     "RESULT_MILKY_WAY_2026-12-02.md",
         cite="QW5_GATE_PATHS 800891f37d row G12"),
    dict(id="G13", carries="G13a", word_can="FAILS", word_alt="FAILS", cls="framework-movable",
         requirement="|Z| <= 2 in both h cells (h 0.672 / 0.686) on both footings",
         record_file="rebuild_2026_10_22/ZN4_cluster_resolution/README.md",
         cite="QW5_GATE_PATHS 800891f37d row G13a"),
    dict(id="G14", carries="-", word_can="PASSES", word_alt="PASSES", cls="regression",
         requirement="the record's CMB rows hold for the content; the share 5.41 is fitted",
         record_file="closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md",
         cite="QW5_GATE_PATHS 800891f37d row G14"),
    dict(id="G15", carries="-", word_can="NOT DECIDED", word_alt="NOT DECIDED",
         cls="data-only",
         requirement="a registered post-DR4 sample (D15) whose label separates the law-first and "
         "screened readings at 3 sigma_b",
         record_file="dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out",
         cite="QW5_GATE_PATHS 800891f37d row G15; QW5_G2_PATH 617d9d6c70"),
    dict(id="G16", carries="-", word_can="NOT DECIDED", word_alt="NOT DECIDED",
         cls="framework-movable",
         requirement="D16 (unused accelerations or a published K_z) plus an equation-fixed round "
         "shape and a blind pass under G16-P",
         record_file="closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/RESULT.md",
         cite="QW5_GATE_PATHS 800891f37d row G16"),
]

ROW_IDS = [r["id"] for r in ROWS]
PASS_SET = [r["id"] for r in ROWS if r["word_can"] == "PASSES"]
FAIL_SET = [r["id"] for r in ROWS if r["word_can"] in ("FAILS", "NO-GO (PROVEN)")]
ND_SET = [r["id"] for r in ROWS if r["word_can"] == "NOT DECIDED"]
REGRESSION_LEAVES = ["G0a", "G1", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10a", "G11c", "G12",
                     "G14"]

# ---------------------------------------------------------------------------------------------
# the adoptable item roster (frozen in FROZEN_CRITERIA.md §3)
# ---------------------------------------------------------------------------------------------
ITEMS: list[dict] = [
    dict(id="I1", name="TERM", in_roster=True, postulates=2, decisions=0, data=0,
         status="POSTULATED x2 (P_EX, P_DON)",
         credits=["G0b"], credits_with=["I10"], breaks=[], leaf_breaks=[], key_conflicts=0,
         inherited_conflicts=0,
         buys_note="G0b only if I10 is also IN; under the frozen target D_3 >= 1 the term "
                   "delivers nothing to the row (conservation ceiling)",
         falsifier="a formation run whose charge ledger at the moving surface closes with no "
                   "exchange at Q_req/Delta_tau; or the released energy 9.1373e51 / 1.2727e52 J "
                   "not carried away; or Delta p >= 1 (it is 0.039805 / 0.041560)",
         falsifiability=2,
         cite="QW5_ACTION_TERM a889e7715b; QW5_G0B_POST 1e7deab602; QW5_FORMATION_NORM",
         record_file="qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/REPORT.md",
         doors=[]),
    dict(id="I2", name="G11A_READ", in_roster=True, postulates=0, decisions=1, data=0,
         status="OWNER-DECISION (which object rule 6's supply condition binds)",
         credits=["G11a"], credits_with=[], breaks=[], leaf_breaks=[], key_conflicts=0,
         inherited_conflicts=0,
         buys_note="dissolves the K1 supply conflict: the W1 table's ceiling 1.6115852635194199 "
                   "exceeds m_min 0.836789 / 0.787286, where the universal ceiling 0.7800433013 "
                   "does not (1.0728x / 1.0093x over)",
         falsifier="a measured donor whose depletion falls below d_req 0.5957795496 (low-mass "
                   "field) or 0.3172873259 (union); or the universal reading upheld, which leaves "
                   "G11a FAILS at 1.0728x / 1.0093x",
         falsifiability=2,
         cite="QW5_DONOR 3690afacd7; QW5_G11A_WITNESS dcc4d55139; astra_63_push/LENSING.md "
              "f700a12b4a section 3",
         record_file="qwen_4_push/AGENTS_2026_12_12/QW5_DONOR/REPORT.md",
         doors=[]),
    dict(id="I3", name="D15_RETIRE", in_roster=True, postulates=0, decisions=1, data=1,
         status="DATA (D15) + OWNER-DECISION (G2-R)",
         credits=["G15"], credits_with=[], breaks=[], leaf_breaks=[], key_conflicts=0,
         inherited_conflicts=1,
         buys_note="G15 -> PASSES on a LAW_FIRST_EXCLUDED label; G2 leaves the tally as RETIRED, "
                   "which is never a pass",
         falsifier="a SCREENED_EXCLUDED or BOTH_EXCLUDED label fails G15 and leaves G2 FAILS; an "
                   "UNDECIDED label withholds the verdict (registered DR4: 2.19 / 2.75 sigma from "
                   "Newton, 0.38 / 0.60 sigma from the anchor)",
         falsifiability=1,
         cite="QW5_G2_PATH 617d9d6c70; closure_2026_12_08/PRX1_open_row_preregistration/"
              "PREREG_OPEN_ROWS.md section 3",
         record_file="qwen_4_push/AGENTS_2026_12_12/QW5_G2_PATH/REPORT.md",
         doors=[]),
    dict(id="I4", name="D16_SHAPE", in_roster=True, postulates=1, decisions=0, data=1,
         status="POSTULATED x1 (the round-shape equation) + DATA (D16)",
         credits=["G16"], credits_with=[], breaks=["G12"], leaf_breaks=["G10a"], key_conflicts=0,
         inherited_conflicts=0,
         buys_note="G16 -> PASSES conditional on a blind pass under G16-P; the exact-field reading "
                   "alone FAILS (2.0 errors can / 3.9 alt)",
         falsifier="D16 excludes all three readings at d >= 3 or p < 0.0027",
         falsifiability=1,
         cite="QW5_GATE_PATHS 800891f37d path P8; closure_2026_12_07/PSR1_"
              "pulsar_line_of_sight_accelerations/RESULT.md",
         record_file="qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/REPORT.md",
         doors=[]),
    dict(id="I5", name="CLUSTER_U", in_roster=True, postulates=1, decisions=0, data=0,
         status="DERIVED-SLICE (FXG13 A3) + POSTULATED x1 (the dynamical realization at f = 1)",
         credits=["G13a"], credits_with=[], breaks=[], leaf_breaks=[], key_conflicts=4,
         inherited_conflicts=0,
         buys_note="G13a -> PASSES: ZN4 +4.408 / +4.074 (can), +4.407 / +4.070 (alt) -> +0.551 / "
                   "+0.328 and -0.299 / -0.447, all four cells inside |Z| <= 2; G11a improves to "
                   "192.63 / 170.86 but still FAILS",
         falsifier="A5 finds no dynamical realization of the inward transfer in 144 runs; the four "
                   "cluster keys already fire (G-MID-b +2.64 / +2.72, G-OUT-all -2.04 / -2.08, "
                   "X-COP mean +0.192 rms 0.209 vs |mean| <= 0.05, G-MID-T1 -2.22 alt)",
         falsifiability=2,
         cite="QW5_GATE_PATHS 800891f37d path P7; FXG13 A3; FDP1",
         record_file="qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/REPORT.md",
         doors=[]),
    dict(id="I6", name="TWO_LENGTH", in_roster=True, postulates=2, decisions=0, data=0,
         status="POSTULATED x2 (a second length and the switch shape/width)",
         credits=["G2"], credits_with=[], breaks=["G1", "G3", "G5", "G9"],
         leaf_breaks=[], key_conflicts=1, inherited_conflicts=0,
         buys_note="G2 -> PASSES only if a G8-healthy shape at r_e lands S4 in band on both "
                   "footings and the long length reaches the G6 floor; no such shape exists",
         falsifier="class C_M is PROVED impossible on the canonical S4 leg (bare 1.147 vs the "
                   "floor 1.1614, gap 0.0144); 12 FXG2 members fail G2 and break G8; MUT1 survives "
                   "only at a fitted 0.05832 pc length (0/100 robust); every graded r_e shape reads "
                   "S4 1.1969-1.2694 vs the top 1.1814 and breaks G8 12/12; ASG1's 65,610 "
                   "two-length steps never pass both; the only common binary length 6.978 kAU is "
                   "at the edge on both footings",
         falsifiability=2,
         cite="QW5_TWO_LENGTH 6fd13ac270; QW5_G2_PATH 617d9d6c70",
         record_file="qwen_4_push/AGENTS_2026_12_12/QW5_TWO_LENGTH/REPORT.md",
         doors=[]),
    dict(id="I7", name="Q2NEG", in_roster=True, postulates=1, decisions=0, data=0,
         status="POSTULATED x1 (a record-supplied central charge profile below 0.12 x_ta)",
         credits=[], credits_with=[], breaks=[], leaf_breaks=[], key_conflicts=0,
         inherited_conflicts=0,
         buys_note="no row: f_DM(<R_E) 1.10% -> 1.32% (can Chabrier), 45.9x short of the 60.5% "
                   "datum; 0.373% of the gap closed",
         falsifier="the SLACS 60.5% Chabrier datum; the f = 1 ceiling 41.89% (1.444x short) and "
                   "the aperture bound 50.31% for one shared profile",
         falsifiability=2,
         cite="QW5_Q2NEG 2b36579c6f; QW5_LENS_Q2 254b868860",
         record_file="qwen_4_push/AGENTS_2026_12_12/QW5_LENS_Q2/REPORT.md",
         doors=[]),
    dict(id="I8", name="SYMMETRISER", in_roster=True, postulates=1, decisions=0, data=0,
         status="POSTULATED x1 (the boundary form) or a derivation",
         credits=[], credits_with=[], breaks=[], leaf_breaks=[], key_conflicts=0,
         inherited_conflicts=0,
         buys_note="no row: derivation status only (the carrier goes DERIVED-SLICE -> DERIVED)",
         falsifier="det B = 0 at a physical (s, eta); the kinetic diagonal (-1, 0, 0, -1/8) at S* "
                   "has a 2-D kernel for every state and every e; three admissible families fail J "
                   "(F1 rank 2<=2<4, F2 rank 4<5, F3 |Delta| = 0); the thinnest certified margin is "
                   "2.189e-05",
         falsifiability=1,
         cite="QW5_J_DERIVE 47ce91afc4; QW5_CARRIER_STATIONARY 29de2a82b8",
         record_file="qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/REPORT.md",
         doors=[]),
    dict(id="I10", name="G0B_READ", in_roster=True, postulates=0, decisions=1, data=0,
         status="OWNER-DECISION (G0b's target: D_3 >= 1 -> deliver Q_req = C_law - 5.41 M_b)",
         credits=[], credits_with=[], breaks=[], leaf_breaks=[], key_conflicts=0,
         inherited_conflicts=0,
         buys_note="enables I1's G0b credit; D_3 >= 1 is conservation-impossible (needs "
                   "8.9683 M_b > the whole 5.41 M_b share by 1.6577x / 1.8299x)",
         falsifier="the owner declines the re-read and D_3 >= 1 stands: A5 = 5.41/8.9683 = "
                   "0.603236 (can) / 0.546476 (alt)",
         falsifiability=2,
         cite="QW5_ACTION_TERM a889e7715b; QW5_FORMATION_NORM; QW5_G0B_POST 1e7deab602 P5 "
              "charitable clause",
         record_file="qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/REPORT.md",
         doors=[]),
    dict(id="I9", name="CENTRAL_OUT", in_roster=False, postulates=0, decisions=0, data=0,
         status="ABSENT (not a binary; no mechanism exists outside the positive-cusp carrier class)",
         credits=[], credits_with=[], breaks=[], leaf_breaks=[], key_conflicts=0,
         inherited_conflicts=0,
         buys_note="no row: every candidate is a ruled-out door or a proved no-go",
         falsifier="the aperture bound: one shared nonnegative profile puts Chabrier <= 81/161 = "
                   "50.31% when Salpeter <= 36%, against the 60.5% datum (1.203x short); the "
                   "positive-cusp carrier gives 1.10-1.39% (55.0x / 53.1x / 45.9x / 43.5x); the "
                   "f = 1 ceiling is 41.89% (1.444x short); R5's slip can only remove lensing mass "
                   "(max S'/S'_req 0.1834)",
         falsifiability=2,
         cite="QW5_MEMBER_VS_LENS fdebbb9ebe; QW5_LENS_Q2 254b868860; QW5_R5_SLIP 5ca2c7be3b; "
              "QW5_CARRIER_NONHELD 68a731632c; QW5_CARRIER_DYN 9a2f96ec72",
         record_file="qwen_4_push/AGENTS_2026_12_12/QW5_MEMBER_VS_LENS/REPORT.md",
         doors=["second scalar", "new W", "gated cold component", "aether vector",
                "velocity-keyed stiffness", "mean-field Door B", "ARGON kappa-modulus",
                "form-B substance (GAS1, ELA1)", "class F repair (HCK1 A5)", "form-B-G screen"]),
]

ROSTER = [it["id"] for it in ITEMS if it["in_roster"]]
ITEM_BY_ID = {it["id"]: it for it in ITEMS}
ABSENT = [it for it in ITEMS if not it["in_roster"]]


def item_credits(iid, subset):
    """The seventeen-row rows item iid moves to PASSES inside `subset`."""
    it = ITEM_BY_ID[iid]
    out = []
    for r in it["credits"]:
        if it["credits_with"] and not all(w in subset for w in it["credits_with"]):
            continue
        # a credited sub-row maps to its tally row
        out.append({"G0b": "G0", "G11a": "G11", "G13a": "G13", "G16": "G16", "G15": "G15",
                    "G2": "G2"}[r])
    return out


def tally(subset, generous=True):
    """The 17-row tally of a subset, per FROZEN_CRITERIA §4, convention A."""
    credited, broken, leaf_broken, key_conf = [], [], [], 0
    postulates = decisions = data = 0
    for iid in sorted(subset):
        it = ITEM_BY_ID[iid]
        postulates += it["postulates"]
        decisions += it["decisions"]
        data += it["data"]
        if it["id"] == "I2" and not generous:
            pass  # I2-strict: no credit (a post-hoc fit moves no row)
        else:
            for r in item_credits(iid, subset):
                if r not in credited:
                    credited.append(r)
        for r in it["breaks"]:
            if r not in broken:
                broken.append(r)
        for r in it["leaf_breaks"]:
            leaf_broken.append(r)
        key_conf += it["key_conflicts"] + it["inherited_conflicts"]

    # a break that the same subset also credits is not a violation
    violations = [r for r in broken if r not in credited]
    # convention A cells
    g2_credited = "G2" in credited
    g2_retired = ("I3" in subset) and not g2_credited
    fails = 1  # G10 (G10c) is credited by no roster item
    if not g2_credited and not g2_retired:
        fails += 1
    if "G11" not in credited:
        fails += 1
    if "G13" not in credited:
        fails += 1
    fails += len(violations)
    passes = 10 + len([r for r in credited if r in ROW_IDS]) - len(violations)
    nd = 2 - len([r for r in credited if r in ("G15", "G16")])
    no_go = 0 if "G0" in credited else 1
    retired = 1 if g2_retired else 0
    return dict(passes=passes, fails=fails, not_decided=nd, no_go=no_go, retired=retired,
                total=passes + fails + nd + no_go + retired,
                credited=credited, broken=broken, violations=violations,
                leaf_broken=leaf_broken, postulates=postulates, decisions=decisions, data=data,
                conflicts=len(violations) + len(leaf_broken) + key_conf,
                key_conflicts=key_conf,
                admissible=(len(violations) == 0))


def tally_b(subset, generous=True):
    """Convention B (the stated parent rule): a parent passes only if every sub-row passes.
    G10b, G10d, G11b, G13b-G13d are NOT DECIDED, so G10, G11, G13 can at best read NOT DECIDED."""
    a = tally(subset, generous=generous)
    if not generous and "I2" in subset:
        a = tally(subset, generous=False)
    credited = a["credited"]
    # in B, a credited parent becomes NOT DECIDED instead of PASSES
    nd_extra = [r for r in credited if r in ("G10", "G11", "G13")]
    passes_b = a["passes"] - len(nd_extra)
    nd_b = a["not_decided"] + len(nd_extra)
    return dict(passes=passes_b, fails=a["fails"], not_decided=nd_b, no_go=a["no_go"],
                retired=a["retired"],
                total=passes_b + a["fails"] + nd_b + a["no_go"] + a["retired"])


def bits_of(subset):
    return "".join("1" if i in subset else "0" for i in ROSTER)


def id_of(subset):
    return bits_of(subset)


def all_subsets():
    n = len(ROSTER)
    out = []
    for k in range(2 ** n):
        s = {ROSTER[j] for j in range(n) if (k >> (n - 1 - j)) & 1}
        out.append(s)
    return out


def sequential_summary(seq):
    """Distinct tally cells in a sequence of combination dicts, with counts."""
    from collections import Counter
    c = Counter((x["passes"], x["fails"], x["not_decided"], x["no_go"], x["retired"])
                for x in seq)
    return [{"passes": k[0], "fails": k[1], "not_decided": k[2], "no_go": k[3],
             "retired": k[4], "combinations": v}
            for k, v in sorted(c.items(), key=lambda kv: (-kv[0][0], kv[0][1], kv[0][2]))]


# ---------------------------------------------------------------------------------------------
# the numeric registry: every figure the dossier uses, with its source and its footing tag.
# value_can / value_alt are the two footings; footing == "both-independent" means the quantity is
# the record's footing-independent number and the two cells are equal by statement, not by pooling.
# ---------------------------------------------------------------------------------------------
NUMBERS: list[dict] = [
    dict(id="N01", name="C_law/M_b at R3", value_can=8.9683, value_alt=9.8998, footing="pair",
         source="QW5_G11A_WITNESS dcc4d55139 section 4 (device R3 = 86.53 kpc)",
         hypothesis="the record's law halo at the device's third caustic; M_b = 5.6234132519e10 Msun"),
    dict(id="N02", name="share X = 5.41 (FITTED)", value_can=5.41, value_alt=5.41,
         footing="both-independent", source="astra_63_push/README.md 736004a2ef line 9",
         hypothesis="rule 6's cosmic share; fitted to the CMB, never derived"),
    dict(id="N03", name="A5 = 5.41/(C_law/M_b)", value_can=0.603236, value_alt=0.546476,
         footing="pair", source="QW5_FORMATION_NORM; recomputed here as N02/N01",
         hypothesis="conservation ceiling on G0b's frozen target D_3 >= 1"),
    dict(id="N04", name="C_law(R3)/share", value_can=1.657727, value_alt=1.829907, footing="pair",
         source="recomputed here as N01/N02", hypothesis="the factor by which the whole share is short"),
    dict(id="N05", name="D_3 frozen target", value_can=1.0, value_alt=1.0, footing="both-independent",
         source="QW5_GATE_PATHS 800891f37d row G0b", hypothesis="delivered charge >= 5.41 M_b inside R3"),
    dict(id="N06", name="D_3 measured (device)", value_can=0.085700, value_alt=0.077700, footing="pair",
         source="QW5_G0B_FLUX; QW5_G0B_POST 1e7deab602", hypothesis="2400-shell device at the inherited fold surface"),
    dict(id="N07", name="D_3 charitable target Q_req", value_can=0.396764, value_alt=0.453524,
         footing="pair", source="QW5_ACTION_TERM a889e7715b F1", hypothesis="Q_req = C_law - 5.41 M_b"),
    dict(id="N08", name="Q_req [M_b]", value_can=3.558300, value_alt=4.489800, footing="pair",
         source="QW5_ACTION_TERM a889e7715b section 5", hypothesis="M_b = 5.6234132519e10 Msun"),
    dict(id="N09", name="Q_req [Msun]", value_can=2.000979e11, value_alt=2.524800e11, footing="pair",
         source="QW5_ACTION_TERM a889e7715b section 5", hypothesis="N08 x M_b"),
    dict(id="N10", name="device delivery at R3 [M_b]", value_can=0.768580, value_alt=0.769210,
         footing="pair", source="QW5_ACTION_TERM a889e7715b section 5", hypothesis="conserved-charge class"),
    dict(id="N11", name="device delivery / Q_req", value_can=0.216037, value_alt=0.171337,
         footing="pair", source="recomputed here as N10/N08", hypothesis="-"),
    dict(id="N12", name="shortfall factor to Q_req", value_can=4.6297, value_alt=5.8369, footing="pair",
         source="QW5_ACTION_TERM a889e7715b section 5", hypothesis="Q_req / device delivery"),
    dict(id="N13", name="Delta p on G8 (I1 cost)", value_can=0.039805, value_alt=0.041560,
         footing="pair", source="QW5_ACTION_TERM a889e7715b section 6.4", hypothesis="Q_req/x_R3^2 at fixed carrier"),
    dict(id="N14", name="1/Delta p (inside |p| < 1)", value_can=25.12, value_alt=24.06, footing="pair",
         source="recomputed here as 1/N13", hypothesis="-"),
    dict(id="N15", name="released energy [J]", value_can=9.1373e51, value_alt=1.2727e52, footing="pair",
         source="QW5_ACTION_TERM a889e7715b section 6.5", hypothesis="0.3633 / 0.4153 GM^2/R3; no outlet"),
    dict(id="N16", name="universal recipient F", value_can=0.5617840865190561,
         value_alt=0.5617840865190561, footing="both-independent",
         source="QW5_DONOR 3690afacd7 section 2 (population.py unchanged at z = 0.3)",
         hypothesis="every region above the minimum mass 10.223445774"),
    dict(id="N17", name="universal supply A = 1 - F", value_can=0.4382159134809439,
         value_alt=0.4382159134809439, footing="both-independent",
         source="QW5_DONOR 3690afacd7 section 4", hypothesis="-"),
    dict(id="N18", name="universal ceiling A/F", value_can=0.7800433013263706,
         value_alt=0.7800433013263706, footing="both-independent",
         source="QW5_DONOR 3690afacd7 section 4", hypothesis="proved unliftable by any donor for the universal set"),
    dict(id="N19", name="W1 four-bin fraction S", value_can=0.2483780872238889,
         value_alt=0.2483780872238889, footing="both-independent",
         source="QW5_DONOR 3690afacd7 section 2", hypothesis="the table's own recipient set"),
    dict(id="N20", name="table ceiling (1-F)/S", value_can=1.6115852635194199,
         value_alt=1.6115852635194199, footing="both-independent",
         source="QW5_DONOR 3690afacd7 section 4; Supply.lean clause S m <= 1 - F",
         hypothesis="m <= 1.6115852635 for the four-bin recipients"),
    dict(id="N21", name="m_min on the fixed shape", value_can=0.836789, value_alt=0.787286,
         footing="pair", source="astra_63_push/LENSING.md f700a12b4a section 3; QW5_G11A_WITNESS CAB",
         hypothesis="chi2_48(0.99) = 73.68263852 line; lane reproduces 0.836799 / 0.787294"),
    dict(id="N22", name="m_min over the universal ceiling", value_can=1.0728, value_alt=1.0093,
         footing="pair", source="QW5_G11A_WITNESS dcc4d55139 K1", hypothesis="N21/N18"),
    dict(id="N23", name="table headroom over m_min", value_can=1.926, value_alt=2.047, footing="pair",
         source="QW5_DONOR 3690afacd7 section 4", hypothesis="N20/N21"),
    dict(id="N24", name="table demand at m = 0.90", value_can=0.214632096, value_alt=0.214632096,
         footing="both-independent", source="QW5_DONOR 3690afacd7 section 5",
         hypothesis="0.90 x d_tab, d_tab = 0.2384801068143911"),
    dict(id="N25", name="universal demand at m = 0.90", value_can=0.505605678, value_alt=0.505605678,
         footing="both-independent", source="QW5_DONOR 3690afacd7 section 5",
         hypothesis="0.90 F, 1.1538x over A"),
    dict(id="N26", name="d_req low-mass field (D1)", value_can=0.5957795496, value_alt=0.5957795496,
         footing="both-independent", source="QW5_DONOR 3690afacd7 section 3",
         hypothesis="d_tab / 0.4002824651511605; final density 0.4042204504"),
    dict(id="N27", name="d_req union outside (D3)", value_can=0.3172873259, value_alt=0.3172873259,
         footing="both-independent", source="QW5_DONOR 3690afacd7 section 3",
         hypothesis="d_tab / 0.7516219127761110; final density 0.6827126741"),
    dict(id="N28", name="G11a measured offset [dex]", value_can=0.142, value_alt=0.139, footing="pair",
         source="QW5_GATE_PATHS 800891f37d row G11a", hypothesis="+6.2 sigma / +6.0 sigma; 2 sigma line"),
    dict(id="N29", name="offset required at 2 sigma [dex]", value_can=0.0458, value_alt=0.0463,
         footing="pair", source="QW5_GATE_PATHS 800891f37d section 4.2", hypothesis="sigma per dex 0.0229"),
    dict(id="N30", name="SLACS f_DM(<R_E) median [%]", value_can=60.5, value_alt=60.5,
         footing="both-independent", source="QW5_MEMBER_VS_LENS fdebbb9ebe (Auger+2009, Chabrier)",
         hypothesis="70 lenses, sha256 checked"),
    dict(id="N31", name="SLACS Salpeter median [%]", value_can=31.0, value_alt=31.0,
         footing="both-independent", source="QW5_MEMBER_VS_LENS fdebbb9ebe", hypothesis="-"),
    dict(id="N32", name="carrier member f_DM(<R_E) [%]", value_can=1.10, value_alt=1.14, footing="pair",
         source="QW5_MEMBER_VS_LENS fdebbb9ebe (q2 = 0 member)", hypothesis="Chabrier"),
    dict(id="N33", name="carrier shortfall", value_can=55.0, value_alt=53.1, footing="pair",
         source="QW5_MEMBER_VS_LENS fdebbb9ebe", hypothesis="N30/N32"),
    dict(id="N34", name="q2 = -0.02 member f_DM(<R_E) [%]", value_can=1.32, value_alt=1.39,
         footing="pair", source="QW5_LENS_Q2 254b868860 section 3 (Chabrier)", hypothesis="F2K34 witness"),
    dict(id="N35", name="q2 < 0 shortfall", value_can=45.9, value_alt=43.5, footing="pair",
         source="QW5_LENS_Q2 254b868860 section 4", hypothesis="N30/N34"),
    dict(id="N36", name="q2 < 0 lift [points]", value_can=0.2218, value_alt=0.2468, footing="pair",
         source="QW5_LENS_Q2 254b868860 section 4", hypothesis="canonical c / alt c, Chabrier"),
    dict(id="N37", name="gap closed by q2 < 0 [%]", value_can=0.373, value_alt=0.416, footing="pair",
         source="QW5_LENS_Q2 254b868860 section 4", hypothesis="of the 59.4-point Chabrier gap"),
    dict(id="N38", name="f = 1 central-redistribution ceiling [%]", value_can=41.89, value_alt=42.27,
         footing="pair", source="QW5_INNER_MATCH 183b5fcafa; QW5_GATE_PATHS section 7.1",
         hypothesis="the whole 5.41 share inside L; Chabrier"),
    dict(id="N39", name="f = 1 shortfall", value_can=1.444, value_alt=1.431, footing="pair",
         source="QW5_GATE_PATHS 800891f37d section 7.1", hypothesis="N30/N38"),
    dict(id="N40", name="aperture bound for one shared profile [%]", value_can=50.31, value_alt=50.31,
         footing="both-independent", source="QW5_GATE_PATHS 800891f37d section 7.1",
         hypothesis="81/161 when Salpeter <= 36%"),
    dict(id="N41", name="HCR1 joint G10c offset [dex]", value_can=-0.422, value_alt=-0.459,
         footing="pair", source="QW5_GATE_PATHS 800891f37d row G10c", hypothesis="line -0.10 dex"),
    dict(id="N42", name="G10c LSB shortfall [dex]", value_can=0.322, value_alt=0.359, footing="pair",
         source="QW5_GATE_PATHS 800891f37d row G10c", hypothesis="|N41| - 0.10"),
    dict(id="N43", name="G2 gamma_v - 1", value_can=8.1e-6, value_alt=8.1e-6, footing="pair",
         source="QW5_GATE_PATHS 800891f37d row G2", hypothesis="Newtonian at 20 kAU; the record prints the same 8.1e-6 on both footings"),
    dict(id="N44", name="G2 band floor", value_can=0.1614, value_alt=0.1917, footing="pair",
         source="closure_2026_12_08/FRZ1_record_freeze/FREEZE.md row G2", hypothesis="band 1.1614-1.1814 / 1.1917-1.2267"),
    dict(id="N45", name="G2 shortfall factor", value_can=19926.0, value_alt=23667.0, footing="pair",
         source="QW5_GATE_PATHS 800891f37d section 4.2", hypothesis="N44/N43"),
    dict(id="N46", name="class C_M bare law (canonical S4)", value_can=1.147, value_alt=1.207,
         footing="pair", source="QW5_G2_PATH 617d9d6c70 section 4.2", hypothesis="S4 = CW1's four PQ populations"),
    dict(id="N47", name="class C_M gap to the floor", value_can=0.0144, value_alt=-0.0153, footing="pair",
         source="QW5_G2_PATH 617d9d6c70 section 4.2", hypothesis="canonical: empty intersection; alt: bins chi2 84.5 fails"),
    dict(id="N48", name="two-scale span required", value_can=640.8457, value_alt=675.4300, footing="pair",
         source="QW5_TWO_LENGTH 6fd13ac270 section 2", hypothesis="21.68 / 0.033830299 pc; 22.85 / 0.033830299 pc"),
    dict(id="N49", name="graded r_e S4 range", value_can=1.1969, value_alt=1.2606, footing="pair",
         source="QW5_TWO_LENGTH 6fd13ac270 section 4 (upper end 1.2694 / 1.3362)",
         hypothesis="all twelve break G8"),
    dict(id="N50", name="G13a ZN4", value_can=4.408, value_alt=4.407, footing="pair",
         source="QW5_GATE_PATHS 800891f37d row G13a", hypothesis="line |Z| <= 2; h cells 0.672 / 0.686"),
    dict(id="N51", name="G13a with the U-shape", value_can=0.551, value_alt=-0.299, footing="pair",
         source="QW5_GATE_PATHS 800891f37d path P7", hypothesis="A3 U-shape, f = 1; second h cell 0.328 / -0.447"),
    dict(id="N52", name="G15 gamma-hat", value_can=1.1375, value_alt=1.1575, footing="pair",
         source="QW5_G2_PATH 617d9d6c70 section 2.3", hypothesis="+2.19 / +2.75 sigma from Newton; anchor -2.19"),
    dict(id="N53", name="G16 exact-field errors from K_z", value_can=2.0, value_alt=3.9, footing="pair",
         source="QW5_GATE_PATHS 800891f37d row G16", hypothesis="pulsars 1.9-4.8 sigma"),
    dict(id="N54", name="R5 slip maximum ratio S'/S'_req", value_can=0.1834, value_alt=0.1834,
         footing="both-independent", source="QW5_R5_SLIP 5ca2c7be3b", hypothesis="the slip sector can only remove lensing mass"),
]


# an item is WITNESSED only if the object that delivers its credited row is constructed on record
# (no postulate, no post-hoc fit, no missing datum). Nothing on the roster is: each credited row is
# bought with a postulate, an owner reading, a datum that does not exist, or a fit.
for _it in ITEMS:
    _it.setdefault("witnessed", False)
