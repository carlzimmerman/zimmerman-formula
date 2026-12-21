#!/usr/bin/env python3
"""RHOC2 lane G2 (wide binaries in Arm A's band): check script.

Reads only committed files of the record (no download, no catalogue, no pipeline re-fit). Per footing, never pooled:
  P  pins: every quoted frozen line / record number is found verbatim at its file:line;
  N  numbers: QW11's pre-registered-sigma z_L, z_U, z_N and the filed-ladder z_N reproduced from the filed DR4 cell
     (outcome_map_dr4.json) and the release-day fit lines; the filed label reproduced with the record's own scorer
     (dr4_outcome_map.label, imported read-only, no bytecode written);
  W  words under every admissible reading (ARA3 model-side line; PRX1 adopted table with Carl's 2026-12-09b G2-R;
     the DR4 pre-registration's supports rule as QW11 composed it; QW13's unadopted DR5 table, which BLOCKS DR4);
  D  distance to a pass on each leg (band membership, z_N > 3), per footing, under both error models;
  S  DR4 subsamples in hand (the registered strictness-ladder rungs): information only, never a decision sample;
  M  planted mutations: data moved past each line by the margin plus 10 %, the model number moved into the band,
     and a PASS cell planted in the table; each flip (or non-flip) is printed and checked.

Run:   nice -n 10 python3 -B g2_check.py            > g2_check.out          (must exit 0)
       G2_MUTATE=1 nice -n 10 python3 -B g2_check.py > g2_check_MUTATE.out  (must exit non-zero)
G2_MUTATE=1 plants (i) the alt gamma_hat moved past both legs by margin + 10 % before the reproduction checks and
(ii) a PASS cell (SCREENED_EXCLUDED and in band -> PASSES) inside the adopted G2 table; both must be caught.

Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MUTATE = os.environ.get("G2_MUTATE", "").strip() == "1"
FOOT = ("canonical", "alt")

FAILS = []
NCHECK = [0]


def check(name, ok, detail=""):
    NCHECK[0] += 1
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f"  -- {detail}" if detail else ""))
    if not ok:
        FAILS.append(name)


def rp(rel):
    return os.path.join(ROOT, rel)


def line_of(rel, n):
    with open(rp(rel), encoding="utf-8") as f:
        lines = f.read().split("\n")
    return lines[n - 1] if 0 < n <= len(lines) else ""


# ---------------------------------------------------------------- frozen constants (each pinned in P below)
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}   # Amendment 11(a), PREREGISTRATION_DR4.md:1094
SIGMA_SYS_PRE = 0.020                                             # PREREGISTRATION_DR4.md:617-622
NEWTON = 1.000
K = 3.0

Q11 = "qwen_4_push/AGENTS_2026_12_12/QW11_G2_BAND_DECIDES"
Q13 = "qwen_4_push/AGENTS_2026_12_12/QW13_DR5_PREREG"
PRX = "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md"
PRE = "prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md"
REL = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"
FC = "qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md"

PINS = [
    # the row's lines
    ("closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md", 40,
     "| G2 | b' wide binaries | gamma_v through the frozen estimator"),
    ("closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md", 40,
     "inside Arm A's registered band (1.1614-1.1814 canonical, 1.1917-1.2267 alt)"),
    ("closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md", 59,
     "- Form B / v3s passes G1 and fails G2, reading Newtonian."),
    (PRX, 132, "Form B is Newtonian at binaries: gamma_v - 1 = 8.1e-6 at 20 kAU (CQ2 95303af61c)"),
    (PRX, 140, "G2's own line is unchanged: gamma in Arm A's band. G2 is read from D15's label of section 2."),
    (PRX, 146, "| LAW_FIRST_EXCLUDED (Newton side) | **CARL'S DECISION between two options fixed here:**"),
    (PRX, 147, "| SCREENED_EXCLUDED or BOTH_EXCLUDED (law's size) | **FAILS** (unchanged) | SHARED FAIL |"),
    (PRX, 148, "| no label, or no D15 (today) | FAILS | SHARED FAIL | |"),
    (PRX, 314, "| G2 LAW_FIRST | CARL'S DECISION (G2-K FAILS or G2-R RETIRED) |"),
    (PRX, 315, "| G2 SCREENED / BOTH / no label / today | FAILS | SHARED FAIL |"),
    (PRX, 98, "Any further sample built"),
    (PRX, 99, "from DR4 data in hand is post hoc (DR4's gamma-hat is known) and reads as information only."),
    (PRX, 9, "statistic below is computed and read per footing, and a row whose footings read different words prints both."),
    (PRX, 344, "2. G2 if D15 lands on the Newton side: keep G2 as written (FAILS) or retire it as data-contradicted."),
    ("closure_2026_12_08/CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md", 11,
     "1. **Adopt:** yes. Every open row is read by PRX1's lines and outcome tables when its deciding data land."),
    ("closure_2026_12_08/CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md", 12,
     "2. **G2 if D15 lands on the Newton side:** G2-R. G2 is retired as data-contradicted"),
    ("closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md", 38,
     "| G2 | wide binaries in Arm A's band | **FAILS / FAILS** | gamma_v - 1 = 8.1e-6 at 20 kAU: Newtonian on both footings |"),
    ("closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md", 38,
     "a screen that is healthy and meets every line, adopted by Carl in place of form B's, then G2 graded on it; none on record"),
    ("prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-15_DR4_FORM_B_READING.md", 34,
     "- **Form B's headline score on Gaia DR4 wide binaries is the 11-05 reading.**"),
    ("cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md", 19, "| γ_r − 1, canonical |"),
    ("cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md", 19, "| 1.985e-05 | 4.450e-05 |"),
    ("cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md", 21, "| 1.789e-05 | 4.013e-05 |"),
    # the DR4 pre-registration (a553a4a663, 2026-10-15)
    (PRE, 149, "canonical decides, alt is always reported."),
    (PRE, 615, "(canonical footing decides; alt footing reported). Frozen total error:"),
    (PRE, 617, "- **sigma_sys = 0.02** (frozen allowance)"),
    (PRE, 622, "- **sigma_tot = sqrt(sigma_fit^2 + 0.02^2)**."),
    (PRE, 624, "Verdict rule (frozen): z_H = (gamma_hat − gamma_H)/sigma_tot for each"),
    (PRE, 627, "|z_H| > 3; \"**supports H over H'**\" requires BOTH |z_H| < 2 AND |z_H'| > 3."),
    (PRE, 563, "**Frozen strictness ladder** (each run alongside the primary, never substituted"),
    (PRE, 564, "for it): RUWE 1.4 → 1.2; R_chance 0.01 → 0.001; separation 2–30 → 3–20 kAU;"),
    (PRE, 608, "differ from this model, the pipeline uses the PUBLISHED DR4 errors and the"),
    (PRE, 649, "Stability requirements for any non-Newtonian verdict (frozen): every"),
    (PRE, 959, "> ALL FOUR band anchors, never a single verdict word."),
    (PRE, 1094, "> length: canonical **1.1614–1.1814**, alt **1.1917–1.2267**; no-verdict edge 1.23; Newton 1.000;"),
    (PRE, 1139, "\"Falsified\" = > 3σ_tot on the wrong side of the arm's edge."),
    (PRE, 1606, "The pipeline's orbit-aware bound (`dmu < orb + 2·sdmu`) runs alongside as a **reported variant**, never substituted"),
    # QW11 (data-decision state) and QW13 (unadopted DR5 table)
    (f"{Q11}/FROZEN_CRITERIA.md", 245, "- **`PASS`** iff **both**: `L <= gamma_hat <= U` **and** `z_N > 3`."),
    (f"{Q11}/FROZEN_CRITERIA.md", 274, "2. **`QW8_BAND_TOP`'s `BAND-IN` grade and the retired D3 \"model-side PASS\" wording**"),
    (f"{Q11}/REPORT.md", 36, "| `sigma_tot` (pre-reg `sigma_sys = 0.020`) | `0.051538820` | `0.052646842` |"),
    (f"{Q11}/REPORT.md", 37, "| `z_L = (gamma_hat - L)/sigma_tot` | `-0.463728` | `-0.649612` |"),
    (f"{Q11}/REPORT.md", 38, "| `z_U = (gamma_hat - U)/sigma_tot` | `-0.851785` | `-1.314419` |"),
    (f"{Q11}/REPORT.md", 39, "| **`z_N = (gamma_hat - 1)/sigma_tot`** | **`+2.667892`** | **`+2.991632`** |"),
    (f"{Q11}/REPORT.md", 42, "| `z_N` at the filed ladder | `+2.185622` | `+2.753560` |"),
    (f"{Q11}/DEPARTURES.md", 58, "## D7 — the alt footing's primary `z_N` is 2.991632, 0.0084 short of the 3σ line"),
    (f"{Q13}/FROZEN_CRITERIA.md", 166, "It registers **G2-K** before DR5: a Newton-side D15 label"),
    (f"{Q13}/FROZEN_CRITERIA.md", 322, "- **`PASS`** iff `L = SCREENED_EXCLUDED` **and** `IN`."),
    (f"{Q13}/FROZEN_CRITERIA.md", 358, "1. **No joint PASS.** A G2 `PASS` requires `IN` and `SCREENED_EXCLUDED`; a G15 `PASS` requires"),
    (f"{Q13}/FROZEN_CRITERIA.md", 483, "2. **No post-hoc model-side `PASS` for G2 or G15.**"),
    (f"{Q13}/FROZEN_CRITERIA.md", 513, "11. **No sample built from DR4 data in hand.**"),
    (f"{Q13}/FROZEN_CRITERIA.md", 536, "5. **The sample is not D15:** it is a Gaia release at or before DR4, a RUWE subset, a shell not in the"),
    (f"{Q13}/DECISION_TABLE.md", 17, "| 6 | `SCREENED_EXCLUDED` | `IN` (`A <= gamma_hat <= U`) | **`PASS`** | PASSES | **`FAIL`** | FAILS |"),
    ("deepseek_push/AGENTS_2026_12_19_OWNER_PACK/OWNER_DECISION_PACK.md", 350,
     "needs `gamma_hat >= 1.188734 / 1.171597`, and `1.188734 > U = 1.1814`"),
    (FC, 1399, "G2: no PASS cell in the adopted table (QW13 cell undated; adopting it is"),
    (FC, 1053, "page dates DR5 (the full 10.5-year baseline) **not before the end of 2030**."),
    (FC, 908, "| G2 | **FAILS (standing) / WAITS (DR5)** |"),
    (FC, 39, "- **G2 — no PASS without an unconstructed G8-healthy shape**"),
    ("closure_2026_12_20/DR4_OVERLOOKED_REVIEW_2026-12-20.md", 49,
     "band, so the model-side line is met (QW13 §10 forbids substituting BAND-IN into the word —"),
    ("closure_2026_12_20/DR4_OVERLOOKED_REVIEW_2026-12-20.md", 50,
     "the standing word stays FAILS because the frozen completion's screen predicts Newton)."),
    # the filed DR4 fit lines
    (f"{REL}/pipeline_dr4.log", 126, "catalog [a0 canonical]             gamma_inf = 1.1375 +- 0.0475"),
    (f"{REL}/pipeline_dr4.log", 155, "catalog [a0 alt footing]           gamma_inf = 1.1575 +- 0.0487"),
]


def section_P():
    print("P  pins (exact excerpt at file:line)")
    bad = 0
    for rel, n, ex in PINS:
        ok = ex in line_of(rel, n)
        if not ok:
            bad += 1
            check(f"pin {rel}:{n}", False, f"excerpt not found: {ex[:80]}")
    check(f"all {len(PINS)} pins found verbatim at their lines", bad == 0, f"{len(PINS) - bad}/{len(PINS)}")


# ---------------------------------------------------------------- the record's scorer, imported read-only
def scorer():
    if os.environ.get("DP3_MUTATE"):
        raise SystemExit("DP3_MUTATE must not be set for this check")
    sys.path.insert(0, rp("dr4_push_2026_11_05/DP3_release_day"))
    import dr4_outcome_map as om  # noqa: E402  (sets dont_write_bytecode itself)
    sys.path.pop(0)
    return om


def load_cell():
    d = json.load(open(rp(f"{REL}/outcome_map_dr4.json")))
    cell = {}
    for f in FOOT:
        c = d["footings"][f]
        cell[f] = dict(g=c["gamma"], sfit=c["sigma_fit"], sys=dict(c["sigma_sys"]), sigma_b=c["sigma_b"],
                       zN_b=c["z_from_newton"], zA_b=c["z_below_anchor"], label=c["label"], anchor=c["anchor"])
    return cell


def qw11_word(g, s, L, U):
    """QW11 FROZEN_CRITERIA.md:245-253: PASS iff L <= g <= U and z_N > 3; FAIL iff z_L < -3 or z_U > 3; else WAITS."""
    zL, zU, zN = (g - L) / s, (g - U) / s, (g - NEWTON) / s
    inside = L <= g <= U
    if inside and zN > 3:
        w = "PASS"
    elif zL < -3 or zU > 3:
        w = "FAIL"
    else:
        w = "WAITS"
    return w, zL, zU, zN, inside


# adopted G2 table for form B: PRX1 3(c)/9 with Carl's 2026-12-09b item 2 (G2-R on a Newton-side D15)
def g2_adopted(label, d15=True, planted=False, inside=False):
    if not d15:
        return "FAILS"                                   # PREREG_OPEN_ROWS.md:148 (no D15, today)
    if label == "LAW_FIRST_EXCLUDED":
        return "RETIRED"                                 # :146 + CARLS_DECISION_2026-12-09b:12 (G2-R)
    if label in ("SCREENED_EXCLUDED", "BOTH_EXCLUDED"):
        if planted and label == "SCREENED_EXCLUDED" and inside:
            return "PASSES"                              # the planted cell (QW13 row 6), NOT in the adopted text
        return "FAILS"                                   # :147
    return "FAILS"                                       # :148 (no label)


def g15_adopted(label, d15=True):
    if not d15:
        return "CANNOT BE DECIDED"
    return {"LAW_FIRST_EXCLUDED": "PASSES", "SCREENED_EXCLUDED": "FAILS", "BOTH_EXCLUDED": "FAILS"}.get(
        label, "CANNOT BE DECIDED")                      # PREREG_OPEN_ROWS.md:121-125


def g2_qw13(label, inside):
    """QW13 FROZEN_CRITERIA.md:322-331 (unadopted; reads D15/DR5 only)."""
    if label in ("LAW_FIRST_EXCLUDED", "BOTH_EXCLUDED"):
        return "FAIL"
    if label == "SCREENED_EXCLUDED":
        return "PASS" if inside else "WAITS"
    return "WAITS"


LABELS = ("LAW_FIRST_EXCLUDED", "SCREENED_EXCLUDED", "BOTH_EXCLUDED", "UNDECIDED", "UNDECIDED_GATE",
          "UNDECIDED_ROBUSTNESS", "GUARD_ZONE", "SUB_NEWTON_NO_VERDICT")


def main():
    print("RHOC2 G2 check. Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
    print(f"mode: {'G2_MUTATE=1 (planted: alt gamma_hat past both legs; a PASS cell in the adopted table)' if MUTATE else 'normal'}")
    section_P()
    om = scorer()
    cell = load_cell()
    q11 = json.load(open(rp(f"{Q11}/QW11_G2_BAND_DECIDES_results.json")))["g2"]
    if MUTATE:
        L = BAND["alt"][0]
        cell["alt"]["g"] = cell["alt"]["g"] + 1.1 * (L - cell["alt"]["g"])
        print(f"  PLANTED: alt gamma_hat -> {cell['alt']['g']:.6f} (filed 1.1575 + 1.1 x 0.0342)")

    # ------------------------------------------------------------ N: reproduce the record's numbers
    print("\nN  numbers reproduced from the filed DR4 cell (outcome_map_dr4.json; pipeline_dr4.log:126,155)")
    rec = {}
    for f in FOOT:
        c = cell[f]
        L, U = BAND[f]
        s_tot = math.sqrt(c["sfit"] ** 2 + SIGMA_SYS_PRE ** 2)
        s_b = math.sqrt(c["sfit"] ** 2 + c["sys"]["b"] ** 2)
        w1, zL, zU, zN, ins = qw11_word(c["g"], s_tot, L, U)
        w2, zLb, zUb, zNb, _ = qw11_word(c["g"], s_b, L, U)
        lab = om.label(f, c["g"], c["sfit"], c["sys"])["label"]
        rec[f] = dict(g=c["g"], sfit=c["sfit"], s_tot=s_tot, s_b=s_b, zL=zL, zU=zU, zN=zN, zNb=zNb, inside=ins,
                      w_primary=w1, w_secondary=w2, label=lab)
        r = q11[f]
        print(f"  [{f}] gamma_hat {c['g']:.6f} sigma_fit {c['sfit']:.4f} | sigma_tot {s_tot:.9f} (QW11 {r['primary']['sigma']:.9f})"
              f" z_L {zL:+.6f} (QW11 {r['primary']['z_L']:+.6f}) z_U {zU:+.6f} (QW11 {r['primary']['z_U']:+.6f})"
              f" z_N {zN:+.6f} (QW11 {r['primary']['z_N']:+.6f})")
        print(f"  [{f}] filed ladder sigma_b {s_b:.9f} (json {c['sigma_b']:.9f}) z_N^b {zNb:+.6f} (json {c['zN_b']:+.6f});"
              f" record scorer label {lab} (filed {c['label']}); QW11 word primary {w1} / secondary {w2}")
        tol = 1e-9
        check(f"{f}: sigma_tot reproduces QW11", abs(s_tot - r["primary"]["sigma"]) < tol)
        check(f"{f}: z_L, z_U, z_N reproduce QW11 (1e-9)",
              max(abs(zL - r["primary"]["z_L"]), abs(zU - r["primary"]["z_U"]), abs(zN - r["primary"]["z_N"])) < tol)
        check(f"{f}: filed-ladder sigma_b and z_N reproduce the filed cell (1e-12)",
              abs(s_b - c["sigma_b"]) < 1e-12 and abs(zNb - c["zN_b"]) < 1e-12)
        check(f"{f}: record scorer reproduces the filed label", lab == c["label"] == "UNDECIDED", lab)
        check(f"{f}: QW11 data-side word is WAITS under both error models", w1 == w2 == "WAITS", f"{w1}/{w2}")
    check("alt z_N printed 2.991632 (QW11 REPORT.md:39) is the rounding of the reproduced value",
          f"{rec['alt']['zN']:.6f}" == "2.991632", f"{rec['alt']['zN']:.10f}")
    check("canonical z_N printed 2.667892 is the rounding of the reproduced value",
          f"{rec['canonical']['zN']:.6f}" == "2.667892", f"{rec['canonical']['zN']:.10f}")

    # ------------------------------------------------------------ W: words under every admissible reading
    print("\nW  words per footing under each admissible reading (no reading is pooled across footings)")
    gv1 = {"canonical": 1.985e-05, "alt": 1.789e-05}     # CQ2 sealed, 20 kAU at the L* floor (SEALED_PREDICTION.md:19,21)
    for f in FOOT:
        L, U = BAND[f]
        model_in = L <= 1 + gv1[f] <= U
        w_ara3 = "PASS" if model_in else "FAILS"
        w_prx1_today = g2_adopted(None, d15=False)
        all_d15 = sorted({g2_adopted(lb) for lb in LABELS})
        print(f"  [{f}] R1 ARA3 model-side (FROZEN_CRITERIA.md:40): form B gamma_v = 1 + {gv1[f]:.3e} vs band [{L}, {U}]"
              f" -> {w_ara3}; short of the floor by {L - 1 - gv1[f]:.6f}")
        print(f"  [{f}] R2 PRX1 adopted table: today (no D15) -> {w_prx1_today}; over all eight D15 labels -> {all_d15}")
        print(f"  [{f}] R3 DR4 pre-registration supports rule (QW11 composition): {rec[f]['w_primary']};"
              f" footing may decide under the DR4 pre-registration: {f == 'canonical'} (PREREGISTRATION_DR4.md:149, 615)")
        print(f"  [{f}] R4 QW13 DR5 table (unadopted): DR4 sample is not D15 -> BLOCKED (QW13 FROZEN_CRITERIA.md:536)")
        check(f"{f}: R1 model-side word FAILS (form B Newtonian at binaries)", w_ara3 == "FAILS")
        check(f"{f}: R2 adopted table today reads FAILS", w_prx1_today == "FAILS")
        check(f"{f}: R2 adopted table has no PASSES cell for any D15 label", "PASSES" not in all_d15, str(all_d15))
    joint = [lb for lb in LABELS if g2_adopted(lb) == "PASSES" and g15_adopted(lb) == "PASSES"]
    joint13 = [lb for lb in LABELS for ins in (True, False) if g2_qw13(lb, ins) == "PASS" and g15_adopted(lb) == "PASSES"]
    check("no D15 label gives G2 and G15 both PASS (adopted table)", not joint, str(joint))
    check("no D15 label gives G2 PASS and G15 PASSES under QW13's G2 cell either (complementary rows)", not joint13)

    # ------------------------------------------------------------ D: distance to a pass, per leg
    print("\nD  distance to the QW11 data-side pass, per footing, per leg (the band leg AND z_N > 3 are both needed)")
    dist = {}
    for f in FOOT:
        r = rec[f]
        L, U = BAND[f]
        for key, model, s in (("tot", "sigma_tot (pre-reg 0.020)", r["s_tot"]), ("b", "sigma_b (filed ladder)", r["s_b"])):
            g_zN = NEWTON + K * s
            g_joint = max(L, g_zN)
            feasible = g_joint <= U
            sfit_needed = math.sqrt(max(((r["g"] - 1) / 3) ** 2 - (s ** 2 - r["sfit"] ** 2), 0.0))
            print(f"  [{f}] {model}: band leg needs gamma_hat +{L - r['g']:.6f} (to {L}); z_N leg needs gamma_hat"
                  f" >= {g_zN:.6f} (+{g_zN - r['g']:.6f}) or sigma_fit <= {sfit_needed:.6f} (filed {r['sfit']});"
                  f" both legs need gamma_hat in [{g_joint:.6f}, {U}] -> {'feasible' if feasible else 'EMPTY (1 + 3 sigma > U)'}")
            dist[(f, key)] = (L - r["g"], g_zN - r["g"], sfit_needed, g_joint, feasible)
    check("alt z_N leg short by 0.0084 in z (3 - 2.991632)", abs((3 - rec["alt"]["zN"]) - 0.008368) < 5e-7,
          f"{3 - rec['alt']['zN']:.7f}")
    check("alt z_N leg short by 0.000441 in gamma_hat at sigma_tot", abs(dist[("alt", "tot")][1] - 0.000441) < 5e-7,
          f"{dist[('alt', 'tot')][1]:.7f}")
    check("canonical at the filed sigma_b: both legs together are impossible (1 + 3 sigma_b > U)",
          dist[("canonical", "b")][4] is False)
    check("canonical, alt at sigma_tot and alt at sigma_b: both legs feasible inside the band (a data move could pass)",
          dist[("canonical", "tot")][4] and dist[("alt", "tot")][4] and dist[("alt", "b")][4])
    cb = NEWTON + K * rec["canonical"]["s_b"]
    check("canonical 1 + 3 sigma_b reproduces the Carl's decision pack's 1.188734 and exceeds U", abs(cb - 1.188733443) < 1e-6 and cb > BAND["canonical"][1],
          f"{cb:.9f}")
    check("band leg binds on both footings at sigma_tot (joint minimum = the band floor)",
          dist[("canonical", "tot")][3] == BAND["canonical"][0] and dist[("alt", "tot")][3] == BAND["alt"][0])

    # ------------------------------------------------------------ S: registered strictness-ladder rungs (information)
    print("\nS  DR4 subsamples in hand: the registered strictness-ladder rungs (PREREGISTRATION_DR4.md:563-566,"
          " 'never substituted for' the primary) -- information only")
    rx = re.compile(r"^\s*(canonical|alt)\s+(V\d) (.+?)\s+N=\s*(\d+)\s+gamma-hat (\S+) \+- (\S+)\s+kappa (\S+)", re.M)
    both_legs, alt_base = [], []
    for fn in ("sigma_sys_dr4.out", "sigma_sys_dr4_ruwe_info.out"):
        txt = open(rp(f"{REL}/{fn}")).read()
        for m in rx.finditer(txt):
            f, v, name, n, g, sf = m.group(1), m.group(2), m.group(3).strip(), int(m.group(4)), float(m.group(5)), float(m.group(6))
            L, U = BAND[f]
            s = math.sqrt(sf ** 2 + SIGMA_SYS_PRE ** 2)
            sb = math.sqrt(sf ** 2 + cell[f]["sys"]["b"] ** 2)
            w, zL, zU, zN, ins = qw11_word(g, s, L, U)
            lab = om.label(f, g, sf, cell[f]["sys"])["label"]
            tag = f"{fn.split('.')[0]}:{f}:{v}"
            print(f"  {tag:42s} {name:30s} N {n:5d} gamma {g:.4f} +- {sf:.4f} in band {str(ins):5s}"
                  f" z_N(sigma_tot) {zN:+.3f} z_N(sigma_b) {(g - 1) / sb:+.3f} label {lab:20s} QW11-rule {w}")
            if w == "PASS":
                both_legs.append(tag)
            if f == "alt" and v == "V0":
                alt_base.append((tag, g, sf, zN, ins))
    print(f"  rungs meeting both legs numerically: {both_legs} -- NOT admissible: a rung is never substituted for the"
          " primary (PREREGISTRATION_DR4.md:563-564); the alt footing does not decide (:615); DR4 samples are post hoc"
          " (PREREG_OPEN_ROWS.md:98-99); QW13 BLOCKS any DR4 sample (:536); and for form B a boost-side label reads FAILS (:147)")
    print("  the alt base sample re-fitted inside the two stored sigma_sys runs (same 7,416 pairs, that harness's own master MC, 477,088 after selection): "
          + "; ".join(f"{t} gamma {g:.4f} +- {sf:.4f} z_N(sigma_tot) {z:+.3f} in band {i}" for t, g, sf, z, i in alt_base)
          + " -- the alt z_N leg sits inside the pipeline's run-to-run scatter; the band leg fails in every run")
    check("alt base re-runs: z_N(sigma_tot) crosses 3 in both, gamma_hat below the alt floor in both (information)",
          len(alt_base) == 2 and all(z > 3 and not i for _, _, _, z, i in alt_base))
    check("only the alt V1 rung (R_chance < 0.001) meets both legs numerically, in both stored runs",
          both_legs == ["sigma_sys_dr4:alt:V1", "sigma_sys_dr4_ruwe_info:alt:V1"], str(both_legs))

    # ------------------------------------------------------------ M: planted mutations (the flips)
    print("\nM  planted mutations (normal mode: demonstrations; each expected flip is a check)")
    # M1: alt z_N leg alone moved past the line by margin + 10 %
    a = rec["alt"]; L, U = BAND["alt"]
    g1 = a["g"] + 1.1 * (NEWTON + K * a["s_tot"] - a["g"])
    w, zL, zU, zN, ins = qw11_word(g1, a["s_tot"], L, U)
    print(f"  M1 alt gamma_hat {a['g']:.6f} -> {g1:.6f}: z_N {zN:+.6f} (> 3), in band {ins} -> QW11 word {w}")
    check("M1: moving only the z_N leg past 3 leaves the word WAITS (the band leg binds)", zN > 3 and w == "WAITS")
    # M2: alt both legs moved by margin + 10 %
    g2 = a["g"] + 1.1 * (L - a["g"])
    w, zL, zU, zN, ins = qw11_word(g2, a["s_tot"], L, U)
    lab = om.label("alt", g2, a["sfit"], cell["alt"]["sys"])["label"]
    card = g2_adopted(lab, d15=True, inside=ins)
    print(f"  M2 alt gamma_hat -> {g2:.6f}: z_N {zN:+.6f}, in band {ins} -> QW11 word {w}; scorer label {lab};"
          f" adopted G2 word for form B {card}; G15 {g15_adopted(lab)}; QW13 G2 {g2_qw13(lab, ins)}")
    check("M2: data moved past both legs flips the QW11 data-side word WAITS -> PASS", w == "PASS")
    check("M2: the adopted card word does NOT flip (boost-side label -> FAILS, PREREG_OPEN_ROWS.md:147)", card == "FAILS")
    # M3: plant the PASS cell (QW13 row 6) in the adopted table
    card3 = g2_adopted(lab, d15=True, planted=True, inside=ins)
    print(f"  M3 planted cell SCREENED_EXCLUDED & in band -> PASSES: adopted G2 word {card3}; G15 on the same sample"
          f" {g15_adopted(lab)}")
    check("M3: planting the table cell flips the card word FAILS -> PASSES, and G15 then reads FAILS",
          card3 == "PASSES" and g15_adopted(lab) == "FAILS")
    # M4: canonical both legs moved by margin + 10 % at sigma_tot; the filed sigma_b wall
    c = rec["canonical"]; Lc, Uc = BAND["canonical"]
    g4 = c["g"] + 1.1 * (Lc - c["g"])
    w4, _, _, zN4, ins4 = qw11_word(g4, c["s_tot"], Lc, Uc)
    lab4 = om.label("canonical", g4, c["sfit"], cell["canonical"]["sys"])["label"]
    print(f"  M4 canonical gamma_hat -> {g4:.6f}: QW11 word {w4} (z_N {zN4:+.4f} at sigma_tot); scorer label at the filed"
          f" sigma_b {lab4} -> QW13 G2 {g2_qw13(lab4, ins4)}; adopted {g2_adopted(lab4)}")
    check("M4: canonical flips to PASS under sigma_tot but stays WAITS under the filed sigma_b", w4 == "PASS" and g2_qw13(lab4, ins4) == "WAITS")
    # M5: the model-side number moved into the band
    w5 = {f: ("PASS" if BAND[f][0] <= 1.17 <= BAND[f][1] else "FAILS") for f in FOOT}
    print(f"  M5 form B gamma_v planted at 1.17: ARA3 model-side word canonical {w5['canonical']} / alt {w5['alt']}")
    check("M5: a model gamma_v inside the canonical band flips the model-side word there (premise binds)",
          w5["canonical"] == "PASS" and w5["alt"] == "FAILS")

    # ------------------------------------------------------------ MUTATE-only: the planted cell must be caught
    if MUTATE:
        planted_all = sorted({g2_adopted(lb, planted=True, inside=True) for lb in LABELS})
        check("MUTATE: adopted table with the planted cell still has no PASSES cell", "PASSES" not in planted_all,
              str(planted_all))

    out = dict(rec=rec, dist={f"{k[0]}|{k[1]}": v for k, v in dist.items()}, rungs_both_legs=both_legs,
               mutate=MUTATE, checks=NCHECK[0], fails=FAILS)
    print(f"\nRESULT: {NCHECK[0]} checks, {len(FAILS)} FAIL" + (f": {FAILS}" if FAILS else ""))
    print("Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
    if not MUTATE:
        json.dump(out, open(os.path.join(HERE, "g2_check.json"), "w"), indent=1, default=str)
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
