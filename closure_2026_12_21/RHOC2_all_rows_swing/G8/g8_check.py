#!/usr/bin/env python3
"""RHOC2 lane G8 (health H1-H3): check script. Information only; changes no gate word.

What it does, per footing (canonical a0 = 9.360324825e-11, alt = critical density 1.131203541e-10; never pooled):
  1. Pins: every quoted line is re-read from git (HEAD:<path>) at its line number and must contain its excerpt.
  2. Commit order: `git merge-base --is-ancestor` for each "older before newer" claim used for admissibility.
  3. Reproduction: compares this lane's re-runs (rerun_ac18/, rerun_h2n3/) with the record's stored outputs, and reads
     the deciding numbers from the re-runs (AC18 criterion B / criterion A words and the 36 outside-cone rows; H2N3's
     positive floors c_edge and the P9 cut root at the graded edge).
  4. Grades G8 = G8a AND G8b AND G8c by the record's adopted reading (criterion B) and, beside it, by criterion A.
  5. G8_MUTATE=1 plants four errors (line moved: criterion A; alt floor moved past zero by margin + 10 %; alt P9 cut
     root moved past zero by margin + 10 %; AC18's "no time derivative of P" identity set False). Each must flip a word;
     the mutated run then disagrees with the expected words and exits 1.

Run from the repository root:
    python3 closure_2026_12_21/RHOC2_all_rows_swing/G8/g8_check.py > closure_2026_12_21/RHOC2_all_rows_swing/G8/g8_check.out
    G8_MUTATE=1 python3 ... > closure_2026_12_21/RHOC2_all_rows_swing/G8/g8_check_MUTATE.out
kappa = 1/2, 5.41 and L* = 24 pc FITTED.
"""
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
MUT = os.environ.get("G8_MUTATE") == "1"
FOOTS = ("canonical", "alt")
FAILS = []


def git(*a):
    return subprocess.run(["git", "-C", ROOT, *a], capture_output=True, text=True)


def head_lines(path):
    r = git("show", f"HEAD:{path}")
    if r.returncode != 0:
        return None
    return r.stdout.splitlines()


def check(tag, ok, msg):
    print(f"  [{'ok' if ok else 'FAIL'}] {tag}: {msg}")
    if not ok:
        FAILS.append(tag)


# ---------------------------------------------------------------------------------------------------------------- pins
A2 = "closure_2026_12_03/ARA2_bare_law_relativistic_action/"
A3 = "closure_2026_12_03/ARA3_action_search_all_gates/"
DEC = "closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md"
REC = "qwen_claude_field_theory/closure_2026/CRISPY_FRIED_CHICKEN_RECIPE.md"
H2N3 = "closure_2026_12_04/H2N3_h2_step2_independent_review/REVIEW.md"
PINS = [
    # the row's frozen text
    ("P01", A3 + "FROZEN_CRITERIA.md", 46, "| G8 | health H1, H2, H3 | as ARA2 rows H1-H3 |"),
    ("P02", A2 + "FROZEN_CRITERIA.md", 59, "| H1 | No ghost | From the quadratic action of every new field on Minkowski and FRW"),
    ("P03", A2 + "FROZEN_CRITERIA.md", 60, "PASSES iff the operator of every new field's constraint or wave equation is elliptic / has positive gradient energy"),
    ("P04", A2 + "FROZEN_CRITERIA.md", 61, "| H3 | Causality (instantaneous modes) | PASSES or FAILS only if computed;"),
    # the first grade (12-02), criterion A
    ("P05", A3 + "formB_full_gates/TABLE.md", 47, "| both | **FAILS** | H3 reads FAILS, H2 NOT DECIDED, H1 PASSES |"),
    ("P06", A3 + "formB_full_gates/TABLE.md", 48, "| G8a | H1 no ghost (Minkowski, FRW) | both | PASSES |"),
    ("P07", A3 + "formB_full_gates/TABLE.md", 49, "| G8b | H2 no gradient instability (Minkowski, FRW, the static MOND background) | both | NOT DECIDED |"),
    ("P08", A3 + "formB_full_gates/TABLE.md", 50, "the light-cone criterion fails, about 1e-67 m/s at 3 light-seconds from 1000 kg moving at 1 m/s"),
    ("P09", A3 + "formB_full_gates/TABLE.md", 50, "That reading departs from ARA2's own grading; it would be a dated line in `DEPARTURES.md`"),
    ("P10", A2 + "constraint_table.json", 90, "strict light-cone causality fails"),
    # Carl's decision of 2026-12-04
    ("P11", DEC, 37, "Graded by criterion B, one global time with no closed signal loops: **PASSES**."),
    ("P12", DEC, 38, "Criterion A, the light cone, reads **FAILS** for form B and for every theory of its family"),
    ("P13", DEC, 39, "The choice of criterion was made **after the"),
    ("P14", DEC, 40, "row had been graded** under criterion A"),
    ("P15", DEC, 41, "**D2, the Jeans branch at P9.** Not graded in G8"),
    ("P16", DEC, 45, "**PASSES, with limits.** The limits are the review's L1 to L5"),
    # Carl's decision of 2026-09-26 (criterion B) and its reason
    ("P17", REC, 15, "User decision — 2026-09-26 (the author): the kernel is ν_mono, causality is criterion B, Z corrected."),
    ("P18", REC, 44, "**Requirement 7 — causality is criterion B.** The theory must admit a global time function,"),
    ("P19", REC, 50, "The metric-cone criterion (A) is dropped because no scalar MOND realisation can meet it"),
    ("P20", "real_research/g03_audit_2026/L318_causality_criterion_decides_rung3.py", 29,
     "K4 THE CONSEQUENCE TABLE: under (A) every scalar realisation fails (superluminal or instantaneous)"),
    ("P21", "covariant_push_2026_10_22/C8_instantaneous/FROZEN_CRITERIA.md", 15, "criterion B = global time allowed, USER DECISIONS 09-26"),
    # the v3s-family causality numbers
    ("P22", "covariant_push_2026_10_22/C5_health/README.md", 19, "Its constraints propagate instantaneously. It passes criterion B"),
    ("P23", "covariant_push_2026_10_22/C5_health/README.md", 20, "(global time) and fails criterion A (v ≤ c)."),
    ("P24", "covariant_push_2026_10_22/C5_health/README.md", 18, "β = 0 and η = 0 **exactly**."),
    ("P25", "covariant_push_2026_10_22/C5_health/README.md", 29, "**(ii) β > 0 with BS's K(Q) dust is UNHEALTHY in an IR band.**"),
    ("P26", "finish_2026_11_04/FN1_action_call/OWNER_DECISION_2026-11-04_ADOPT_V3S_SCOPED.md", 24,
     "(C5's cone-causality criterion fails; carried, not graded)"),
    ("P27", "action_search_2026_11_05/AC18_constraint_causality/FROZEN_CRITERIA.md", 17,
     "Criterion B (tau-ordering): every equation of the weak-field system is either an evolution forward in"),
    ("P28", "action_search_2026_11_05/AC18_constraint_causality/FROZEN_CRITERIA.md", 20,
     "Criterion A (light-cone causality): no conserved baryonic source changes a gauge-invariant local"),
    ("P29", "action_search_2026_11_05/AC18_constraint_causality/FROZEN_CRITERIA.md", 23, "the record's weak-field v3s system, AC15 S1 / AZ37 / H4, mu_K = 0)"),
    ("P30", "closure_2026_11_06/CLOSURE_FINAL.md", 66, "tau-ordering: PASS (one global time, no closed signal loops)."),
    ("P31", "closure_2026_11_06/CLOSURE_FINAL.md", 67, "NO REPAIR IN CLASS"),
    ("P32", "closure_2026_11_06/SV2_causality/README.md", 16,
     "Neither alpha a^2 nor beta K_ij K^ij nor lambda K^2, at any healthy value, removes the instantaneous mode"),
    # the memo put to Carl
    ("P33", "closure_2026_12_03/FBR1_form_b_rows_at_p9/G8C_DECISION_MEMO.md", 25, "C5's second criterion, written before form B existed"),
    ("P34", "closure_2026_12_03/FBR1_form_b_rows_at_p9/G8C_DECISION_MEMO.md", 47,
     "Criterion B is weaker. Choosing it after the row was graded is a post hoc choice"),
    # G8b: the review and its limits, per footing
    ("P35", H2N3, 11, "| **canonical** (a0 = 9.36e-11) | **STEP 2 MET STANDS WITH LIMITS** |"),
    ("P36", H2N3, 12, "| **alt** (a0 = 1.13e-10) | **STEP 2 MET STANDS WITH LIMITS** |"),
    ("P37", H2N3, 19, "c is 2.727e-12 / 6.817e-7 (canonical) and 5.691e-13 / 1.423e-7 (alt)"),
    ("P38", H2N3, 22, "The Theta-weighted norm (c_w = 1) was chosen after H2N1's numbers were seen"),
    ("P39", H2N3, 35, "L4 **Minkowski is degenerate, not positive.**"),
    ("P40", H2N3, 65, "the root at |xi| = 10 mu_K is +0.116 / +0.019 at the graded edge"),
    ("P41", H2N3, 67, "It turns negative at about 1.15e4 L* (alt) and 1.38e4 L* (canonical)."),
    ("P42", "closure_2026_12_04/H2N1_h2_nonradial_pi6_at_p9/FROZEN_CRITERIA.md", 51, "and for every \\|xi\\| >= 10 mu_K at P9"),
    # the bounded-lobe flag
    ("P43", "closure_2026_12_08/CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md", 14,
     "the bounded-lobe flag stays printed beside PASSES. D2's exclusion is not extended to cover it."),
    ("P44", "closure_2026_12_08/SFR1_filter_relativistic_lift/RESULT_A5.md", 3,
     "**Word: GAIN > 10 E-FOLDS IN slow dwarf, 0.1 a0 (alt).** It reads 12.0 e-folds at 50 km/s"),
    # scope of the criterion-B pass: the single-stream clock folds
    ("P45", "covariant_push_2026_10_22/V3_FULL_PICTURE.md", 295,
     "What that means for the foliation (multi-stream flow, a global-time breakdown, or new UV physics) is not"),
    ("P46", "closure_2026_11_10/PAR1_parent_action_spec/RESULT.md", 62, "Caustics are generic, and every completion needs a new scale"),
    # the only criterion-A route the record names, and its closure
    ("P47", "closure_2026_12_19/CONE1_subluminal_khronon_window/CONE1_RESULT.md", 10,
     "CONE1 asked whether the A33-covariant form (β > 0, η > 0, γ_F = γ_L, μ_K = 0) is healthy,"),
    ("P48", "closure_2026_12_19/CONE1_subluminal_khronon_window/CONE1_RESULT.md", 21, "**no instantaneous (ω = 0) direction**"),
    ("P49", "closure_2026_12_19/CONE1_subluminal_khronon_window/CONE1_RESULT.md", 48,
     "(C5's IR band was on FRW with the dust; not re-tested here)"),
    ("P50", "closure_2026_12_19/CHER1_gravitational_cherenkov_window/CHER1_RESULT.md", 6,
     "subluminal choice in CONE1's window is excluded by about ten orders of magnitude."),
    ("P51", "closure_2026_12_19/CHER1_gravitational_cherenkov_window/CHER1_RESULT.md", 7,
     "modes' coupling to matter is cut off below ~0.3–1 TeV (100 Mpc paths)"),
    ("P52", "deepseek_push/another_kappa_attempt/paper/kappa_half_flagship_2026.tex", 1193,
     "and the khronon foliation keeps every cone inside one global time."),
    # the record's adopted reading after 12-04
    ("P53", "closure_2026_12_08/FRZ1_record_freeze/FREEZE.md", 70,
     "G8c PASSES by criterion B, **light-cone criterion A FAILS printed beside**"),
    ("P54", "qwen_4_push/AGENTS_2026_12_12/QW12_LEAN_CERT_V4/DEPARTURES.md", 67,
     "`passes_from_statistics` proves that 9 of the 10 PASSES are derived from statistics and one (G8) is"),
    ("P55", "closure_2026_12_21/RHOC1_critical_density_regrade/RESULT.md", 48, "| G8 | PASS (decision row) |"),
]

# ------------------------------------------------------------------------------------------------------- commit order
C = dict(
    L318="347114c3a3", REC_B="9092fc0fd0", CFG292="6eaa9ea60d", C5_CRIT="f002ce909a", C5_RES="f3e7d4d661",
    C8_CRIT="f2399aaf5e", FN1="7ac515f958", AC18_CRIT="5ba6bdfd7c", AC18_RES="505affaed6", SV2_CRIT="7d31bb0ac2",
    ARA2_CRIT="c5c38532f1", ARA2_TAB="354225bc75", ARA3_CRIT="3b1e61673c", ARA3_TAB="27126ce5b1",
    MEMO="4f441e7967", H2N1_CRIT="d10bb6a4cc", DEC_G8="42a4ac212d", PRX1_ADOPT="09bcc0b94f",
    CONE1="95def18af4", CHER1="24fe523f67",
)
ORDER = [  # (older, newer, what it shows)
    ("L318", "REC_B", "L318 (no scalar realisation meets A) precedes Carl's 09-26 decision that cites it"),
    ("REC_B", "C5_CRIT", "Carl's criterion-B rule precedes C5's criteria"),
    ("REC_B", "C5_RES", "Carl's criterion-B rule precedes the first v3s-family causality statement (C5)"),
    ("REC_B", "C8_CRIT", "Carl's criterion-B rule precedes C8's criteria, which cite it"),
    ("AC18_CRIT", "AC18_RES", "AC18 froze both criteria before its numbers"),
    ("REC_B", "AC18_RES", "Carl's criterion-B rule precedes AC18's graded numbers"),
    ("AC18_RES", "ARA2_CRIT", "both causality grades of v3s existed when ARA2's H3 text was written"),
    ("ARA2_CRIT", "ARA3_CRIT", "ARA2's H3 precedes ARA3's G8 line"),
    ("ARA3_CRIT", "ARA3_TAB", "ARA3's G8 line precedes its first grade (criterion A, FAILS)"),
    ("ARA3_TAB", "MEMO", "the first grade precedes the memo to Carl"),
    ("MEMO", "DEC_G8", "the memo precedes Carl's 12-04 decision"),
    ("ARA3_TAB", "DEC_G8", "the 12-04 choice of criterion B is after the row's criterion-A grade"),
    ("DEC_G8", "PRX1_ADOPT", "the 12-04 reading precedes Carl's PRX1 adoption (bounded-lobe flag beside PASSES)"),
    ("DEC_G8", "CONE1", "CONE1's window postdates the decision"),
    ("CONE1", "CHER1", "CHER1 (Cherenkov) postdates CONE1"),
]
NOT_ORDER = [  # (a, b): a must NOT be an ancestor of b
    ("DEC_G8", "AC18_RES", "Carl's 12-04 decision is not before the data it grades (AC18)"),
    ("DEC_G8", "ARA3_TAB", "Carl's 12-04 decision is not before the row's first grade"),
]


def is_anc(a, b):
    return git("merge-base", "--is-ancestor", a, b).returncode == 0


def cdate(h):
    return git("show", "-s", "--format=%ad", "--date=iso", h).stdout.strip()


# --------------------------------------------------------------------------------------------------- reproduction
def read_text(rel):
    return open(os.path.join(ROOT, rel), encoding="utf-8").read()


def strip_runtime(t):
    return "\n".join(l for l in t.splitlines() if "runtime" not in l)


def ac18_parse(txt):
    out = {"critB": None, "S1": None, "critA": None, "rows": {f: [] for f in FOOTS}, "x": {}, "Pi": {}}
    m = re.search(r"criterion B \(tau-ordering\): (\S+)\s+S1=(\{.*\})", txt)
    out["critB"] = m.group(1)
    out["S1"] = eval(m.group(2), {"__builtins__": {}}, {"True": True, "False": False})
    out["critA"] = re.search(r"criterion A: (\S+);", txt).group(1)
    foot = None
    for line in txt.splitlines():
        m = re.match(r"(canonical|alt): Pi (\S+) kg/m3, x (\S+),", line)
        if m:
            foot = m.group(1)
            out["Pi"][foot], out["x"][foot] = float(m.group(2)), float(m.group(3))
            continue
        m = re.match(r"\s+t (\S+) r (\S+) (\S+)\s+ct/r \S+ \|dv\| (\S+) m/s .* nonzero (True|False)", line)
        if m and foot:
            out["rows"][foot].append(dict(t=float(m.group(1)), r=float(m.group(2)), dirn=m.group(3),
                                          dv=float(m.group(4)), nonzero=m.group(5) == "True"))
    return out


def jeans_parse(txt):
    res, foot = {}, None
    for line in txt.splitlines():
        m = re.match(r"(canonical|alt): sha256 ok (\S+),", line)
        if m:
            foot = m.group(1)
            res[foot] = {"sha_ok": m.group(2) == "True", "roots": {}}
            continue
        m = re.match(r"\s+R\s+(\S+) L\*.*root at 10 mu (\S+)\s+min root over k (\S+)", line)
        if m and foot:
            res[foot]["roots"][float(m.group(1))] = (float(m.group(2)), float(m.group(3)))
    return res


# --------------------------------------------------------------------------------------------------------- grading
def grade_g8c(criterion, critB, critA):
    if criterion == "B":
        return "PASSES" if critB == "PASS" else "FAILS"
    return "FAILS" if critA == "FAIL" else ("NOT DECIDED" if critA.startswith("PASS-AT") else "PASSES")


def grade_g8b(floors, maxY, root_edge):
    # H2N2/H2N3 step 2 (ARA2 H2 text, A2 FROZEN_CRITERIA.md:60) on the graded domains B4, B5:
    #   positive floor c > 0 (L1), |Y| < 1 (the action's own domain), and H2N1's frozen G5 P9 line
    #   (H2N1 FROZEN_CRITERIA.md:51) at the graded edge: full root at |xi| = 10 mu_K > 0.
    ok = all(c > 0 for c in floors) and all(y < 1 for y in maxY) and root_edge > 0
    return "PASSES (with limits L1-L5)" if ok else "FAILS"


def grade_g8(a, b, c):
    words = (a, b, c)
    if any(w == "FAILS" for w in words):
        return "FAILS"
    if all(w.startswith("PASSES") for w in words):
        return "PASSES"
    return "NOT DECIDED"


def main():
    print("RHOC2 G8 check" + ("  [G8_MUTATE=1: four planted errors]" if MUT else ""))
    print(f"HEAD {git('rev-parse', '--short', 'HEAD').stdout.strip()}")

    print("\n1. Pins (HEAD:<path> at the line; excerpt must be contained)")
    for tag, path, ln, ex in PINS:
        L = head_lines(path)
        ok = L is not None and len(L) >= ln and ex in L[ln - 1]
        check(tag, ok, f"{path}:{ln} \"{ex}\"")

    print("\n2. Commit order (git merge-base --is-ancestor)")
    for a, b, what in ORDER:
        check(f"order {a}<{b}", is_anc(C[a], C[b]),
              f"{C[a]} ({cdate(C[a])[:16]}) before {C[b]} ({cdate(C[b])[:16]}): {what}")
    for a, b, what in NOT_ORDER:
        check(f"not {a}<{b}", not is_anc(C[a], C[b]), what)
    rb = git("show", f"{C['REC_B']}:{REC}").stdout
    check("REC_B text", "causality is criterion B" in rb and "The metric-cone criterion (A) is dropped" in rb,
          f"the 09-26 decision text is present in the recipe at {C['REC_B']} itself")

    print("\n3. Reproduction (this lane's re-runs against the record's stored outputs)")
    rec18 = read_text("action_search_2026_11_05/AC18_constraint_causality/ac18.out")
    rec18m = read_text("action_search_2026_11_05/AC18_constraint_causality/ac18_MUTATE.out")
    my18 = read_text("closure_2026_12_21/RHOC2_all_rows_swing/G8/rerun_ac18/ac18.out")
    my18m = read_text("closure_2026_12_21/RHOC2_all_rows_swing/G8/rerun_ac18/ac18_MUTATE.out")
    check("AC18 rerun", strip_runtime(my18) == strip_runtime(rec18), "ac18.out identical to the record (runtime line excluded)")
    check("AC18 twin rerun", strip_runtime(my18m) == strip_runtime(rec18m), "ac18_MUTATE.out identical to the record")
    A = ac18_parse(my18)
    AM = ac18_parse(my18m)
    recJ = read_text("closure_2026_12_04/H2N3_h2_step2_independent_review/h2n3_p9_jeans_edge.out")
    myJ = read_text("closure_2026_12_21/RHOC2_all_rows_swing/G8/rerun_h2n3/h2n3_p9_jeans_edge.out")
    check("H2N3 Jeans-edge rerun", myJ == recJ, "h2n3_p9_jeans_edge.out identical to the record")
    J = jeans_parse(myJ)
    H = json.load(open(os.path.join(HERE, "rerun_h2n3", "h2n3_check_rerun.json")))
    Hrec = json.load(open(os.path.join(ROOT, "closure_2026_12_04/H2N3_h2_step2_independent_review/h2n3_check.json")))
    check("H2N3 check rerun", all(H["lines"].values()), f"R1-R5 and both twins: {H['lines']}")
    check("H2N3 check rerun = record", {k: v for k, v in H.items() if k != "seconds"} == {k: v for k, v in Hrec.items() if k != "seconds"},
          "h2n3_check_rerun.json identical to the record's h2n3_check.json (runtime excluded)")

    critB_clean = "PASS" if (A["critB"] == "PASS" and all(A["S1"].values())) else "FAIL"

    print("\n4. Deciding numbers per footing (never pooled)")
    EXP = {"canonical": dict(c=(2.727e-12, 6.817e-7), root=0.116, x=1.15), "alt": dict(c=(5.691e-13, 1.423e-7), root=0.019, x=2.6)}
    NUM = {}
    for f in FOOTS:
        rows = A["rows"][f]
        dv = [r["dv"] for r in rows if r["t"] == 1 and r["r"] == 1e9]
        nz = sum(r["nonzero"] for r in rows)
        floors = (H["bg"][f"B4|{f}"]["c_edge"], H["bg"][f"B5|{f}"]["c_edge"])
        maxY = (H["bg"][f"B4|{f}"]["maxY_raw"], H["bg"][f"B5|{f}"]["maxY_raw"])
        root_edge = J[f]["roots"][1.0e4][0]
        neg = sorted(R for R, (rt, _) in J[f]["roots"].items() if rt < 0)
        NUM[f] = dict(floors=floors, maxY=maxY, root_edge=root_edge)
        print(f"  {f}:")
        print(f"    AC18 (criterion A): x {A['x'][f]}, Pi {A['Pi'][f]:.5e} kg/m3; outside-cone rows nonzero {nz} of {len(rows)};"
              f" |dv| at t 1 s, r 1e9 m: {min(dv):.3e} to {max(dv):.3e} m/s (1000 kg at 1 m/s)")
        print(f"    AC18 twin (hyperbolic leaf): criterion A {AM['critA']}")
        print(f"    G8b L1 floors c_edge B4 / B5: {floors[0]:.4e} / {floors[1]:.4e}  (review {EXP[f]['c'][0]} / {EXP[f]['c'][1]});"
              f" max|Y| B4 / B5 {maxY[0]:.3e} / {maxY[1]:.4f}")
        print(f"    G8b P9 cut root at |xi| = 10 mu_K, graded edge 1e4 L*: {root_edge:+.4e} (review {EXP[f]['root']:+}); "
              f"first tabulated negative radius {neg[0]:.0f} L*, outside the graded domain [1e-2, 1e4] L*: {neg[0] > 1e4}")
        check(f"{f} floors vs review", all(abs(a / b - 1) < 1e-2 for a, b in zip(floors, EXP[f]["c"])), "within 1 %")
        check(f"{f} root vs review", abs(root_edge - EXP[f]["root"]) < 1e-3, "within 1e-3")
        check(f"{f} x", A["x"][f] == EXP[f]["x"], "AC18 background anisotropy as printed")
        check(f"{f} AC18 rows", nz == len(rows) == 18, "18 of 18 outside-cone rows nonzero")
        check(f"{f} first negative root outside graded domain", neg[0] > 1e4, "the P9 cut line holds on the graded domain")

    def words(num, critB, criterion):
        G = {}
        for f in FOOTS:
            g8a = "PASSES"  # structural: quadratic action, WKB scope (P06; C5 README:7; V3X W4c(a)); no number on this row
            g8b = grade_g8b(num[f]["floors"], num[f]["maxY"], num[f]["root_edge"])
            g8c = grade_g8c(criterion, critB, A["critA"])
            g8c_A = grade_g8c("A", critB, A["critA"])
            G[f] = dict(g8a=g8a, g8b=g8b, g8c=g8c, g8=grade_g8(g8a, g8b, g8c), g8c_A=g8c_A, g8_A=grade_g8(g8a, g8b, g8c_A))
        return G

    print("\n5. Words per footing (adopted reading: criterion B)")
    expected = dict(g8a="PASSES", g8b="PASSES (with limits L1-L5)", g8c="PASSES", g8="PASSES", g8c_A="FAILS", g8_A="FAILS")
    G0 = words(NUM, critB_clean, "B")
    for f in FOOTS:
        g = G0[f]
        print(f"  {f}: G8a {g['g8a']}; G8b {g['g8b']}; G8c (criterion B) {g['g8c']}  ->  G8 {g['g8']}"
              f"   |  beside it, criterion A: G8c {g['g8c_A']} -> G8 {g['g8_A']}")
        for k, v in expected.items():
            check(f"{f} {k}", g[k] == v, f"{v}")

    if MUT:
        print("\n6. Planted errors (G8_MUTATE=1), each applied alone; each must flip a word")
        import copy

        def num_with(f, key, val):
            n = copy.deepcopy(NUM)
            if key == "floor_B4":
                n[f]["floors"] = (val, n[f]["floors"][1])
            else:
                n[f][key] = val
            return n

        c0 = NUM["alt"]["floors"][0]
        r0 = NUM["alt"]["root_edge"]
        S1m = dict(A["S1"], b_no_time_derivative_of_P=False)
        critB_m = "PASS" if (A["critB"] == "PASS" and all(S1m.values())) else "FAIL"
        plants = [
            ("M1", "line moved: G8c graded by criterion A in place of B", NUM, critB_clean, "A"),
            ("M2", f"alt B4 floor c_edge {c0:.4e} -> {c0 - 1.1 * c0:.4e} (moved past 0 by margin + 10 %)",
             num_with("alt", "floor_B4", c0 - 1.1 * c0), critB_clean, "B"),
            ("M3", f"alt P9 cut root at the graded edge {r0:+.4e} -> {r0 - 1.1 * r0:+.4e} (moved past 0 by margin + 10 %)",
             num_with("alt", "root_edge", r0 - 1.1 * r0), critB_clean, "B"),
            ("M4", "AC18 S1 identity 'b_no_time_derivative_of_P' -> False (criterion B's structural fact broken)",
             NUM, critB_m, "B"),
        ]
        for tag, what, num, cb, crit in plants:
            Gm = words(num, cb, crit)
            flips = [f"{f} G8 {G0[f]['g8']} -> {Gm[f]['g8']}" for f in FOOTS if Gm[f]["g8"] != G0[f]["g8"]]
            print(f"  {tag}: {what}")
            print(f"      flips: {'; '.join(flips) if flips else 'NONE (the planted error was not caught)'}")
            if flips:
                check(f"{tag} in force", False, "the word flipped as planted (this run must exit 1)")
            else:
                check(f"{tag} NOT CAUGHT", False, "the planted error flipped no word")

    print("\nRHOC2 word (frozen section 3): canonical PASS-AVAILABLE; alt (critical density) PASS-AVAILABLE "
          "(reading: criterion B, the record's adopted reading; under criterion A: NO-GO in the frozen class, both footings)")
    print(f"\nSUMMARY: {len(FAILS)} FAIL" + (f" ({', '.join(FAILS)})" if FAILS else ""))
    print("Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    main()
