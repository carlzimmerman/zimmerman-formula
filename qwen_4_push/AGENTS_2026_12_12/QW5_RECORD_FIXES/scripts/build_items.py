#!/usr/bin/env python3
"""QW5_RECORD_FIXES — build the machine-readable correction roster.

Reads the record/lane files (read-only) and extracts every quote VERBATIM by
line number or marker slice. Writes corrections_items.json. Nothing here edits
a record file, applies a correction or issues a gate word.

Run from the lane folder:  python3 scripts/build_items.py
"""
import json
import os
import sys

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))


def rd(path):
    with open(os.path.join(REPO, path), encoding="utf-8") as f:
        return f.read()


def lines(path):
    return rd(path).splitlines()


def grab(path, lineno):
    """Exact text of 1-indexed line `lineno` (no trailing whitespace stripped
    except the line terminator)."""
    ls = lines(path)
    if not 1 <= lineno <= len(ls):
        raise SystemExit("line %d out of range for %s (%d lines)" % (lineno, path, len(ls)))
    return ls[lineno - 1]


def take(path, lineno, start, end):
    """Exact substring of line `lineno` from `start` through `end` inclusive."""
    line = grab(path, lineno)
    i = line.index(start)
    j = line.index(end, i) + len(end)
    return line[i:j]


def quotes_of(spec):
    out = []
    for q in spec:
        if "lines" in q:
            a, b = q["lines"][0], q["lines"][-1]
            ls = lines(q["file"])
            text = "\n".join(ls[a - 1:b])
        elif "from" in q:
            text = take(q["file"], q["line"], q["from"], q["to"])
        else:
            text = grab(q["file"], q["line"])
        # fail loudly at build time if the text is not in the file (V2 by construction)
        if text not in rd(q["file"]):
            raise SystemExit("quote not found in %s: %r" % (q["file"], text[:80]))
        out.append({"file": q["file"], "text": text,
                    "where": q.get("where", ("line %s" % q.get("line")) if "lines" not in q
                                  else "lines %d-%d" % (q["lines"][0], q["lines"][-1]))})
    return out


ITEMS = []

# --------------------------------------------------------------------------
ITEMS.append(dict(
    id="R1",
    title="G0b's frozen row carries two unequal clauses, and they differ by exactly C_law/share",
    lane="QW5_PACKAGE", dep_file="qwen_4_push/AGENTS_2026_12_12/QW5_PACKAGE/DEPARTURES.md",
    dep_marker="## D4",
    subject="G0b requirement: D_3 >= 1 vs delivered charge >= 5.41 M_b inside R3",
    quotes=quotes_of([
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_PACKAGE/DEPARTURES.md", lines=[55, 56, 57]),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_GATE_PATHS/REPORT.md", line=74,
             **{"from": "D_3 >= 1 on both footings", "to": "A5 = 5.41/(C_law/M_b) >= 1"}),
        dict(file="qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/FROZEN_CRITERIA.md", line=54),
        dict(file="closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md", line=36,
             **{"from": "G0b: the clock's own flow", "to": "of rule 6's charge"}),
    ]),
    issue=(
        "`D_3` is normalised by `C_law(R_3)`, so `D_3 >= 1` demands `Q = C_law(R_3)`, which the\n"
        "lane's own numbers put at `8.9683 M_b` canonical and `9.8998 M_b` alt inside `R_3`. The\n"
        "second clause demands the cosmic share `5.41 M_b`. The two differ by exactly\n"
        "`C_law(R_3)/share`: `8.9683/5.41 = 1.657726` canonical and `9.8998/5.41 = 1.829908` alt,\n"
        "equivalently `A5 = 5.41/(C_law/M_b) = 0.603236 / 0.546476 < 1`. So the frozen row, read as\n"
        "one requirement, is not one requirement: it conflates \"deliver the law's own halo\" with\n"
        "\"deliver the whole cosmic share\". The stricter clause is conservation-impossible before any\n"
        "action question (`QW5_FORMATION_NORM` A5; `QW5_ACTION_TERM` D2).\n"
        "\nSecond, the citation: the paired text exists only in `QW5_GATE_PATHS`'s row table, and that\n"
        "row's `record file` column points at `closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md`,\n"
        "which contains neither clause (no `D_3` string, no `5.41 x M_b`). The record's `D_3 >= 1`\n"
        "letter is in `QW4_G0B_FLUX`'s frozen K5; the share is in `astra_63_push/README.md` line 9 and\n"
        "the 12-10 decision. No `closure_2026_*` file prints both clauses in one sentence."),
    numbers=[
        dict(name="C_law(R_3)/share, canonical", expr="8.9683/5.41", stated="1.6577", rel_tol=5e-5,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_PACKAGE/REPORT.md", "8.9683"],
                     ["astra_63_push/README.md", "5.41"]]),
        dict(name="C_law(R_3)/share, alt", expr="9.8998/5.41", stated="1.8299", rel_tol=5e-5,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/REPORT.md", "9.8998"]]),
        dict(name="A5 = share/C_law(R_3), canonical", expr="5.41/8.9683", stated="0.603236", rel_tol=5e-6,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/REPORT.md", "0.603236"]]),
        dict(name="A5 = share/C_law(R_3), alt", expr="5.41/9.8998", stated="0.546476", rel_tol=5e-6,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/REPORT.md", "0.546476"]]),
    ],
    diff=dict(file="closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md", line=36,
              old_sub="of rule 6's charge",
              new_sub=("of rule 6's charge; the row's two clauses are NOT equivalent: `D_3 >= 1` needs "
                       "`C_law(R_3) = 8.9683 M_b` (can) / `9.8998` (alt) inside `R_3`, the share clause needs "
                       "`5.41 M_b`, ratio `1.6577x` / `1.8299x` (`A5 = 0.603236` / `0.546476`). Cite "
                       "`QW4_G0B_FLUX` K5 for the letter, not the 12-10 decision")),
    gate_word="none",
    gate_note=("None as drafted: the patch restates G0b's requirement and fixes its citation; it moves no\n"
               "word. G0b's word is moved only by the OWNER's target re-read (`QW5_PACKAGE` I10), which\n"
               "this dossier does not take."),
))

# --------------------------------------------------------------------------
ITEMS.append(dict(
    id="R2",
    title="The parent-aggregation convention is stated one way and used another",
    lane="QW5_PACKAGE", dep_file="qwen_4_push/AGENTS_2026_12_12/QW5_PACKAGE/DEPARTURES.md",
    dep_marker="## D3",
    subject="CLOSURE_SHEET: 'A parent row FAILS if any sub-row FAILS' vs its carried-row tally",
    quotes=quotes_of([
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_PACKAGE/DEPARTURES.md", lines=[41, 42, 43, 44, 45]),
        dict(file="closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md", line=29,
             **{"from": "A parent row FAILS", "to": "any sub-row FAILS."}),
        dict(file="closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md", lines=[57, 58]),
        dict(file="astra_63_push/README.md", line=9,
             **{"from": "Adopted Form B on each footing", "to": "1 scoped no-go."}),
    ]),
    issue=(
        "The sheet states one direction of aggregation only: a parent FAILS if any sub-row FAILS. It\n"
        "never states the other half (what a parent reads when a sub-row is CANNOT BE DECIDED and\n"
        "another is PASSES), and its tally then counts **parents**, each carried by one leaf\n"
        "(`G0b, G2, G10c, G11a, G13a`), leaving the CBD leaves `G11b`, `G13b-d` out of the count. The\n"
        "adopted tally in `astra_63_push/README.md` (`10 passes, 4 failures, 2 undecided and 1 scoped\n"
        "no-go`) is the carried-row count and matches convention A, not the sheet's stated rule.\n"
        "\nUnder convention A the tally is `10 + 5 + 2 = 17` (literal) or `10 + 4 + 2 + 1 = 17`\n"
        "(adopted, G0b a NO-GO); under convention B (every sub-row must pass) the three parents whose\n"
        "non-carried sub-rows are undecided (G10, G11, G13) read NOT DECIDED, giving `10 + 2 + 5 = 17`.\n"
        "The difference is exactly three rows. `QW5_PACKAGE` D3 computes both and finds the same\n"
        "3-row spread at its ceiling. The record must write the convention down; the dossier proposes\n"
        "the sentence, not the choice."),
    numbers=[
        dict(name="literal tally rows", expr="10+5+2", stated="17", rel_tol=0.0, tokens=[]),
        dict(name="adopted tally rows", expr="10+4+2+1", stated="17", rel_tol=0.0, tokens=[]),
        dict(name="convention-B tally rows", expr="10+2+5", stated="17", rel_tol=0.0, tokens=[]),
        dict(name="rows whose parent word depends on the unstated half (G10, G11, G13)", expr="3",
             stated="3", rel_tol=0.0,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_PACKAGE/DEPARTURES.md", "exactly three rows"]]),
    ],
    diff=dict(file="closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md", line=29,
              old_sub="A parent row FAILS if any sub-row FAILS.",
              new_sub=("A parent row FAILS if any sub-row FAILS; where a parent's sub-rows mix PASSES with "
                       "CANNOT BE DECIDED, the parent takes the word of the sub-row named as its carrier in the "
                       "tally (convention A). The alternative (B: every sub-row must pass) is printed beside "
                       "every tally.")),
    gate_word="none",
    gate_note="None: the patch states a convention. It re-reads no row and changes no word.",
))

# --------------------------------------------------------------------------
ITEMS.append(dict(
    id="R3",
    title="THEORY.md's printed shell term is the ENERGY integrand, not the Lagrangian",
    lane="QW5_ACTION_TERM", dep_file="qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/DEPARTURES.md",
    dep_marker="## D1",
    subject="the moving-clock shell term: printed bracket vs the Lagrangian that yields the printed law",
    quotes=quotes_of([
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/DEPARTURES.md", lines=[9, 10, 11]),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/DEPARTURES.md", lines=[13, 14, 15]),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/DEPARTURES.md",
             line=21, **{"from": "So the printed bracket", "to": "the opposite sign."}),
        dict(file="astra_63_push/THEORY.md", line=54,
             **{"from": "add the stationary F to", "to": "dλ"}),
        dict(file="astra_63_push/THEORY.md", line=52),
    ]),
    issue=(
        "The record prints the law `X_ττ = −(1+λ)/X² + W′(p(X))` and, ten lines later, tells the reader\n"
        "to add the stationary `F` to `∫[V²/2 − (1+λ)/X] dλ` and calls that a sign check by energy. The\n"
        "printed bracket is exactly the ENERGY of the Lagrangian `L = V²/2 + (1+λ)/X`:\n"
        "`E = V ∂L/∂V − L = V²/2 − (1+λ)/X`, and that `L`'s Euler–Lagrange equation is\n"
        "`X_ττ = −(1+λ)/X²` — the printed law. Read as a Lagrangian, the printed bracket gives\n"
        "`X_ττ = +(1+λ)/X²` (outward) and energy `V²/2 + (1+λ)/X`. So the law and the energy agree\n"
        "with each other and both require the **opposite sign** on the potential relative to the\n"
        "bracket as written. The lane's rendering `S = int dtau { F + int dlambda [Xdot²/2 − (1+λ)/X] }`\n"
        "is a transcription: `THEORY.md` prints the bracket as the energy term, not as an action.\n"
        "\nThe checker re-derives both statements numerically (RK4 on `X_ττ = −c/X²`, c = 1): the energy\n"
        "`V²/2 − c/X` is conserved along the law to the integration error, and the EL residual of\n"
        "`L = V²/2 − c/X` is `2c/X²`, not zero. No flux in `QW5_ACTION_TERM` depends on the sign; the\n"
        "repair is textual and belongs to the record's owner."),
    numbers=[],
    physics_check="lagrangian_sign",
    diff=dict(file="astra_63_push/THEORY.md", line=54,
              **{"from": "add the stationary F to", "to": "dλ"},
              new_sub=("add the stationary F to the ENERGY `E = ∫[V²/2 − (1+λ)/X] dλ` (the Lagrangian that "
                       "produces line 52's law is `L = V²/2 + (1+λ)/X`; as printed, the bracket is the energy "
                       "integrand, not the Lagrangian)")),
    gate_word="none",
    gate_note=("None: no number and no gate word depends on the sign (the sign enters the force only).\n"
               "The departure's cross-reference to `QW5_P_ELIM` D5 is NOT supported — see R14, which is\n"
               "CONTRADICTED: the `F[C,Q]` paragraph's EL already matches the printed radial equation."),
))

# --------------------------------------------------------------------------
ITEMS.append(dict(
    id="R4",
    title="QW5_G11A_WITNESS prints C_law_fold 0.104806 against its own JSON's 0.10619842",
    lane="QW5_ACTION_TERM", dep_file="qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/DEPARTURES.md",
    dep_marker="## D5",
    subject="a foreign-lane inconsistency in the fold's C_law/M_b",
    quotes=quotes_of([
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/DEPARTURES.md", lines=[55, 56, 57, 58]),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/REPORT.md", line=154),
    ]),
    issue=(
        "`QW5_G11A_WITNESS`'s REPORT prints `C_law/M_b` at `R_fold` as `0.104806` canonical /\n"
        "`2.356269` alt; the same lane's results JSON carries `0.10619842087960041` /\n"
        "`2.358562786957955` (field `C_law_fold`). The canonical relative difference is\n"
        "`1.32857e-2` (1.3%), the alt `9.7348e-4` (0.097%) — the lane's own text calls the alt\n"
        "difference 0.08%, which is a rounding slip in the departure, not in the data. The code path\n"
        "that produced the REPORT's 0.104806 is visible: `scripts/qw5gw_common.py` hard-codes\n"
        "`0.10480642219576335` while the member JSON is computed at `0.10619842087960041`, so the\n"
        "printed value is a stale constant, not a second measurement. Nothing in either lane's\n"
        "conclusion depends on it: both values are far below `5.41`, and the fold's measured fraction\n"
        "of `Q_req` is `0.0028 / 0.0022` either way."),
    numbers=[
        dict(name="canonical relative difference", expr="(0.10619842087960041-0.104806)/0.104806",
             stated="0.013286", rel_tol=5e-4,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/DEPARTURES.md", "1.3%"]],
             side="verified"),
        dict(name="alt relative difference (lane prints 0.08%)",
             expr="(2.358562786957955-2.356269)/2.356269", stated="0.0008", rel_tol=0.05,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/DEPARTURES.md", "0.08%"]],
             side="contradicted_side_claim"),
        dict(name="both values far below the share", expr="5.41/max(0.10619842087960041,2.358562786957955)",
             stated="2.29", rel_tol=1e-2, tokens=[]),
    ],
    diff=dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/REPORT.md", line=154,
              old_sub="0.104806 | 2.356269", new_sub="0.10619842 | 2.35856279"),
    gate_word="none",
    gate_note=("None: the row is descriptive and no gate consumes it (the lane's K2 pair turns on the sign\n"
               "and the surface, not the third decimal). Side-claim CONTRADICTED: 0.08% -> 0.097%."),
))

# --------------------------------------------------------------------------
ITEMS.append(dict(
    id="R5",
    title="The '+0.119' range is the alt maximum, and the G2 row's L* is 24 pc, not the adopted 25 pc",
    lane="QW5_G2_PATH", dep_file="qwen_4_push/AGENTS_2026_12_12/QW5_G2_PATH/DEPARTURES.md",
    dep_marker="## D5",
    subject="ARA7's prose range mixes footings; the G2 row carries C6's 24 pc screen",
    quotes=quotes_of([
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_G2_PATH/DEPARTURES.md", lines=[9, 10, 11, 12, 13]),
        dict(file="closure_2026_12_03/ARA7_mutation_search_two_readings/engine/RESULT_FULL_RUN.md", line=47),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_G2_PATH/DEPARTURES.md", lines=[31, 32, 33]),
        dict(file="closure_2026_12_08/FRZ1_record_freeze/FREEZE.md", line=64,
             **{"from": "gamma_v - 1 = 8.1e-6", "to": "(L* 24 pc)"}),
        dict(file="closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md", line=19,
             **{"from": "the adopted screen at", "to": "L* = 25 pc"}),
    ]),
    issue=(
        "Two record-text imprecisions, both adverse to nothing and both reported by the same lane.\n"
        "(a) `ARA7`'s prose says the 312 computed draws give `gamma_v - 1` between `-0.001` and\n"
        "`+0.119`. The `+0.119` is the **alt** maximum (`+0.1192`); the canonical maximum is\n"
        "`+0.0839`. Both are below their floors (`0.1614` can / `0.1917` alt), so no word moves, but\n"
        "the range as printed mixes footings — the one thing this record forbids.\n"
        "(b) `FREEZE.md`'s G2 row grades the prediction at `L* 24 pc` (C6's screen); the adopted\n"
        "completion is `L* = 25 pc` (`CLOSURE_SHEET` §1). At 25 pc the suppression is stronger, so\n"
        "`gamma_v - 1` is *smaller* than `8.1e-6` and the distance to the band is *larger*: the\n"
        "direction is adverse to form B and the word is unaffected. 25/24 = 1.041667."),
    numbers=[
        dict(name="alt max gamma_v - 1 (the printed +0.119)", expr="0.1192", stated="0.119", rel_tol=2e-3,
             tokens=[["closure_2026_12_03/ARA7_mutation_search_two_readings/engine/RESULT_FULL_RUN.md", "+0.119"]]),
        dict(name="canonical max gamma_v - 1 (not printed by ARA7)", expr="0.0839", stated="0.0839",
             rel_tol=1e-9,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_G2_PATH/DEPARTURES.md", "+0.0839 canonical"]]),
        dict(name="both maxima below the canonical floor", expr="0.1614/max(0.1192,0.0839)", stated="1.354",
             rel_tol=2e-3, tokens=[]),
        dict(name="adopted L* / row's L*", expr="25/24", stated="1.041667", rel_tol=1e-5, tokens=[]),
    ],
    diff=dict(file="closure_2026_12_03/ARA7_mutation_search_two_readings/engine/RESULT_FULL_RUN.md", line=47,
              **{"from": "give gamma_v - 1 between", "to": "+0.119"},
              new_sub=("give gamma_v - 1 between -0.001 and +0.0839 canonical / +0.119 alt")),
    diff2=dict(file="closure_2026_12_08/FRZ1_record_freeze/FREEZE.md", line=64,
               old_sub="at 20 kAU (L* 24 pc)",
               new_sub="at 20 kAU (L* 24 pc; the adopted screen is L* = 25 pc, QW5_G2_PATH D4)"),
    gate_word="none",
    gate_note=("None: G2's word is FAILS on both footings under either screen, and both maxima are below\n"
               "their floors. The ARA7 line is information; the G2 row is a regression grade."),
))

# --------------------------------------------------------------------------
ITEMS.append(dict(
    id="R6",
    title="LENS K4(v) at 30 kpc: REPORT 8.680050e-11 vs the capture's 4.910690e-11 (ratio 1.7675826)",
    lane="QW5_VERIFY_NUM", dep_file="qwen_4_push/AGENTS_2026_12_12/QW5_VERIFY_NUM/DEPARTURES.md",
    dep_marker="**D6.",
    subject="QW4_LENSING_HALF's canonical 30 kpc row is a uniform 1.7675826 rescale",
    quotes=quotes_of([
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_VERIFY_NUM/DEPARTURES.md", lines=[42, 43, 44]),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_VERIFY_NUM/VERIFY_REPORT.md", line=16,
             **{"from": "| F4 |", "to": "| DIFF |"}),
        dict(file="qwen_4_push/AGENTS_2026_12_11/QW4_LENSING_HALF/REPORT.md", line=228,
             **{"from": "| canonical |", "to": "7.00716698e+06"}),
        dict(file="qwen_4_push/AGENTS_2026_12_11/QW4_LENSING_HALF/qw4_lensing_num.out", line=119),
    ]),
    issue=(
        "The canonical 30 kpc row of `QW4_LENSING_HALF`'s table prints `4GDeltaSigma = 8.680050e-11`\n"
        "and `DeltaSigma = 1.55649834e+08`. Every committed state of that lane prints `4.910690e-11`\n"
        "and `88058024.422708`, and the lane's own capture `qw4_lensing_num.out:119` prints exactly\n"
        "that. The two differ by a uniform factor `1.7675826`:\n"
        "`8.680050/4.910690 = 1.7675826` and `1.55649834e8/8.80580244e7 = 1.7675826`. `QW5_DIFF_TRIAGE`\n"
        "classifies the row REAL (not stale): the implied `M_b = 1.767582582e11` or `R = 19.385 kpc`\n"
        "is not a documented state. The record correction is the row's old->new text; it is\n"
        "REPORT-only and the `1.7675826` reading is the owner's to apply or decline. The other five\n"
        "rows of the table match."),
    numbers=[
        dict(name="4G ratio", expr="8.680050/4.910690", stated="1.7675826", rel_tol=1e-7,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_VERIFY_NUM/VERIFY_REPORT.md", "1.7676"]]),
        dict(name="DeltaSigma ratio", expr="1.55649834e8/88058024.422708", stated="1.7675826", rel_tol=1e-7,
             tokens=[["qwen_4_push/AGENTS_2026_12_11/QW4_LENSING_HALF/REPORT.md", "1.55649834e+08"]]),
        dict(name="implied M_b factor", expr="1.7675826", stated="1.7675826", rel_tol=1e-9,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_DIFF_TRIAGE/corrections_results.json", "1.767582582e11"]]),
    ],
    diff=dict(file="qwen_4_push/AGENTS_2026_12_11/QW4_LENSING_HALF/REPORT.md", line=228,
              old_sub="4GDeltaSigma = 8.680050e-11 ; DeltaSigma = 1.55649834e+08",
              new_sub=("4GDeltaSigma = 4.910690e-11 ; DeltaSigma = 8.80580244e+07")),
    gate_word="none",
    gate_note=("None: the row is descriptive and no gate consumes it. The patch is REPORT-only; the\n"
               "1.7675826 rescale is the owner's correction, not this lane's."),
))

# --------------------------------------------------------------------------
ITEMS.append(dict(
    id="R7",
    title="O2's frozen weak-gradient identity is FALSE as stated: the inner-face flux is omitted",
    lane="QW5_S14B_TRACE", dep_file="qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/DEPARTURES.md",
    dep_marker="## D1",
    subject="HasWeakGradient on the free-inner-face domain",
    quotes=quotes_of([
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/FROZEN_CRITERIA.md", line=57),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/DEPARTURES.md", lines=[15, 16, 17]),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/DEPARTURES.md",
             line=26, **{"from": "hence a strictly positive flux", "to": "in direction"}),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/DEPARTURES.md", lines=[31, 32, 33]),
    ]),
    issue=(
        "The frozen identity `∫_Ω (J w) ∂_j φ = −∫_Ω (Gr w)_j φ` is the shell's integration by parts\n"
        "with the inner face of the annulus set to zero. On the free inner face that is false: for\n"
        "core `u, φ` the exact statement the lane proves is\n"
        "`∫_Ω u ∂_j φ = −∫_Ω ∂_j u φ − ∫_{closedBall 0 a} ∂_j (u φ)`, and the extra term is\n"
        "`∫_{sphere 0 a} u φ n_j dS` with `n = x/a`. For `a = 1, b = 2`, a nonnegative bump centred at\n"
        "a point `p` of the inner sphere with `p₁ > 0` makes it strictly positive in direction\n"
        "`j = 1`, so the frozen identity would force a positive number to be zero. The inner face is\n"
        "exactly the natural Neumann term of `QW4_S14B_DOMAIN` C6; radially symmetric pairs hide it,\n"
        "which is why the shell's radial model never showed the failure. `N2 HasWeakGradient` is\n"
        "withdrawn; the record's chain `chain_of_dense_form_domain` does not consume it."),
    numbers=[
        dict(name="inner face radius (witness)", expr="1", stated="1", rel_tol=0.0,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/DEPARTURES.md", "a = 1, b = 2"]]),
        dict(name="outer face radius (witness)", expr="2", stated="2", rel_tol=0.0, tokens=[]),
    ],
    diff=dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/FROZEN_CRITERIA.md", line=57,
              old_sub="−∫_Ω (Gr w)_j φ`",
              new_sub=("−∫_Ω (Gr w)_j φ − ∫_{S_a} w φ n_j dS` (the inner-face flux is the natural "
                       "Neumann term of QW4_S14B_DOMAIN C6)")),
    gate_word="none",
    gate_note=("None: O2 is a lane criterion, not a gate row; the record's chain consumes R1 (J injective,\n"
               "dense range), not the identity. Withdrawing the identity changes no word."),
))

# --------------------------------------------------------------------------
ITEMS.append(dict(
    id="R8",
    title="A4's eta = 10 zeros are REAL: QW5_J_FORM certifies one, correcting QW5_J_DERIVE's float-artifact reading",
    lane="QW5_J_FORM", prov_file="qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/REPORT.md", dep_file="qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/REPORT.md",
    dep_marker="## 6",
    subject="the interface determinant's zero at the A4 corner",
    quotes=quotes_of([
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/REPORT.md", line=20),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/REPORT.md", line=92,
             **{"from": "`s-hat* = 29996602832224953", "to": "`sigma_min(B) = 1.11e-17`"}),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/REPORT.md", lines=[165, 166]),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/REPORT.md", lines=[124, 125]),
    ]),
    issue=(
        "`QW5_J_DERIVE` read A4's `eta = 10` zeros as \"the same float artifact, not interface modes\"\n"
        "and issued `KL HOLDS` at that rung with a thinnest certified margin `2.189e-05`.\n"
        "`QW5_J_FORM` re-ran the question with a 60/100-digit determinant and a `sigma_min`\n"
        "bisection: at the record's own grid corner `(a, H_l, gamma, P0, A0, Q0, m_L, theta) =\n"
        "(2, 1/2, 1/2, 7/10, 3/10, 5/4, 0, 1)`, `e = 0, eta = 10`, the determinant has a certified\n"
        "zero at `s-hat* = 29996602832224953/500000000000000000 = 0.059993205664449906`, with\n"
        "`abs(Delta)/median = 1.61e-16` (the record's own zero rule fires) and `sigma_min = 1.11e-17`.\n"
        "The screen sees 0 zeros in 256 cells because the zero is `~1e-5` wide in `s-hat` and the\n"
        "record's confined minimiser step is `~4e-4`; the lane's M8 resolves it. A4's zeros are real;\n"
        "the artifact reading is not supported at the resolution the zero needs. This does not change\n"
        "A4's physics word; it corrects the *reading* of the zeros."),
    numbers=[
        dict(name="certified zero as a fraction", expr="29996602832224953/500000000000000000",
             stated="0.059993205664449906", rel_tol=1e-15,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/REPORT.md",
                      "29996602832224953"]],
             side="verified"),
        dict(name="A4's old value / certified margin (orders of magnitude)", expr="2.189e-05/2.6e-14",
             stated="8.4e8", rel_tol=5e-2,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/REPORT.md", "2.189e-05"]]),
        dict(name="sigma_min at the zero", expr="1.11e-17", stated="1.11e-17", rel_tol=1e-6,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/REPORT.md", "sigma_min(B) = 1.11e-17"]]),
    ],
    diff=dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/REPORT.md", lines=[165, 166],
              old_sub="is that A4's eta = 10 zeros are\nthe same float artifact, not interface modes.",
              new_sub=("is NOT supported at the resolution the zero needs: QW5_J_FORM certifies one of\n"
                       "A4's eta = 10 zeros exactly (s-hat* = 0.059993205664449906, |Delta|/median = 1.61e-16).")),
    gate_word="none",
    gate_note=("None: A4's word (`REPAIR TERM FOUND`, class J a NEW ASSUMPTION) is untouched; only the\n"
               "reading of the zeros changes. QW5_J_DERIVE's NO-GO stands on Q1, not on the zeros."),
))

# --------------------------------------------------------------------------
ITEMS.append(dict(
    id="R9",
    title="The record's l = 0 / l = 1 equations differ by a measured factor 3",
    lane="QW5_TC_SWITCH", prov_file="qwen_4_push/AGENTS_2026_12_12/QW5_TC_SWITCH/REPORT.md", dep_file="qwen_4_push/AGENTS_2026_12_12/QW5_TC_SWITCH/REPORT.md",
    dep_marker="## 4",
    subject="tight-coupling monopole -theta/3 + Phi' vs the hierarchy's -theta - Psi'",
    quotes=quotes_of([
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_TC_SWITCH/REPORT.md", lines=[20, 21, 22, 23]),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_TC_SWITCH/REPORT.md", lines=[151, 152, 153,
                                                                                  154, 155, 156, 157]),
        dict(file="qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/qw4_boltz_rhs.py", line=15),
        dict(file="qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/qw4_boltz_rhs.py", lines=[240, 241]),
    ]),
    issue=(
        "Measured on the same state at the same epoch, the tight-coupling monopole is\n"
        "`dTheta_0 = -theta/3 + Phi'` and the full hierarchy's is `dTheta_0 = -theta - Psi'`; the\n"
        "dipoles are `theta' = k² Theta_0 + k² Psi` vs `theta' = k²(Theta_0 - 2 Theta_2)/3 + k² Psi`.\n"
        "The `full/tc` ratio of `dTheta_0` is `3.18` at `tau_tc = 2`, `3.80` at 6 and `6.54` at 10 — it\n"
        "GROWS with the line, so it is not a truncation error (`O(k/Gamma)` must shrink). The\n"
        "dipole ratio runs `2.46 / 0.449 / 0.270` and changes sign at low k. The two forms are the\n"
        "record's own published equations, carried in `qw4_boltz_rhs.py` (comment line 240 and code\n"
        "line 241 for the tight phase; line 15 for the hierarchy), so the repair is record-level: no\n"
        "switch line, slip order or integrator removes a factor 3 in the equations. `tau_tc = 40-100`\n"
        "does not exist in this history (`tau'` peaks at `29.02/Mpc` at z = 8000)."),
    numbers=[
        dict(name="dTheta_0 full/tc at tau_tc = 2", expr="3.18", stated="3.18", rel_tol=1e-9,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_TC_SWITCH/REPORT.md", "3.18 at k = 0.05"]]),
        dict(name="dTheta_0 full/tc at tau_tc = 6", expr="3.80", stated="3.80", rel_tol=1e-9, tokens=[]),
        dict(name="dTheta_0 full/tc at tau_tc = 10", expr="6.54", stated="6.54", rel_tol=1e-9, tokens=[]),
        dict(name="factor in the Theta_0/theta coupling", expr="3", stated="3", rel_tol=0.0,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_TC_SWITCH/REPORT.md", "factor 3"]]),
        dict(name="tau' peak /Mpc", expr="29.02", stated="29.02", rel_tol=1e-9,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_TC_SWITCH/REPORT.md", "29.02"]]),
    ],
    diff=dict(file="qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/qw4_boltz_rhs.py", line=240,
              old_sub="    # delta_gamma = 4 Th_0 ; delta_gamma' = -(4/3) theta + 4 Phi'  -> Th_0' = -(1/3)theta + Phi'",
              new_sub=("    # RECORD-LEVEL TENSION (QW5_TC_SWITCH): this tight-coupling monopole is -theta/3 + Phi',\n"
                       "    # while the full hierarchy's (line 15) is -theta - Psi' -- a factor 3 in the Theta_0/theta\n"
                       "    # coupling. Reconcile the two published l=0 equations before the next CMB fit.")),
    gate_word="none",
    gate_note=("None as a text patch. A CODE change here would move CMB numbers (C1, L3, l_peak) and is\n"
               "outside this dossier; those are not gate words but they feed G14's fit, so the dossier\n"
               "proposes the comment only and names the code repair as the owner's physics decision."),
))

# --------------------------------------------------------------------------
ITEMS.append(dict(
    id="R10",
    title="The 'tangential contact' reading was wrong: the contacts are generic folds",
    lane="QW5_FORMATION_CONT", dep_file="qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/DEPARTURES.md",
    dep_marker="**D2 (",
    subject="QW4_FORMATION's contact characterisation",
    quotes=quotes_of([
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/DEPARTURES.md", lines=[14, 15, 16,
                                                                                          17, 18, 19,
                                                                                          20, 21]),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/REPORT.md", lines=[51, 52, 53,
                                                                                        54, 55]),
        dict(file="qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/REPORT.md", line=341,
             **{"from": "loses ordering by", "to": "before reaching any"}),
    ]),
    issue=(
        "`QW4_FORMATION` read the seven stops as a loss of single-stream ordering \"by tangential shell\n"
        "contact\". The re-run measures the closing velocity at the touching pair: `dV = -8.08e-3` on\n"
        "R1, 1.96% of the shell velocity, and over the last 200 steps with `dt > 1e-7` the log-log fit is\n"
        "`alpha = 1.000` with `R^2 = 1.000` on 7/7 runs — the Jacobian approaches zero LINEARLY with a\n"
        "constant closing velocity (`dV = -8.08e-3` on R1, 1.96% of the shell velocity). That is a\n"
        "generic fold (a caustic), not a grazing contact. The frozen C4 window saw `alpha = 0.008`\n"
        "only because it sat inside the adaptive-dt floor grind (544 steps at `dt <= 2e-8`); the\n"
        "frozen window is kept as the gate and reported FAIL, while the physics is printed beside it.\n"
        "The characterisation matters for the continuation: a fold is what admits a multi-stream\n"
        "continuation, a tangential kiss would not."),
    numbers=[
        dict(name="linear-approach slope alpha", expr="1.000", stated="1.000", rel_tol=1e-9,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/DEPARTURES.md", "alpha = 1.000"]]),
        dict(name="linear-approach R^2", expr="1.000", stated="1.000", rel_tol=1e-9,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/DEPARTURES.md", "R2 = 1.000"]]),
        dict(name="closing velocity dV on R1", expr="-8.08e-3", stated="-8.08e-3", rel_tol=1e-9,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/DEPARTURES.md", "-8.08e-3"]]),
        dict(name="dV as a fraction of the shell velocity", expr="1.96e-2", stated="1.96e-2", rel_tol=1e-6,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_CONT/DEPARTURES.md", "1.96%"]]),
    ],
    diff=dict(file="qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/REPORT.md", line=341,
              old_sub="loses ordering by tangential shell contact",
              new_sub=("loses ordering by a generic FOLD at the inner material edge (QW5_FORMATION_CONT: "
                       "alpha = 1.000, R^2 = 1.000, dV = -8.08e-3 = 1.96% of the shell velocity; the "
                       "'tangential' reading is corrected)")),
    gate_word="none",
    gate_note=("None: the record's stop and its word (SHELL_CROSSING, tau* resolution-dependent) are\n"
               "unchanged; only the contact's characterisation is corrected."),
))

# --------------------------------------------------------------------------
ITEMS.append(dict(
    id="R11",
    title="Node-centred convergence is REFUTED; only the edge family has a limit",
    lane="QW5_FORMATION_TAU", prov_file="qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/REPORT.md", dep_file="qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/REPORT.md",
    dep_marker="## 10",
    subject="tau* under the record's node-centred labels",
    quotes=quotes_of([
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/REPORT.md", lines=[335, 336, 337, 338,
                                                                                      339, 340]),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/REPORT.md", line=225),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/REPORT.md", lines=[328, 329, 330, 331]),
        dict(file="qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/REPORT.md", line=21,
             **{"from": "single-stream ordering at", "to": "= 134.4199"}),
    ]),
    issue=(
        "The record's device (2400-shell S-cos) and the wave-4/5 status rows quote `tau* = 134.4199`\n"
        "(node family, N = 240) as a fold time. The ladder shows the node and cell families admit NO\n"
        "accepted finite limit: take the L1 numbers at face value and `node/cell/edge =\n"
        "347.96 / 244.96 / 210.18` canonical (`401.12 / 282.39 / 242.30` alt), `max/min = 1.66`\n"
        "against a 5% agreement rule; the L1 leave-one-out spread is 1464% (node) and 33% (cell).\n"
        "Only the edge family (continuum inner boundary) converges: `T = 210.1824 ± 0.2422` canonical\n"
        "and `242.2951 ± 0.2792` alt, law `T + 2.4391 D^0.8050` (R² 0.999581) / `T + 2.8112\n"
        "D^0.8050` (R² 0.999582). `QW4_FORMATION`'s own line already says the continuum limit of tau*\n"
        "is NOT established, so the correction is a qualification of every unqualified print of\n"
        "`134.4199`, not a new physics claim."),
    numbers=[
        dict(name="node/cell/edge max/min, canonical", expr="347.96/210.18", stated="1.66", rel_tol=5e-3,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/REPORT.md", "347.96 / cell 244.96 / edge 210.18"]]),
        dict(name="node/cell/edge max/min, alt", expr="401.12/242.30", stated="1.66", rel_tol=5e-3,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/REPORT.md", "401.12 / 282.39 / 242.30"]]),
        dict(name="edge limit, canonical", expr="210.1824", stated="210.1824", rel_tol=1e-9,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_TAU/REPORT.md", "210.1824"]]),
        dict(name="edge limit, alt", expr="242.2951", stated="242.2951", rel_tol=1e-9, tokens=[]),
    ],
    diff=dict(file="qwen_4_push/AGENTS_2026_12_11/QW4_FORMATION/REPORT.md", line=21,
              old_sub="single-stream ordering at tau* = 134.4199",
              new_sub=("single-stream ordering at tau* = 134.4199 (node family, N = 240; NOT a converged "
                       "physical value: QW5_FORMATION_TAU gives node/cell/edge 347.96/244.96/210.18, max/min "
                       "1.66; the edge-family limit is 210.1824 ± 0.2422 / 242.2951 ± 0.2792)")),
    gate_word="none",
    gate_note=("None: no gate consumes tau* (G0b's D_3 comes from the record's 2400-shell device, not from\n"
               "this lane). The lane's word is OPEN, and this dossier does not change it."),
))

# --------------------------------------------------------------------------
ITEMS.append(dict(
    id="R12",
    title="The frozen clause count (4) is exceeded (6), and E4 is a discretization residual",
    lane="QW5_SHORTTIME", dep_file="qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/DEPARTURES.md",
    dep_marker="## D3",
    subject="FROZEN R2's four-clause limit and FROZEN N5's E4 sub-item",
    quotes=quotes_of([
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/DEPARTURES.md", lines=[43, 44, 45, 46,
                                                                                      47, 48, 49]),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/FROZEN_CRITERIA.md", lines=[60, 61, 62]),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/DEPARTURES.md", lines=[62, 63, 64, 65,
                                                                                      66, 67, 68, 69, 70]),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/FROZEN_CRITERIA.md", line=104),
    ]),
    issue=(
        "Two frozen sub-clauses FAIL as written, both reported by the lane and both a criteria repair,\n"
        "not a physics result. (a) `R2` allowed \"at most 4\" clauses in the hypothesis bundle; the\n"
        "proved `MethodOfLines` bundle has **six** `(H1)-(H6)`, and two of them (`H1` a space\n"
        "construction, `H5` tau-continuity) are outside `R2`'s three allowed kinds. (b) `N5` put a\n"
        "`1e-6` threshold on the scaled E4 residual; measured `44.8` at the frozen two-point carrier,\n"
        "falling `44.8 -> 29.9 -> 17.4 -> 9.45 -> 4.92` as `n = 1000 -> 16000` (`h = 0.379 -> 0.024`).\n"
        "The refinement ratio `9.11` over `15.79x` refinement is order `0.795`, i.e. an `O(h)`\n"
        "truncation residual of the stiff carrier `exp(sqrt(k)(u2-u1)) ~ 1e5`, not a tau-defect: E1 and\n"
        "E2 sit at `6.2e-11` and `1.1e-7`. The lane keeps both frozen thresholds and reports FAIL;\n"
        "the dossier proposes raising the clause count to six and grading E4 as a convergence\n"
        "residual."),
    numbers=[
        dict(name="clauses proved vs frozen", expr="6-4", stated="2", rel_tol=0.0,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/DEPARTURES.md", "has **six** clauses"]]),
        dict(name="E4 residual at the frozen carrier", expr="44.8", stated="44.8", rel_tol=1e-9,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/DEPARTURES.md", "44.8"]]),
        dict(name="E4 residual at n = 16000", expr="4.92", stated="4.92", rel_tol=1e-9,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/DEPARTURES.md", "4.92"]]),
        dict(name="refinement drop", expr="44.8/4.92", stated="9.11", rel_tol=5e-3, tokens=[]),
        dict(name="observed order", expr="log(44.8/4.92)/log(0.379/0.024)", stated="0.795", rel_tol=1e-2,
             tokens=[]),
    ],
    diff=dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_SHORTTIME/FROZEN_CRITERIA.md", line=60,
              old_sub="the number of clauses of H is at most 4",
              new_sub=("the number of clauses of H is at most 6 (H1-H6 as printed; at 4 the row FAILS as "
                       "frozen)")),
    gate_word="none",
    gate_note=("None: the lane's word is `REDUCED TO A STANDARD PDE THEOREM` on its own scope, with the two\n"
               "frozen FAILs printed; the patch changes the criteria text, not a gate row."),
))

# --------------------------------------------------------------------------
ITEMS.append(dict(
    id="R13",
    title="The printed LocalMovingContinuation carries +2 C_u/u; the refined constraint is -2 C_u/u",
    lane="QW5_CHAIN5", dep_file="qwen_4_push/AGENTS_2026_12_12/QW5_CHAIN5/DEPARTURES.md",
    dep_marker="## D1",
    subject="a transcription sign flip in CERT_MOTION's printed def",
    quotes=quotes_of([
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_CHAIN5/DEPARTURES.md", lines=[11, 12, 13, 14, 15, 16, 17]),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_CERT_MOTION/REPORT.md", line=250),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_CHAIN5/DEPARTURES.md", lines=[26, 27, 28]),
        dict(file="astra_63_push/THEORY.md", line=20),
    ]),
    issue=(
        "`QW5_CERT_MOTION` section 5 printed (and its Lean module carries)\n"
        "`deriv (deriv (C tau)) u + 2 * deriv (C tau) u / u = -eta^2 (Q-C)/(1-|p|)`. THEORY.md's M4 is\n"
        "`C_rr - 2 C_r/r = -mu^2 (Q-C)/(1-|p|)`, which in `u = r/r_M` is `C_uu - 2 C_u/u = ...`; and\n"
        "`Bridge.lean`'s s-form H3 is `C_ss + 2 C_s/(1-s) = ...`, which maps to the MINUS form under\n"
        "`s = 1 - u` (`C_ss = C_uu`, `C_s = -C_u`, `1-s = u`). So the printed `+2` is the s-form's `+2`\n"
        "with the transcription sign flipped. The lane proves both ways: on the cubic\n"
        "zero-polarization family `C = Q = A + B u^3` the refined residual is `0` and the printed\n"
        "residual is `12 B u` (nonzero for `B, u != 0`). Every theorem of the lane uses the refined\n"
        "form; twin T2 restores the printed sign and fails. This is a text fix in a lane file, not a\n"
        "physics change."),
    numbers=[
        dict(name="printed residual on C = Q = A + B u^3, coefficient", expr="12", stated="12", rel_tol=0.0,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_CHAIN5/DEPARTURES.md", "12 B u"]]),
        dict(name="refined residual on the same family", expr="0", stated="0", rel_tol=0.0, tokens=[]),
        dict(name="sign in the refined u-form", expr="-2", stated="-2", rel_tol=0.0,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_CHAIN5/DEPARTURES.md", "C_uu - 2 C_u/u"]]),
    ],
    diff=dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_CERT_MOTION/REPORT.md", line=250,
              old_sub="deriv (deriv (C tau)) u + 2 * deriv (C tau) u / u",
              new_sub="deriv (deriv (C tau)) u - 2 * deriv (C tau) u / u"),
    diff2=dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_CERT_MOTION/QW5CertMotion.lean", line=167,
               old_sub="deriv (deriv (C τ)) u + 2 * deriv (C τ) u / u",
               new_sub="deriv (deriv (C τ)) u - 2 * deriv (C τ) u / u"),
    gate_word="none",
    gate_note=("None: the certificate's theorems already use the refined form, so the printed text is the\n"
               "only thing wrong; no word and no certificate moves."),
))

# --------------------------------------------------------------------------
ITEMS.append(dict(
    id="R14",
    title="QW5_P_ELIM D5's THEORY.md sign correction is CONTRADICTED: the printed F[C,Q] is already consistent",
    lane="QW5_P_ELIM", dep_file="qwen_4_push/AGENTS_2026_12_12/QW5_P_ELIM/DEPARTURES.md",
    dep_marker="## D5",
    subject="the F[C,Q] paragraph's Euler equation",
    quotes=quotes_of([
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_P_ELIM/DEPARTURES.md", lines=[54, 55, 56, 57, 58, 59, 60, 61]),
        dict(file="astra_63_push/THEORY.md", line=45),
        dict(file="astra_63_push/THEORY.md", line=48,
             **{"from": "The Euler equation is exactly", "to": "radial equation above."}),
        dict(file="astra_63_push/THEORY.md", line=20),
    ]),
    issue=(
        "`QW5_P_ELIM` D5 says the printed `F[C,Q] = ∫[(∂C)²/(2 eta² x²) + x² W((Q-C)/x²)]dx` has Euler\n"
        "equation `C_xx - 2 C_x/x = +eta² x² W'(p)` and therefore differs by an overall sign from the\n"
        "printed radial equation `C_rr - 2 C_r/r = -mu² (Q-C)/(1-|p|)`.\n"
        "\nThe computed EL is the OPPOSITE: with `p = (Q-C)/x²`, `∂L/∂C = x² W'(p)·(-1/x²) = -W'(p)`,\n"
        "so `∂L/∂C - d/dx ∂L/∂C_x = 0` gives `C_xx - 2 C_x/x = -eta² x² W'(p)`, which is exactly the\n"
        "printed radial equation (with `eta = mu r_M`). The checker re-derives this numerically on a\n"
        "smooth test pair (finite differences, `eta = 1`): the residual of the printed EL equals\n"
        "`-eta² x² W'` to the discretisation error. So the record's paragraph is internally\n"
        "consistent and `QW5_P_ELIM` D5 **must not be applied**. The lane's own result does not use\n"
        "the paragraph (its signed law comes from the charge current and its force law from EL_P), so\n"
        "nothing in that lane is affected. This is the one roster item whose departure text is\n"
        "wrong."),
    numbers=[],
    physics_check="pf_el_sign",
    diff=dict(file="astra_63_push/THEORY.md", line=48,
              old_sub="The Euler equation is exactly the radial equation above.",
              new_sub=("The Euler equation is exactly the radial equation above: C_xx - 2 C_x/x = "
                       "-eta^2 x^2 W'(p), sign included (recomputed; no sign change needed).")),
    gate_word="none",
    word="CONTRADICTED",
    gate_note=("None, and none should be drafted from D5: applying it would introduce a spurious sign\n"
               "error into the record. The dossier's proposal is to DECLINE D5 and add the sign to the\n"
               "sentence so the next reader does not repeat the mistake."),
))

# --------------------------------------------------------------------------
ITEMS.append(dict(
    id="R15",
    title="The frozen L1(b) line is miscalibrated and L1(c) is ill-posed at the frozen k",
    lane="QW5_BOLTZ2", dep_file="qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/DEPARTURES.md",
    dep_marker="## D6",
    subject="two CMB rows graded FAIL against lines a correct code cannot meet",
    quotes=quotes_of([
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/DEPARTURES.md", lines=[71, 72, 73, 74,
                                                                                      75, 76, 77, 78, 79]),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/DEPARTURES.md", lines=[85, 86, 87, 88, 89]),
        dict(file="qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/REPORT.md", lines=[16, 17]),
        dict(file="qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/DEPARTURES.md", line=50),
    ]),
    issue=(
        "(a) `L1(b)` compares the mean `D_l(2..10)` with the pure Sachs-Wolfe value `A_s T_0²`. A full\n"
        "line-of-sight spectrum also carries early and late ISW and Doppler, which add coherently at\n"
        "low l. Measured on CAMB at the same parameters: CAMB's own mean is `8.42x` the frozen line\n"
        "(`7.4x` with QW4's `T_0 = -0.239`), i.e. `917 muK²` against `109 muK²`. The record's own\n"
        "reference code fails the line by a factor 8, so the line cannot test a correct full code:\n"
        "grade NO VERDICT (the lane does) and replace it with the informative low-l comparison\n"
        "(`2.022x` at l = 2, `2.344x` at l = 10 against CAMB).\n"
        "(b) `L1(c)` freezes `k = 1e-3` and `3e-3 /Mpc` with `eta_hc = 1/k`, i.e. `1000` and `333` Mpc,\n"
        "while `eta_rec = 280.2` Mpc: both modes are still superhorizon at recombination, so the\n"
        "frozen ratio compares after-recombination with at-recombination, not horizon crossing with\n"
        "recombination. The frozen numbers are printed as frozen (`|ratio-1| = 28.03` and `0.364` ->\n"
        "FAIL); the physically meaningful window `k eta = 0.3 -> 1.0` still fails at 104% at\n"
        "`k = 1e-3`, which is a real defect named as an open step."),
    numbers=[
        dict(name="CAMB's own SW plateau over the frozen line", expr="8.42", stated="8.42", rel_tol=1e-9,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/DEPARTURES.md", "8.42x"]]),
        dict(name="CAMB's own plateau, muK^2", expr="917", stated="917", rel_tol=1e-9,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/DEPARTURES.md", "917 muK^2"]]),
        dict(name="frozen line, muK^2", expr="109", stated="109", rel_tol=1e-9,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/DEPARTURES.md", "109 muK^2"]]),
        dict(name="eta_hc at k = 1e-3 [Mpc]", expr="1/1e-3", stated="1000", rel_tol=1e-9,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/DEPARTURES.md", "1000"]]),
        dict(name="eta_hc at k = 3e-3 [Mpc]", expr="1/3e-3", stated="333", rel_tol=2e-3, tokens=[]),
        dict(name="eta_rec [Mpc]", expr="280.2", stated="280.2", rel_tol=1e-9,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/DEPARTURES.md", "280.2"]]),
    ],
    diff=dict(file="qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/REPORT.md", line=17,
              old_sub="a ratio of **76.7** against a 25 % line",
              new_sub=("a ratio of **76.7** against a 25 % line; the LINE is miscalibrated (QW5_BOLTZ2 D6: "
                       "CAMB's own mean D_l(2..10) is 8.42x the same line) -> grade NO VERDICT")),
    diff2=dict(file="qwen_4_push/AGENTS_2026_12_11/QW4_BOLTZ/DEPARTURES.md", line=50,
               old_sub="L1(c) is NOT EVALUATED, not PASS.",
               new_sub=("L1(c) is ILL-POSED as frozen: at the frozen k both modes are still superhorizon at "
                        "recombination (eta_hc = 1000 / 333 Mpc vs eta_rec = 280.2 Mpc; QW5_BOLTZ2 D7). Grade "
                        "NO VERDICT on the frozen ratio and test the k eta = 0.3 -> 1.0 window instead.")),
    gate_word="none",
    gate_note=("None: G14 is PASSES by construction (5.41 fitted to the CMB) and neither row carries a gate.\n"
               "The two rows are the record's C_l breakdown, not a gate word."),
))

# --------------------------------------------------------------------------
ITEMS.append(dict(
    id="R16",
    title="There is no 2400-shell device surface at log M_b = 10.75; the benchmark is interpolated",
    lane="QW5_G0B_POST", dep_file="qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/DEPARTURES.md",
    dep_marker="**D5",
    subject="the G0b benchmark cell",
    quotes=quotes_of([
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/DEPARTURES.md", lines=[46, 47, 48, 49, 50]),
        dict(file="qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/FROZEN_CRITERIA.md", lines=[86, 87, 88]),
        dict(file="qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/DEPARTURES.md", lines=[54, 55, 56, 57]),
    ]),
    issue=(
        "The record's device grid is `log M_b = 9 / 10.45 / 11.5` only; the G0b benchmark is\n"
        "`log M_b = 10.75, z = 0.3`, which is a bilinear interpolation of the S-cos ledger, not a run.\n"
        "So every `D_3` quoted at 10.75 is an interpolated reading, and the interpolation floor is\n"
        "`3.1e-4` absolute (`0.4%` relative at 10.45, because `R_3(t)` is linearly interpolated between\n"
        "the 0.02 Gyr outputs). The lane withdrew the direct 10.75 runs rather than invent a surface;\n"
        "the benchmark value `0.08570 / 0.07770` is the same bilinear interpolation QW4 used. Any\n"
        "future row that quotes a device number \"at 10.75\" must say \"interpolated\", and a direct run\n"
        "requires a new 2400-shell S-cos run at that mass."),
    numbers=[
        dict(name="benchmark mass between grid nodes [dex]", expr="10.75-10.45", stated="0.30", rel_tol=1e-9,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/DEPARTURES.md", "10.45 / 11.5"]]),
        dict(name="interpolation floor at 10.45 [absolute]", expr="3.1e-4", stated="3.1e-4", rel_tol=1e-9,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/DEPARTURES.md", "3.1e-4"]]),
        dict(name="interpolation floor [relative]", expr="0.4e-2", stated="0.4e-2", rel_tol=1e-9,
             tokens=[["qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/DEPARTURES.md", "0.4 %"]]),
    ],
    diff=dict(file="qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/FROZEN_CRITERIA.md", lines=[87, 88],
              old_sub="(bilinear interpolation of the\n  S-cos ledger in `log M_b` and `z`)",
              new_sub=("(bilinear interpolation of the\n  S-cos ledger in `log M_b` and `z`; there is NO "
                       "2400-shell run at 10.75: the device grid is 9 / 10.45 / 11.5; the interpolation floor "
                       "is 3.1e-4 absolute)")),
    gate_word="none",
    gate_note=("None: the benchmark value and G0b's word are unchanged; the patch says the number is\n"
               "interpolated and names the floor."),
))


def main():
    # every item must carry the six mandatory fields and a resolvable departure marker
    ids = set()
    for it in ITEMS:
        if it["id"] in ids:
            raise SystemExit("duplicate id %s" % it["id"])
        ids.add(it["id"])
        if it["dep_marker"] not in rd(it["dep_file"]):
            raise SystemExit("%s: marker %r not in %s" % (it["id"], it["dep_marker"], it["dep_file"]))
        for d in ("diff", "diff2"):
            if d in it:
                spec = it[d]
                if "lines" in spec:
                    ls = lines(spec["file"])
                    line = "\n".join(ls[spec["lines"][0] - 1:spec["lines"][-1]])
                else:
                    line = grab(spec["file"], spec["line"])
                if "from" in spec:
                    old_text = take(spec["file"], spec["line"], spec["from"], spec["to"])
                else:
                    old_text = spec["old_sub"]
                if old_text not in line:
                    raise SystemExit("%s %s: old text not in %s" % (it["id"], d, spec["file"]))
                spec["old_line"] = line
                spec["old_text"] = old_text
                spec["new_line"] = line.replace(old_text, spec["new_sub"], 1)
        lab = it["dep_marker"].strip("#* ():.").strip()
        if it["id"] in ("R8", "R9", "R11"):
            lab = "\u00a7" + lab + " (REPORT)"
        it["dep_label"] = lab
        del it["dep_file"]
    out = {"lane": "QW5_RECORD_FIXES", "wave": "2026-12-12", "roster_size": len(ITEMS),
           "termination": TERM, "items": ITEMS}
    path = os.path.join(LANE, "corrections_items.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)
        f.write("\n")
    print("QW5_RECORD_FIXES build: %d items -> corrections_items.json" % len(ITEMS))
    for it in ITEMS:
        print("  %-4s %-22s %-14s quotes=%d numbers=%d" %
              (it["id"], it["lane"], it["dep_marker"], len(it["quotes"]), len(it["numbers"])))
    print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
          "adopts nothing; changes no gate word.")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
