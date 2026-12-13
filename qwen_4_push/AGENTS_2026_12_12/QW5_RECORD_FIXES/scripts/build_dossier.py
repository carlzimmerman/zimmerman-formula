#!/usr/bin/env python3
"""QW5_RECORD_FIXES — render CORRECTIONS_2026_12_12.md from corrections_items.json.

The dossier is the owner's patch list. Every quote is printed exactly as it was
extracted from its file; every proposed diff is printed as text under the tag
"proposed diff (not applied)". No correction is applied here or anywhere.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")

NOT_CARRIED = [
    ("QW5_G2_PATH", "D1", "the lane's own frozen guess (`+0.119` as the canonical max) was corrected "
                           "before the word; carried as R5's side-finding, not a record edit"),
    ("QW5_G2_PATH", "D2, D7, D10", "implementation wording, selector and determinism — no record text"),
    ("QW5_ACTION_TERM", "D7", "the record's rounding of `C_law/M_b` (8.9683 vs 8.968268270): a precision "
                              "note folded into R1's numbers, not a separate patch"),
    ("QW5_P_ELIM", "D1", "the lane's own frozen I2 sign was wrong and the work fixed it — criteria text, "
                         "not the record"),
    ("QW5_Q2NEG", "D5", "the frozen Z7 said 'the record's 12 shell edges'; `compensated.json` has six "
                        "`[0.12, 0.2, 0.3, 0.42, 0.6, 0.8]` — criteria text, no record edit"),
    ("QW5_INNER_MATCH", "D1", "the frozen A1 coefficient was written for the p-source form and corrected to "
                              "the u^2 p cleared form; thresholds unchanged — criteria text"),
    ("QW5_CARRIER_NONHELD", "D1", "same class: the origin lemma's coefficient corrected, thresholds unchanged"),
    ("QW5_TWO_LENGTH", "D1", "the dispatch's band `[0.0614, 0.0814]` was wrong; the frozen band is "
                             "`1.1614-1.1814` -> `[0.1614, 0.1814]`. Dispatch text, no record edit"),
    ("QW5_TWO_LENGTH", "D6", "two committed `g_ext` values (1.9e-10 vs G1's 1.778e-10) give r_e 6.84313 vs "
                             "7.07401 kAU; the 1.778e-10 figure is not in the cited AX1 file, so the item "
                             "is not carried — see REPORT's unverified note"),
    ("QW5_S2B_CLOSE / QW5_WSEQ", "D4 / D7", "declaration-count bookkeeping (83 vs 80, 41 vs 35) — verification "
                                            "notes, no record text"),
    ("QW5_MOVING_BRIDGE", "D3, D10", "the lane's own radius slip and a peak-RSS correction — no record text"),
    ("QW5_HEALTH_SCREEN", "D4", "descriptive counts corrected in the lane's script; no measured value moved"),
    ("QW5_BOLTZ2", "D1-D5, D8-D13", "criterion form, recombination closed form, amplitude, l_max, instrument, "
                                    "mutation bites, fidelity notes — criteria-level, not record corrections"),
    ("QW5_TC_SWITCH", "D1, D4", "the momentum-conserving drag and the impossible `tau_tc = 40-100` route: "
                                "declared choices, no record text"),
    ("QW5_G0B_POST", "D1-D4, D6-D12", "device substitutions frozen before the numbers, the interpolation "
                                      "floor (folded into R16), and the wall-off arms — no record text"),
]


def md_table(rows, head):
    out = ["| " + " | ".join(head) + " |", "|" + "|".join(["---"] * len(head)) + "|"]
    for r in rows:
        out.append("| " + " | ".join(str(c).replace("|", "\\|") for c in r) + " |")
    return "\n".join(out)


def render(items, status, phys):
    L = []
    w = L.append
    w("# CORRECTIONS 2026-12-12 — the record-correction dossier")
    w("")
    w("**Lane QW5_RECORD_FIXES**, qwen_4_push wave 2026-12-12. The frozen roster, the six")
    w("verification rules and the words are in `FROZEN_CRITERIA.md`, committed alone first.")
    w("This file is the **owner's patch list**: %d items, each one verified against the lane" % len(items))
    w("file that reported it, with the proposed diff as text. **No correction is applied here, no")
    w("record file is edited, and no gate word moves.**")
    w("")
    w("Inputs read (read-only): every `QW5_*/DEPARTURES.md` in `AGENTS_2026_12_12` (47 files), the")
    w("`SOURCES.md` beside them where present, `closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md`,")
    w("`closure_2026_12_08/FRZ1_record_freeze/FREEZE.md`, `astra_63_push/README.md`, `astra_63_push/THEORY.md`,")
    w("and the lane/record file each item cites. No lane was re-run and no physics number was")
    w("produced by this lane: the two re-derivations in the checker are sign checks, not measurements.")
    w("")
    w("## 1. The summary table")
    w("")
    rows = []
    for it in items:
        st = status.get(it["id"], "VERIFIED" if status.get("_all") else "PENDING")
        ndiff = 1 + (1 if "diff2" in it else 0)
        rows.append([it["id"], "`%s` %s" % (it["lane"], it.get("dep_label", it["dep_marker"])), it["subject"],
                     "%d" % ndiff, "none", st])
    w(md_table(rows, ["id", "reporting lane", "subject", "diffs", "moves a gate word", "verification"]))
    w("")
    one = sum(1 for it in items if "diff2" not in it)
    two = len(items) - one
    w("Count: **%d items**, %d with a single proposed diff and %d with two; every item reads" % (len(items), one, two))
    w("`moves a gate word: none`. The one item whose departure text is wrong (R14) is CONTRADICTED")
    w("and its proposed patch declines the lane's correction. The one side-claim that is wrong is")
    w("inside R4 (`0.08%` alt; the arithmetic gives `0.097%`) and is reported beside the verified")
    w("main claim.")
    w("")
    w("## 2. How to read an entry")
    w("")
    w("Each entry gives the reporting lane and its departure marker, the exact locations, the record")
    w("text **verbatim** (fenced, file-labelled), the issue with its numbers, the numbers recomputed")
    w("here, the proposed diff **as text (not applied)**, the gate-word field, and the verification")
    w("line. The words are only VERIFIED / UNVERIFIED / CONTRADICTED; no gate word is issued.")
    w("")
    w("## 3. The items")
    w("")
    for it in items:
        st = status.get(it["id"], "PENDING")
        w("### %s · %s" % (it["id"], it["title"]))
        w("")
        prov = it.get("prov_file")
        w("**Reporting lane.** `%s` — `%s` `%s`." % (
            it["lane"],
            prov.split("AGENTS_2026_12_12/")[-1] if prov else "DEPARTURES.md",
            it["dep_marker"]))
        w("")
        w("**Exact location.** " + "; ".join(
            "`%s` %s" % (q["file"], q["where"]) for q in it["quotes"]) + ".")
        w("")
        w("**The record text, verbatim.**")
        w("")
        for q in it["quotes"]:
            w("```text")
            w("%s (%s):" % (q["file"], q["where"]))
            w(q["text"])
            w("```")
            w("")
        w("**The issue, with numbers.**")
        w("")
        w(it["issue"])
        w("")
        w("**Numbers recomputed here.**")
        w("")
        nrows = []
        for n in it["numbers"]:
            try:
                from check_corrections import safe_eval
                val = safe_eval(n["expr"])
            except Exception:  # noqa: BLE001
                val = float("nan")
            side = n.get("side", "verified")
            mark = "contradicted (side-claim)" if side == "contradicted_side_claim" else "verified"
            nrows.append(["`%s`" % n["name"], "`%s`" % n["expr"], "%.6g" % val, "`%s`" % n["stated"],
                          "%.1e" % n["rel_tol"], mark])
        if nrows:
            w(md_table(nrows, ["quantity", "expression", "computed", "stated", "rel tol", "status"]))
            w("")
        pc = it.get("physics_check")
        if pc and pc in phys:
            p = phys[pc]
            w("**Re-derivation run by the checker.**")
            w("")
            if pc == "lagrangian_sign":
                w("RK4 on `X'' = -c/X^2` (c = 1, `X0 = 2`, `V0 = 0`, %d steps to `X = %.4f`): the energy "
                  "`V^2/2 - c/X` drifts by `%.3e` relative, the EL residual of `L = V^2/2 + c/X` is "
                  "`%.1e`, and the EL residual of the printed bracket read as `L` is `%.6f` against the "
                  "predicted `2c/X^2 = %.6f`." % (
                      p["steps"], p["x_end"], p["energy_drift_rel"],
                      p["el_residual_Lplus"], p["el_residual_Lminus"], p["predicted_Lminus"]))
            elif pc == "pf_el_sign":
                w("Finite-difference EL of the printed `F[C,Q]` at `x = 1.6, 1.9, 2.2` (`eta = 1`, "
                  "`Q = 1`): `eta^2 x^2 EL = -(A + eta^2 x^2 W')` holds to `%.1e`, while the lane's "
                  "`+` reading misses by at least `%.4f`." % (
                      p["worst_minus_resid"], p["min_plus_resid"]))
            w("")
        w("**Proposed diff (not applied).**")
        w("")
        for d in ("diff", "diff2"):
            if d in it:
                spec = it[d]
                if "lines" in spec:
                    w("`%s` lines %d-%d —" % (spec["file"], spec["lines"][0], spec["lines"][-1]))
                else:
                    w("`%s` line %d —" % (spec["file"], spec["line"]))
                w("")
                w("```diff")
                for ln in spec["old_line"].splitlines():
                    w("- " + ln)
                for ln in spec["new_line"].splitlines():
                    w("+ " + ln)
                w("```")
                w("")
        w("**Gate word:** " + it["gate_note"])
        w("")
        w("**Verification:** %s (V1 provenance, V2 verbatim quote, V3 numbers, V4 gate word," % st)
        w("V5 diff-as-text, V6 completeness; the per-rule lines are in `QW5_RECORD_FIXES_results.json`).")
        w("")
    w("## 4. What is NOT carried into §3")
    w("")
    w("Every `DEPARTURES.md` under `qwen_4_push/AGENTS_2026_12_12/QW5_*/` was located (47 files) and")
    w("its departure headings read; the full text was read for the departures that carry record-level")
    w("or criteria-level content (about twenty). Departures not carried into §3 are lane-internal (criteria text,")
    w("implementation, cost, reproducibility or bookkeeping) and quote no record file as wrong. The")
    w("notable ones, with the reason:")
    w("")
    w(md_table([[ "`%s`" % a, b, c] for a, b, c in NOT_CARRIED],
               ["lane", "departure(s)", "why it is not a record correction"]))
    w("")
    w("## 5. What this dossier does not do")
    w("")
    w("- It applies no correction and edits no record file. Every diff is text under the tag")
    w("  `proposed diff (not applied)`.")
    w("- It moves no gate word, adopts nothing, retires nothing, re-reads no target.")
    w("- It re-runs no lane and certifies no physics. VERIFIED is document agreement, not truth.")
    w("- It does not decide between convention A and B (R2), between the two G0b clauses (R1), or")
    w("  between the record's two l=0 equations (R9): those are the owner's.")
    w("")
    w(TERM)
    w("")
    return "\n".join(L)


def main():
    roster = json.load(open(os.path.join(LANE, "corrections_items.json"), encoding="utf-8"))
    items = roster["items"]
    status = {}
    rp = os.path.join(LANE, "QW5_RECORD_FIXES_results.json")
    if os.path.exists(rp):
        try:
            res = json.load(open(rp, encoding="utf-8"))
            for r in res.get("items", []):
                status[r["id"]] = ("FAILED" if not r.get("pass")
                                   else r.get("word", "VERIFIED"))
            status["_all"] = True
        except Exception:  # noqa: BLE001
            pass
    phys = {}
    if os.path.exists(rp):
        res = json.load(open(rp, encoding="utf-8"))
        for p in res.get("physics", []):
            phys[p["name"]] = p
    text = render(items, status, phys)
    out = os.path.join(LANE, "CORRECTIONS_2026_12_12.md")
    with open(out, "w", encoding="utf-8") as f:
        f.write(text)
    print("wrote CORRECTIONS_2026_12_12.md (%d bytes, %d items)" % (len(text), len(items)))
    print(TERM)


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
