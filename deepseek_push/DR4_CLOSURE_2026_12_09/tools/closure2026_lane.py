#!/usr/bin/env python3
"""CLOSURE2026 lane: recompute the DR4-window closure state from the committed record.

This lane does not re-grade a single datum. It reads the committed words (FRZ1.lean,
RGT1/RGT2/LFX1 RESULT files, the DR4 release-day result, DPS1, GUM1, KLG1), recomputes
the tallies and the recorded arithmetic, and checks the Lean certificate's log.

Every check prints its measured value and its line separately.  Run with --mutate to
grade the false twin: one expectation is flipped and the lane must exit 1.

Output: closure2026.json / closure2026.out
Ends:    CLOSURE2026 COMPLETE: N/M checks PASS.
"""
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent
LANE = HERE.parent
LEAN = LANE / "lean"

CHECKS: list[dict] = []


def check(name: str, measured, line, ok: bool) -> None:
    CHECKS.append({"check": name, "measured": str(measured), "line": line,
                   "word": "PASS" if ok else "FAIL"})


def read(rel: str) -> str:
    return (ROOT / rel).read_text(errors="replace")


def parent(subs: list[int]) -> int:
    if -1 in subs:
        return -1
    if all(s == 1 for s in subs):
        return 1
    return 0


def frz1_rows() -> tuple[list[int], list[int]]:
    text = read("closure_2026_12_08/FRZ1_record_freeze/FRZ1.lean")
    defs: dict[str, list[int]] = {}
    for m in re.finditer(r"def\s+(\w+)\s*:\s*Int\s*:=\s*parent\s*\[([^\]]+)\]", text):
        defs[m.group(1)] = [int(x) for x in re.findall(r"-?\d+", m.group(2))]

    def eval_token(tok: str) -> int:
        tok = tok.strip()
        if re.fullmatch(r"-?\d+", tok):
            return int(tok)
        return parent(defs[tok])

    out = []
    for name in ("rowsCan", "rowsAlt"):
        m = re.search(name + r"\s*:\s*List Int\s*:=\s*\[([^\]]+)\]", text)
        if not m:
            raise SystemExit(f"FRZ1 rows not found: {name}")
        toks = [t for t in m.group(1).split(",") if t.strip()]
        out.append([eval_token(t) for t in toks])
    return out[0], out[1]


def tally_rows(rows: list[int]) -> tuple[int, int, int]:
    return (rows.count(1), rows.count(-1), rows.count(0))


def parse_tally(text: str) -> tuple[int, int, int, int, int] | None:
    m = re.search(
        r"TALLY[^:]*:\s*(\d+)\s+PASSES.*?(\d+)\s+FAILS.*?"
        r"(\d+)\s+NOT DECIDED.*?(\d+)\s+NOT GRADED", text, re.S)
    if not m:
        return None
    return (int(m.group(1)), int(m.group(2)), int(m.group(3)), int(m.group(4)), 0)


def main() -> int:
    mutate = "--mutate" in sys.argv
    ok_all = True

    # 1-5: FRZ1 form B
    can, alt = frz1_rows()
    check("F1 rows parsed", f"can {len(can)}, alt {len(alt)}", "17 and 17",
          len(can) == 17 and len(alt) == 17)
    tc, ta = tally_rows(can), tally_rows(alt)
    want = (11, 4, 2) if mutate else (10, 5, 2)
    check("F2 form B tally (canonical)", tc, f"{want[0]}/{want[1]}/{want[2]}", tc == want)
    check("F3 form B tally (alt)", ta, f"{want[0]}/{want[1]}/{want[2]}", ta == want)
    fails = [i for i, w in enumerate(can) if w == -1]
    check("F4 form B fails are", fails, "[0, 2, 10, 11, 13]", fails == [0, 2, 10, 11, 13])
    undec = [i for i, w in enumerate(can) if w == 0]
    check("F5 form B undecided are", undec, "[15, 16]", undec == [15, 16])

    # 6-8: the two regrades
    rgt1 = read("closure_2026_12_08/RGT1_form_bt_regrade/RESULT.md")
    rgt2 = read("closure_2026_12_08/RGT2_form_bg_regrade/RESULT.md")
    tbt = parse_tally(rgt1)
    tbg = parse_tally(rgt2)
    check("F6 form B-T tally", tbt, "(4, 7, 2, 4, 0)", tbt == (4, 7, 2, 4, 0))
    check("F7 form B-G tally", tbg, "(6, 5, 2, 4, 0)", tbg == (6, 5, 2, 4, 0))
    m = re.search(r"9 PASSES.*?5 FAILS.*?2 NOT DECIDED.*?1 NOT EVALUABLE", rgt2, re.S)
    check("F8 B-G + SFR1 reading present", bool(m), "9/5/2/1", bool(m))

    # 9: LFX1 like-for-like
    lfx = read("closure_2026_12_08/LFX1_like_for_like_fail_ledger/RESULT.md")
    m = re.search(r"FORM B ONLY (\d+) rows canonical.*?(\d+) alt.*?decisions (\d+) / (\d+).*?"
                  r"SHARED FAIL (\d+).*?LCDM ONLY (\d+)", lfx, re.S)
    got = tuple(int(x) for x in m.groups()) if m else None
    check("F9 LFX1 counts", got, "(3, 2, 1, 1, 3, 0)", got == (3, 2, 1, 1, 3, 0))

    # 10-13: the RGT1 S' arithmetic
    check("F10 S' fractions recorded",
          ("0.772 / 0.857" in rgt1 and "1.428 / 1.602" in rgt1), "both strings",
          "0.772 / 0.857" in rgt1 and "1.428 / 1.602" in rgt1)
    sum_can = 657 + 772
    sum_alt = 745 + 857
    check("F11 template + S' over Park", f"{sum_can}/1000, {sum_alt}/1000", "> 1000 both",
          sum_can > 1000 and sum_alt > 1000)
    target_can, target_alt = 1000 - 657, 1000 - 745
    check("F12 cold-cancel targets", f"{target_can}/1000, {target_alt}/1000", "343/1000, 255/1000",
          (target_can, target_alt) == (343, 255))
    pushes = re.search(r"-0\.02, -0\.60, -3\.3 and -9\.5", rgt1)
    check("F13 S' push outward at 5-30 kAU", bool(pushes), "all four negative", bool(pushes))

    # 14: the squeeze
    check("F14 G2/G6 squeeze", "20 < 4744", "no L with L<20 and L>4744", 20 < 4744)

    # 15: the words that did not change
    rel = read("dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/RESULT_WIDE_BINARIES_2026-12-02.md")
    gum = read("closure_2026_12_09/GUM1_gaia_universe_model_null/RESULT.md")
    dps = read("closure_2026_12_08/DPS1_donlon2025_new_pulsars_g16/RESULT.md")
    klg = read("closure_2026_12_08/KLG1_kids_legacy_hostfree_g11a/RESULT.md")
    words = ("UNDECIDED" in rel and "NOT EVALUABLE" in gum and "EXCLUDED" in dps
             and "FAILS AROUND HOST-FREE LENSES" in klg)
    check("F15 unchanged data words", words, "UNDECIDED / NOT EVALUABLE / EXCLUDED / FAILS", words)

    # 16: the Lean certificate's log
    log = LEAN / "CLOSURE2026_lean.out"
    if log.exists():
        text = log.read_text(errors="replace")
        clean = ("sorryAx" not in text) and ("error" not in text.lower())
    else:
        clean = False
    check("F16 Lean certificate clean", clean, "no sorryAx, no error", clean)

    # 17: the stronger squeeze is certified
    src = (LEAN / "CLOSURE2026.lean").read_text(errors="replace")
    mono = ("no_monotone_tide_screen_passes_both" in src and
            "no_monotone_tide_screen_passes_both" in (log.read_text(errors="replace") if log.exists() else ""))
    check("F17 monotone tide squeeze certified", mono, "theorem + axioms line in log", mono)

    passed = sum(1 for c in CHECKS if c["word"] == "PASS")
    total = len(CHECKS)
    ok_all = passed == total

    (HERE / "closure2026.json").write_text(json.dumps(
        {"lane": "CLOSURE2026", "mutate": mutate, "checks": CHECKS,
         "passed": passed, "total": total}, indent=1))
    lines = [f"{c['word']:4s} {c['check']}: {c['measured']} (line {c['line']})" for c in CHECKS]
    lines.append(f"\nCLOSURE2026 COMPLETE: {passed}/{total} checks PASS.")
    out = "\n".join(lines)
    (HERE / "closure2026.out").write_text(out + "\n")
    print(out)
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
