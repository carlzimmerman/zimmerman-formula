#!/usr/bin/env python3
"""SWA1 check of DRAFT_WORDS.md: (1) every quoted phrase is in the committed file it is attributed to and, with its id, in
the draft; (2) each row's "now" word and name equal the scorecard's; (3) every proposed word is in the scorecard's fixed
list; (4) a row the census RSC1 classed untouched, inside R_3, within 0.02 dex or no-power keeps its word; (5) the rows
marked as changing are exactly those whose proposed word differs; (6) the counts the draft states follow from its table.
  python3 -I -B swa1_check.py            -> swa1_check.out
  python3 -I -B swa1_check.py --mutate   -> swa1_check_MUTATE.out (wrong twin: every phrase altered; no phrase may pass)
  python3 -I -B swa1_check.py --placed   -> swa1_check_PLACED.out (after the owner's approval: the same checks, and the
                                            scorecard as placed carries the proposed word on every row and the proposed counts;
                                            read by its git blob SC_PLACED_BLOB since 2026-12-27, when row 35's word changed)
The scorecard "as drafted" is read from its git blob (SC_BLOB), so checks (2) and (6) do not drift now that the words are
placed. Places nothing, relabels nothing. kappa = 1/2 and 5.41 FITTED."""
import os, sys, re, json, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv; PLACED = "--placed" in sys.argv; OUT = []; N = [0, 0]
SC_BLOB = "0e598627ed567c0ffeabd3230432dc005e6f0fc4"      # the scorecard as it stood when the draft was written
def sc_drafted():
    r = subprocess.run(["git", "-C", REPO, "cat-file", "-p", SC_BLOB], capture_output=True, text=True)
    if r.returncode != 0: raise SystemExit("the scorecard's as-drafted blob is not in this repository")
    return r.stdout
def P(s): print(s); OUT.append(s)
def check(ident, ok, what):
    N[0] += 1; N[1] += bool(ok); P(f"{'PASS' if ok else 'FAIL'} {ident}: {what}")
SC = "closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md"
SC_PLACED_BLOB = "f4e3130e14004746a04051c4c4dcd3b924ae5a6c"   # the scorecard at the commit that placed the words (29 November 2026)
XJ = "closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/"
WL = "closure_2026_11_14/WLJ2_power_and_lensing_amplitude_exact_junction/RESULT.md"
KO = "closure_2026_11_09/KO2_kids_own_field_by_type/RESULT.md"
RGD = "closure_2026_11_29/RGD1_dwarf_rows_adopted_rule/RESULT.md"
RGE = "closure_2026_11_29/RGE1_euclid_lens_rows_adopted_rule/RESULT.md"
RGK = "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/RESULT.md"
Q = [("S01", WL, "| Row 25 summary (WLJ1's gate rule) | ROW FAILS WITH THE EXACT JUNCTION | ROW FAILS WITH THE EXACT JUNCTION |"),
     ("S02", WL, "itself reads GAP STAYS on KL1's DES row (+2.16 / +2.11), so KL1 fails for a reason the layout does not create."),
     ("S03", WL, "| Row 24 summary | ROW HOLDS WITH THE EXACT JUNCTION | NOT RESOLVED (the word depends on the radius): Ec3 NO VERDICT (C5 TENSION, d_cold 4.85); Ec2, E0.5, E0.75, E1 HOLD |"),
     ("S04", XJ + "RESULT.md", "| Ec3 | 2.87 PASS | 6.37 FAIL |"),
     ("S05", XJ + "RESULT.md", "record has graded the forest row at flux level since FRZ4; the matter-level number multiplies the data by a matter"),
     ("S06", "closure_2026_11_14/XJ1R_blind_caustic_junction/RESULT_BLIND.md", "| third caustic | CAUSTIC 3 HOLDS, BLIND, FRAGILE (lam_x0.5) | CAUSTIC 3 HOLDS, BLIND, FRAGILE (lam_x0.5) |"),
     ("S07", RGK, "| 12 early types | canonical | LAYOUT MISSES (data above) | - | READING UNCHANGED |"),
     ("S08", KO, "**KO2: NO VERDICT for late types and NO VERDICT for early types, on both footings (canonical / alt).**"),
     ("S09", KO, "- **Without KA-3b the label would still be NOT SEPARATED for both types** under the frozen bracket rule."),
     ("S10", RGK, "| 13 host-free (ONE1) | canonical | **NO VERDICT** (KA-N failed) | KiDS host-free: PASSES | READING UNCHANGED (post hoc) |"),
     ("S11", RGD, "# RGD1 RESULT: scorecard rows 35, 36 and 37 under the adopted rule 6. LABELS UNCHANGED on every row and footing"),
     ("S12", RGE, "| **39** Euclid lenses at the law's ceiling | **ROW READING UNCHANGED UNDER THE ADOPTED RULE, FRAGILE** (G3 Q2 on both footings) | same |"),
     ("S13", RGE, "| **40** Wide lenses break the ceiling | **ROW READING OPEN** (G7's frozen bound reads COULD CHANGE, because the bound read the wrong column; every graded gate is UNCHANGED) | unchanged: the rebuilt G7 moves by 0.002 |"),
     ("S14", RGE, "| **41** Wide-lens extra mass as hot gas | **ROW READING UNCHANGED UNDER THE ADOPTED RULE** (a bound, not a re-run) | same |"),
     ("S15", XJ + "xj1_mw.out", "median field stars +1.40, satellites and streams +0.75"),
     ("S16", XJ + "RESULT.md", "PASS on both footings at every radius of this lane. Early-type z: 0.5 R_fold +0.64 / +1.09; third caustic +0.57 /"),
     ("S17", XJ + "RESULT.md", "point beyond the third caustic (largest ratio 0.77, UGC00128; 0.81 at mass-to-light 0.3, UGC09133), the second"),
     ("S18", "closure_2026_11_29/OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md", "**Rule 6 of form B is adopted, with the integer k = 3.**"),
     ("S19", SC, "Under the exact junction the placement would be FAILS; that change is the owner's decision."),
     ("S20", SC, "membership below the crossing speed alone does not establish the inherited"),
     ("S21", XJ + "xj1_mw.out", "median field stars +1.39, satellites and streams +0.85")]
ST = open(os.path.join(HERE, "DRAFT_WORDS.md")).read(); flat = " ".join(ST.split())
for ident, path, text in Q:
    src = sc_drafted() if path == SC else open(os.path.join(REPO, path)).read(); needle = text + ("~" if MUT else "")
    check(ident, needle in src, f"phrase in {path}")
    if not MUT: check(ident + "s", " ".join(text.split()) in flat and f"[{ident}]" in ST, "the same phrase, and its id, are in the draft")
if not MUT:
    ids = set(re.findall(r"\[(S\d\d)\]", ST)); known = {q[0] for q in Q}
    check("IDS", ids == known, f"ids in the draft {len(ids)} equal the ids checked {len(known)}; unmatched {sorted(ids ^ known)}")
    WORDS = ["EQUALS THE LAW", "NOT GRADED FOR THIS FORM", "NO POWER", "FAILS", "PASSES TRIVIALLY", "DEPENDS ON AN UNTESTED ASSUMPTION", "PASSES", "FAILS ON COVERAGE ONLY"]
    sc = {}
    for l in sc_drafted().split("\n"):
        m = re.match(r"^\| (\d+) \|", l)
        if m:
            c = [x.strip() for x in l.strip().strip("|").split("|")]; sc[int(c[0])] = (c[1], c[5])
    dr = {}
    for l in ST.split("\n"):
        m = re.match(r"^\| (\d+) \|", l)
        if m:
            c = [x.strip() for x in l.strip().strip("|").split("|")]; dr[int(c[0])] = dict(name=c[1], now=c[2], new=c[3], ch=c[4])
    check("ROWS", sorted(sc) == list(range(1, 46)) and sorted(dr) == list(range(1, 46)), f"45 rows in the scorecard ({len(sc)}) and in the draft ({len(dr)})")
    bad = [n for n in dr if (dr[n]["name"], dr[n]["now"]) != sc[n]]
    check("NOW", not bad, f"every row's name and current word equal the scorecard's; differing rows {bad}")
    sp = lambda w: ([x.strip() for x in w.split(" / ")][0], [x.strip() for x in w.split(" / ")][-1])
    bad = [n for n in dr if not all(x in WORDS for x in sp(dr[n]["new"])) or len(dr[n]["new"].split(" / ")) > 2]
    check("LIST", not bad, f"every proposed word is in the scorecard's fixed list; rows outside it {bad}")
    changed = sorted(n for n in dr if dr[n]["new"] != dr[n]["now"]); marked = sorted(n for n in dr if dr[n]["ch"] == "yes")
    check("CHANGED", changed == marked == [12, 13, 21, 24, 25], f"rows whose proposed word differs {changed}; rows marked as changing {marked}")
    R = json.load(open(os.path.join(REPO, "closure_2026_11_29/RSC1_rule_six_row_census/rsc1_census.json")))["rows"]
    keep = [int(n) for n, r in R.items() if all(r["cls"][ft] in ("U", "L", "L*", "NP") for ft in ("canonical", "alt"))]
    bad = sorted(n for n in keep if n in changed)
    check("CENSUS", not bad and all(R[str(n)]["cls"]["canonical"] in ("G", "N") for n in changed), f"{len(keep)} rows the census classed untouched, inside R_3, within 0.02 dex or no-power on both footings keep their word (changed among them: {bad}); every changed row is one the census classed graded or not graded")
    def cl(get): return "; ".join(f"{w} {sum(1 for n in dr if get(dr[n]) == w)}" for w in WORDS) + ". Total 45."
    for tag, get in (("Now (both footings)", lambda d: d["now"]), ("Proposed, canonical", lambda d: sp(d["new"])[0]), ("Proposed, alt", lambda d: sp(d["new"])[1])):
        line = f"- {tag}: {cl(get)}"; check("COUNT " + tag, line in ST, f"the draft's count line follows from its table: {cl(get)}")
    scnow = "Canonical: " + cl(lambda d: d["now"]).replace(". Total 45.", "") + ". Total 45."
    check("COUNT scorecard", scnow in sc_drafted(), "the counts before placement equal the as-drafted scorecard's own Counts line (canonical)")
    if PLACED:
        live = subprocess.run(["git", "-C", REPO, "cat-file", "blob", SC_PLACED_BLOB], capture_output=True, text=True, check=True).stdout; lv = {}
        for l in live.split("\n"):
            m = re.match(r"^\| (\d+) \|", l)
            if m:
                c = [x.strip() for x in l.strip().strip("|").split("|")]; lv[int(c[0])] = (c[1], c[5])
        bad = [n for n in dr if lv.get(n) != (dr[n]["name"], dr[n]["new"])]
        check("PLACED words", len(lv) == 45 and not bad, f"the scorecard as placed on 29 November (blob {SC_PLACED_BLOB[:10]}) carries the proposed word on every one of its 45 rows; differing rows {bad}")
        for foot, k in (("Canonical", 0), ("Alt", 1)):
            line = f"{foot}: " + cl(lambda d, k=k: sp(d["new"])[k])
            check("PLACED counts " + foot, line in live, f"the placed scorecard's {foot} count line equals the proposed counts")
        check("PLACED decision", "OWNER_DECISION_2026-11-29c_SCORECARD_WORDS_ADOPTED_FORM.md" in live and os.path.exists(os.path.join(REPO, "closure_2026_11_29", "OWNER_DECISION_2026-11-29c_SCORECARD_WORDS_ADOPTED_FORM.md")), "the placed scorecard cites the owner's decision file, and the file exists")
P(f"{N[1]} of {N[0]} checks pass" + (" (wrong twin: every phrase altered; 0 must pass)" if MUT else ""))
P("Places nothing, relabels nothing. kappa = 1/2 and 5.41 FITTED.")
open(os.path.join(HERE, f"swa1_check{'_MUTATE' if MUT else ('_PLACED' if PLACED else '')}.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if ((not MUT and N[1] == N[0]) or (MUT and N[1] == 0)) else 1)
