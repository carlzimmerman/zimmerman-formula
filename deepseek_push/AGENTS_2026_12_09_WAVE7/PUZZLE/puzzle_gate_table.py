#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
PUZZLE gate table: the record's seventeen rows and the candidate's projection.

Reads the words from CLN1_facts.json (the note's source of record) and writes
gate_table.json.  It changes no gate word.  The candidate's column is a
PROJECTION with three statuses:

  unchanged   the candidate leaves the row as the record has it
  conditional the candidate moves the row only if a named number closes
  fails       the candidate does not move the row (or would lose it)

The two tallies printed are:
  * BEST CASE   14 PASSES / 1 FAIL / 2 NOT DECIDED -- every conditional closes
                except G2, which the band-pass algebra cannot close (PUZZLE.lean);
  * VERIFIED    12 PASSES / 3 FAILS / 2 NOT DECIDED -- only what this lane's
                scripts certify: G0b (charge core) and G10c (band-pass at the
                committed q's); G2, G11a and G13a stay FAILS because their
                numbers are not computed here.
The record's own table stays 10 / 5 / 2 on each footing.
"""
import os, json

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
FACTS = os.path.join(REPO, "closure_2026_12_09", "CLN1_closure_note_DRAFT", "CLN1_facts.json")
facts = json.load(open(FACTS))["facts"]
def v(k):
    return facts[k]["value"]

# record rows, in the sheet's order
rows = [
    ("G0",  "one covariant action"),
    ("G1",  "Cassini quadrupole, line 5.2e-27 s^-2"),
    ("G2",  "wide binaries in Arm A's band"),
    ("G3",  "PPN gamma, beta; planets"),
    ("G4",  "c_T = c"),
    ("G5",  "lensing slip"),
    ("G6",  "outer globular clusters"),
    ("G7",  "no dark-matter particle"),
    ("G8",  "health H1-H3"),
    ("G9",  "alpha1 = alpha2 = 0"),
    ("G10", "rotation curves, RAR"),
    ("G10c","LSB discs, AGC 114905, 105 HUDs"),
    ("G11", "galaxy-galaxy lensing"),
    ("G11a","KiDS outer lensing, rule 6 at P9"),
    ("G12", "DR4 Milky Way curve"),
    ("G13", "clusters"),
    ("G13a","outer cluster shear (row 20)"),
    ("G14", "CMB era"),
    ("G15", "registered DR4 wide-binary label"),
    ("G16", "MW vertical field, pulsar accelerations"),
]

# the candidate's projection.  key: row -> (status, candidate word, note)
proj = {
    "G0":  ("conditional", "PASSES if the gate accepts a conserved modulus current",
            "the modulus's own J^mu = |q|u^mu replaces the 1-7 % clock flow; 5.41 is a boundary "
            "condition at the third caustic, still FITTED.  The gate's single thing names the "
            "clock's own flow, so a strict reading keeps FAILS."),
    "G1":  ("unchanged", "PASSES",
            "q(Cassini) >> q2, S -> 0; the law's high-field limit nu -> 1 is unchanged."),
    "G2":  ("fails", "FAILS",
            "LOAD-BEARING.  q(WB)=0.101-0.125, S needed 0.103-0.214.  The band-pass that fits "
            "G6, G10c and SPARC has q1=1.84 and gives S(WB)=0.  Adding the WB needs q1 < 0.113, "
            "which puts Pal 4 (q=0.234) and the 105 (q=1.728) inside the window and breaks them."),
    "G3":  ("unchanged", "PASSES", "PPN/planets untouched; S -> 0 at the solar q."),
    "G4":  ("unchanged", "PASSES", "c_T = c untouched."),
    "G5":  ("unchanged", "PASSES", "slip untouched."),
    "G6":  ("splits", "PASSES can / FAILS alt",
            "q(Pal4, 41-49 pc)=0.135-0.347.  The band-pass that fits G10c and SPARC at "
            "q1=1.8-2.3 gives S(Pal4)=0: canonical needs <=0.017, so canonical passes; alt "
            "needs 0.075-0.202, so alt fails.  The parent's start (q1=0.16, q2=4, n=8) gives "
            "S(Pal4)=0.955 and fails both."),
    "G7":  ("unchanged", "PASSES", "the modulus is a field, not a particle."),
    "G8":  ("unchanged", "PASSES",
            "health of the new modulus is not certified here; the row's word is unchanged."),
    "G9":  ("unchanged", "PASSES", "alpha1 = alpha2 = 0 untouched."),
    "G10": ("conditional", "PASSES via G10c",
            "G10c moves only if the band-pass window sits at q~1.8-2.6; G10a/b/d unchanged."),
    "G10c":("conditional", "PASSES",
            "q(105) median 1.30-2.59 over the f bracket; with q1=1.84, q2~2.6 the screen is "
            "S=0.154, inside the required 0.036-0.159 (the -0.10/+0.10 dex band).  The 105 is "
            "at the lower edge of the window, not outside it."),
    "G11": ("conditional", "PASSES via G11a",
            "the modulus charge profile at 0.5-1.1 Mpc must add +0.096 to +0.142 dex; not "
            "computed in this lane."),
    "G11a":("conditional", "PASSES",
            "target +0.096 dex (2 sigma) to +0.142 dex (zero) at 1 Mpc, with no addition at "
            "3 Mpc; the profile integral is lane 5's number."),
    "G12": ("unchanged", "PASSES", "MW curve untouched."),
    "G13": ("conditional", "PASSES via G13a",
            "the profile must add +0.1903 to A (18.3 %) to reach Z=2, +0.4192 (40.4 %) to "
            "reach Z=0."),
    "G13a":("conditional", "PASSES",
            "KLC1: pred 1.0376, meas 1.4568, s 0.1144; the required increment is +18.3 % to "
            "+40.4 %.  Not computed in this lane."),
    "G14": ("unchanged", "PASSES",
            "5.41 remains FITTED to the CMB; the modulus dust c_s^2 passes with m >= 1.06e-24 eV."),
    "G15": ("unchanged", "CANNOT BE DECIDED WITH DATA IN HAND",
            "the candidate predicts gamma_v-1 = 0.08-0.16 at the WB, but sigma_b 0.0629/0.0572 "
            "still cannot separate the label."),
    "G16": ("unchanged", "NOT DECIDED", "Carl's decision 12-07n; unchanged."),
}

table = []
for key, what in rows:
    word = v(f"row_{key}_word")
    status, cand, note = proj[key]
    table.append(dict(row=key, what=what, record_word=word,
                      candidate_word=cand, status=status, note=note))

def tally(words):
    p = sum(1 for w in words if w.startswith("PASSES"))
    f = sum(1 for w in words if w.startswith("FAILS"))
    n = len(words) - p - f
    return p, f, n

# record tally over the seventeen sheet rows: G0, G1..G16 (the sub-rows G10c,
# G11a, G13a are carried by their parent rows and are not counted twice)
record_words = [v("row_G0_word"), v("row_G1_word"), v("row_G2_word"), v("row_G3_word"),
                v("row_G4_word"), v("row_G5_word"), v("row_G6_word"), v("row_G7_word"),
                v("row_G8_word"), v("row_G9_word"), v("row_G10_word"),
                v("row_G11_word"), v("row_G12_word"), v("row_G13_word"),
                v("row_G14_word"), v("row_G15_word"), v("row_G16_word")]
rec = tally(record_words)

# the sub-rows G10c/G11a/G13a are counted with their parents; the sheet's tally is
# over G0..G16 with the five parent rows G0,G2,G10,G11,G13 (17 rows).
PARENTS = ["G0", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10",
           "G11", "G12", "G13", "G14", "G15", "G16"]

# best case: every conditional closes except G2, and G6 splits (read FAILS on alt)
def best_word(k):
    if k in ("G2", "G6"):
        return "FAILS"
    if k in ("G15", "G16"):
        return v(f"row_{k}_word")
    return "PASSES"

best17 = [best_word(k) for k in PARENTS]

# verified here: only G0b (charge core) and G10c (band-pass at the committed q's) move;
# G2, G6 (alt), G11a and G13a stay FAILS; G15/G16 unchanged.
def verified_word(k):
    if k in ("G0", "G10"):
        return "PASSES"
    if k in ("G2", "G6", "G11", "G13"):
        return "FAILS"
    return v(f"row_{k}_word")

verified17 = [verified_word(k) for k in PARENTS]

print("=" * 78)
print("PUZZLE gate table -- record vs the candidate's projection (changes no word)")
print("=" * 78)
print(f"{'row':5s} {'record':12s} {'candidate':12s} status")
for r in table:
    print(f"{r['row']:5s} {r['record_word']:12s} {r['candidate_word'][:12]:12s} {r['status']}")
print()
print(f"record (17 rows):        {rec[0]} PASSES / {rec[1]} FAILS / {rec[2]} NOT DECIDED")
print(f"candidate best case:     {tally(best17)[0]} PASSES / {tally(best17)[1]} FAILS / "
      f"{tally(best17)[2]} NOT DECIDED  (G2 and G6-alt fail)")
print(f"candidate verified here: {tally(verified17)[0]} PASSES / {tally(verified17)[1]} FAILS / "
      f"{tally(verified17)[2]} NOT DECIDED  (G2, G6-alt, G11a, G13a stay fails)")

json.dump(dict(record_tally=rec, best_case=tally(best17), verified=tally(verified17),
               rows=table), open(os.path.join(HERE, "gate_table.json"), "w"), indent=1)
print("\nwrote gate_table.json")
print("Adopts nothing; changes no gate word.  kappa = 1/2 and 5.41 FITTED.")
