# PAPER72 version 1.9: the kit (the script that writes its edits, its audit block, its Lean certificate, its build)

2026-12-08. Not a lane: it grades nothing, freezes nothing and relabels nothing. Prepared on the owner's decision
2026-12-08a, part 3 ("Yes, freeze and kit"; `closure_2026_12_08/OWNER_DECISION_2026-12-08a_KEEP_PUSHING_G10B_G10D_FREEZE_KIT.md`).

**NOT DEPOSITED. A deposit needs the owner's own "publish".** The decision says, in its own words:
**Nothing is deposited without the owner's separate "publish".** Nothing in this folder contacts Zenodo.

**Note, 2026-12-27: this draft was never deposited and is replaced.** Two gate words, two scorecard words and several numbers have changed since. The
deposited version 1.9 is DOI [10.5281/zenodo.25695419](https://doi.org/10.5281/zenodo.25695419); its kit is
[`closure_2026_12_27/paper72_v1_9_final/`](../../closure_2026_12_27/paper72_v1_9_final/README.md). The scripts here no longer match the paper's source.

- `apply_v1_9.py` applies the version 1.9 edits to the paper's TeX source, its audit script, its supplement builder and its
  Zenodo metadata (what a deposit would send), in place, each edit anchored on an exact string of the version 1.8 source.
  It refuses to run on a source that is already version 1.9.
- `audit_block_v1_9.py.txt` is the block of audit entries it inserts: one entry per quoted number or word of Section 15,
  each naming the committed file and the literal that must be found there.
- `PAPER72_v1_9.lean` (14 theorems, `PAPER72_v1_9_lean.out`: exit 0) certifies the step from the numbers Section 15
  quotes to the words and the counts: the seventeen words give 10 / 5 / 2 and name the five FAILS (G0, G2, G10, G11,
  G13); G10's parent fails through G10c; each quoted number sits on the side of its line that its word says.
  `PAPER72_v1_9_MUTATE.lean` plants a false count and fails to compile (`PAPER72_v1_9_MUTATE_lean.out`: exit 1).
  Arithmetic only, not physics, and no number.
- `build_and_verify.sh` runs build (TeX with tectonic, the supplement zip) && verify (the audit, its mutation twin, and
  the publish script's gates with `--check`, which returns before any token is read). Its log is `BUILD_VERIFY.out`.

## What version 1.9 folds in (2026-12-02 to 2026-12-08, after version 1.8 was deposited, DOI 10.5281/zenodo.24667539)

- **The gate frame.** ARA3's frozen table of sixteen gates (2026-12-03) and the seventeenth row G16 (2026-12-07).
- **The owner's decisions that set or moved a gate word:** P9 (2026-12-03d); the G8 package (2026-12-04, light-cone
  FAILS printed beside); G16 added (12-07l) and read NOT DECIDED for form B (12-07n); 12-08a (record not closed; G10b
  canonical and G10d NOT DECIDED (RED TEAM), G10 still FAILS through G10c; the freeze lane and this kit).
- **The relativistic statement** RTS1, with its audit (61 / 61 after decision 12-08a).
- **Lanes that change or inform a gate:** RTG10, EIM1-3 (G10); FBR1, ISO1, OSK1, CRL1 (G11, graded with rule 6 at P9); RTG13, INV1 (G13); PSR1, RKZ4, RKZ5 (G16); MWH1, MWK2
  (G12); PAL1, P4R1, TTA1 (G2 / G6); RGE2 (scorecard row 40).
- **The candidate completions graded and closed (G0):** CAN1, CAN2, FQ1, NLW1, FPP2, O6C1, SBC1 (published as SBN1,
  DOI 10.5281/zenodo.24958265), RGR1.
- **The week's deposits:** DR4FIRST1, TWV1, KIL1, GEX1, WBN1, EQN1, SBN1 (each by DOI).
- The ledgers CLX1 and CLX2 that list them.

**The standing state, stated in the paper:** BOUNDED SURVIVAL, the record open, the push continuing. Tally by decision
10 PASSES / 5 FAILS / 2 NOT DECIDED over seventeen rows, on both footings. The five FAILS with their numbers:

| gate | deciding number (ARA3's table unless named) |
|---|---|
| G0 | rules 5 and 6 put in by hand; the clock's own flow delivers 1-7 % (2-12 % when seeded) of rule 6's charge |
| G2 | form B predicts gamma_v - 1 = 8.1e-6 at 20 kAU: Newtonian |
| G10 (through G10c) | AGC 114905 -0.73 dex, 105 HUDs -0.65 dex below form B (G10b canonical, G10d NOT DECIDED (RED TEAM) by 12-08a) |
| G11 | G11a with rule 6's layout at P9 (FBR1, central corner, after its double-count fix): 0.5-1.1 Mpc short by +0.142 / +0.139 dex (+6.2 / +6.0 sigma); 1.3-2.7 Mpc over by about 0.32 dex. (ARA3's 0.68-0.77 dex is KRR1's truncated halo, read before rule 6; corrected 2026-12-08 on a sibling session's note.) ISO1 FAILS / FAILS, OSK1 FIT INADEQUATE, CRL1 FAILS EVEN AT THE UPPER BOUND |
| G13 | G13a: ZN4 +4.41 with statistics only, about +3.0 to +3.5 with systematics (RTG13: FAILS / FAILS) |

NOT DECIDED: G15 (DR4 wide-binary label UNDECIDED, +2.19 / +2.75 sigma) and G16 (pulsars). NOT DECIDED is not PASSES.

**Not folded in:** lanes that change or inform no gate (the comet / Oort lanes, the DR4 epoch fetches, Path A, form C),
lanes of 2026-11-30 and 2026-12-01, and the two lanes still running when this was written (KO3, VKZ2 stage 3). The
record-wide freeze lane (decision 12-08a, part 3) is NOT started by this kit; it opens once KO3 and VKZ2 stage 3 land.

## Proposed tag (NOT created)

**`record-2026-12-08-bounded-survival`**, on the commit that carries the built version 1.9.

- It stays outside the `vN.N.N` series, so it cannot clash with `v10.0.0` or `v11.1.1`, and it does not claim a
  version-one closure (CLX1 noted that "v1.0-CLOSURE" would sit oddly beside `v10.0.0`).
- It names the standing state and the date, not a closing word: the decision keeps the record open.
- If the freeze lane later makes its own snapshot, its tag could follow the same pattern with that lane's date.
- Creating or pushing the tag is the owner's call.

kappa = 1/2 and 5.41 FITTED; footings never pooled; not theory closed. Adopts nothing.
