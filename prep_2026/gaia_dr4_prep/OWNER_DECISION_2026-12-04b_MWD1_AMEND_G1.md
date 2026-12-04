# OWNER DECISION 2026-12-04b: lane MWD1, amend gate G1 before any velocity is read (option (b) of DEPARTURES D5)

Recorded 2026-12-04 at about 12:18 UTC by the MWD1 session. No DR4 velocity of design B's sample has been read:
- `--curve` has never run;
- G2 (as frozen, then G2') is running on positions only.

kappa = 1/2 and 5.41 FITTED; footings never pooled; not theory closed. Adopts nothing.

## The words

The owner, in the MWD1 session's own chat, answering its question "Keep G1 as frozen, or amend it (A2) before any
velocity is read?". He chose the reply button:

> Amend G1 (A2)

## What was put to him (DEPARTURES.md D5)

G1 as frozen reads FAIL: the median (corrected parallax x d) is 1.0382 on 1,194,368 stars with DR4 parallax S/N > 10,
against the window [0.97, 1.03].
- The cut is made on the same DR4 parallax being compared, so it keeps stars that scattered high where the parallax is
  small. At Zhang parallax 0.1-0.2 mas the ratio is 1.101, and only 24.8 % of those stars pass the cut.
- Without the cut, every Zhang-parallax bin from 0.1 to 5 mas reads 0.982-1.013, and all 3,275,995 sample stars read
  1.0007.

His two options:
- (a) keep G1 as frozen, so the word is "NO VERDICT (DISTANCE SCALE); as computed: <word>";
- (b) Amendment A2 before any velocity is read: G1' drops the cut on the compared parallax, and the frozen G1 is still
  printed first. Unlike A1, A2 is written after its numbers were seen (they pass), and the record says so.

He chose (b).

## What it authorises

`closure_2026_12_03/MWD1_milky_way_decision_design/AMENDMENT_A2.md`, committed alone before any DR4 velocity is read.
- It changes G1 only. Nothing else in FROZEN_CRITERIA.md or Amendment A1 changes.
- The as-frozen G1 (FAIL) is printed first beside every word.
- The lane's forecast stands and is printed with the result: a preference word in about 0.14-0.18 of mocks; expected
  word LEVEL.
