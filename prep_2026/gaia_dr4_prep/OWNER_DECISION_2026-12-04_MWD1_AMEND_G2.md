# OWNER DECISION 2026-12-04: lane MWD1, amend gate G2 before any velocity is read (option (b) of DEPARTURES D1)

Recorded 2026-12-04 at about 01:50 UTC by the MWD1 session. No DR4 velocity of design B's sample has been read; the DR4
chunks are still being fetched by the release-day session, and `--curve` has never run. kappa = 1/2 and 5.41 FITTED;
footings never pooled; not theory closed. Adopts nothing.

## The words

The owner, typed in the MWD1 session's own chat, answering its question "Run design B as frozen, or amend G2 first?":

> Amend G2 first

## What was put to him (DEPARTURES.md D1)

G2 as frozen fails by construction on a stand-in:
- the mock has no velocity-ellipsoid tilt, while repair 2 subtracts the spherical-alignment cross term (a -0.8 % bias
  at 6-10 kpc; 0.00 % with the term off);
- the pull spread cannot land in 0.8-1.25. It is 0.43-0.54 against the claimed errors, which carry bracket
  half-ranges the mock never varies, and 1.33-1.60 against the bootstrap alone, which misses distance-error scatter.

His two options were:
- (a) run as frozen, so the word is NO VERDICT (KNOWN ANSWER) with the as-computed word printed after it;
- (b) a dated amendment before any velocity is read: tilt the mock to spherical alignment, test the pulls against the
  random part only, and recalibrate the pull window for the distance-error scatter.

He chose (b).

## What it authorises

`closure_2026_12_03/MWD1_milky_way_decision_design/AMENDMENT_A1.md`, committed alone before any DR4 velocity is read.
It changes G2 and, to keep the random error honest, the random part of the measurement file's errors, which can only
grow. Nothing else in FROZEN_CRITERIA.md changes. The as-frozen G2 is still run and printed first, beside every word.
The lane's forecast stands and is printed with the result: a preference word in about 0.14-0.18 of mocks; expected
word LEVEL.
