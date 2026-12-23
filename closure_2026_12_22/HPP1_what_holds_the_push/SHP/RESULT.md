# SHP: **HELD BY HAND canonical / HELD BY HAND alt.** Form B's shape follows from one kind of small gapped piece with random 1/r^3 neighbours, IF the average pull acts on each piece and one pure number is 1. For point pieces the shape comes out 0.020 dex off and the edge moves to 3/2. The kind of piece is a choice, not forced

2026-12-22. Route added by `../ADDENDUM_A1.md` before its program. Not blind (`PLAN.md`). **Reviewed by an independent agent the same day: stands with corrections, three of them serious. This page is the corrected one; the first version claimed more (list at the end).** Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* stay FITTED. Apart from the weight, nothing here depends on the footing.

## In plain words

Think of empty space as full of small pieces that a pull can lean. Each has a gap, an effort to lean at all. If the gaps come from neighbours at random places, felt as 1/r^3, the average lean can have exactly the shape of form B's extra pull. It does so for one kind of piece, large enough to overlap so that each feels the average pull. Other kinds give other laws.

## The steps

1. **Two gap parts: a choice.** Four states whose levels stay paired leave room for exactly two gap parts beside the three of the pull. But one s and three p levels answer a single pull the same way with **one** part, and other pieces have three. Then the weak answer is not form B's: lean over pull is 3.37, 2.93, 2.49 at pulls 0.01, 0.02, 0.04 with one part (it keeps rising), 0.99, 0.98, 0.96 with two (form B), 0.636, 0.636, 0.634 with three.
2. **The spread.** For neighbours at independent places, with free phases in the plane of the two parts, no smallest distance, and strengths A that ignore the pull, the sum of A/r^3 has exactly the spread D w/(w^2 + D^2)^(3/2), w = (4 pi/3) n A. The reviewer derived it again. Without these conditions it changes.
3. **The average.** One piece answers X/sqrt(X^2 + D^2); the mean over the spread is X/(1 + X) exactly (Lean `mean_answer`). Then b = g - a0 X/(1 + X) = g^2/(g + a0) (Lean `form_b`), **only if each piece feels the full average pull**.
4. **The edge, average pull:** e = 3 q G d^2/A = 1 (d dipole, q share of filled states). **Point pieces** feel g - (4 pi G/3) P. Then the edge is e = 3/2 (Lean `point_pieces`), a0 read at weak pulls is 1.5 times a0 read at strong pulls, and form B with the best single a0 is off by up to 0.020 dex.
5. **The number of pieces per volume drops out of e** (Lean `density_drops_out`, for A independent of n). So thinning alone does not move the medium off the edge, if A/d^2 stays constant and the places are fully random. With a smallest distance it does move: by the reviewer's count the weak lean rises 4, 19, 49 per cent at fillings 0.05, 0.2, 0.5.

## What is missing

- **A reason for e.** None found. Gravity's own pull between pieces cannot make this gap; it acts on the lean. GLS's numbers (2.48, 2.77) are for other spreads and do not carry over.
- **How exact.** At e = 0.9 the total pull is 5 per cent off form B below b = 0.33 a0; at 0.99 below 0.008 a0; at 0.999 below 0.0001 a0. Under the edge the weakest pulls are Newton's with a larger G.
- **a0 goes as n d.** It thins as the pieces thin, and it would differ between dense and thin places. New space would have to bring its pieces.
- **Neighbours that lean lose part of what they add to the gap.** By the reviewer's count b then falls up to 17 per cent below form B near a0.
- **Weight.** n d = a0/(4 pi G q) is 0.11 / 0.13 kg per square metre (canonical / alt). Pieces as light as the dark energy would need arms of about 610 / 510 Mpc. So their weight must not count, which is the vacuum problem again.

## Gates

| H0 | H1 | H2 | H3 | H4 | H5 | H6 | H7 |
|---|---|---|---|---|---|---|---|
| pass | only if new space brings its pieces: by hand | **FAILS**: nothing cancels a constant | not shown | pass: both go as n^2 d^2 | not shown: weight of the pieces | **FAILS**: energy negative and without end (SXP2) | none found |

## Old and new

Known before: the two-level answer and its average (SXP2 MADE; the same integral is textbook for thin discs), the random-neighbour spread, the matrix count. GLS had found that the density drops out. New here: putting them together for form B, the proof of the average, and the 3/2 for point pieces, which is the reviewer's.

## What the first version said wrongly

"Follows exactly" without the condition on the pull; "needs four states" and "exactly two parts" as if forced; "whatever else is true of the neighbours"; "in dense and thin places alike"; e = 3 for gravity itself; 0.8 a0 for 0.33 a0; H3 "pass"; steps 1, 2, 5 as new. `shp.py` still prints the 0.8 (its unit is the width, not a0) and the 3.

## Checks

`shp.py` passes, its control (width 1.3 times too large) exits 1. `shp2.py` (after the review) passes. `SHP.lean`: 8 theorems, exit 0, standard axioms; they certify the average and the algebra, not the random sum, and they take the edge as given. `off_edge` is only a lower bound on b. No value of kappa was computed.
