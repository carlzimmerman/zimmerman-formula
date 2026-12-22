# NWT5 RESULT: what the record still allows

**A great deal is still allowed, almost all of it because nobody has computed it. Nothing on the list is a theory that
works, and every combination with no known fail needs a cold component of a kind nobody has built.**

2026-12-21. Information only; adopts nothing. Choices and rules: `CANDIDATES.md` (committed alone, cd2962ca6e). Rows with file and line:
`PREMISES.tsv`. Runs: `nwt5.out`, `nwt5_MUTATE.out` (exit 1). Not independently reviewed. An "open" gate means unknown, not passed.

## The short list, in plain words

A theory was described by eight choices (what pulls, with which field, how time enters, what protects the Solar System, what the cold
component is, what the law reads, what keeps the cold component out of galaxies, what keeps it stable). That gives 22,727
combinations. Each recorded no-go then crosses out, or marks a failed gate on, exactly the combinations it covers.

| | theorems only | theorems plus graded members |
|---|---|---|
| crossed out | 2,968 | 12,010 |
| still standing | 19,759 | 10,717 |
| of those, no gate forced to fail | 12,965 | 2,132 |
| of those, fewer forced fails than form B (3 or fewer) | 19,398 | 9,456 |

The second column takes a built member's failure as its whole cell's failure. That is wider than the sources allow, so it is a pessimistic list and
**not** a closure. Cell counts depend on how finely the choices are cut; they are not odds.

**What the 2,132 have in common.** Every one has a cold component. In every one it either leaks (an open system), or is held out
of galaxies by a count, by clock time or by a band of its own density, or (only with changed inertia) is made by the
vacuum. All conserved cold components on ordinary keys carry a known fail. Part of this is built in: the row on the ultra-diffuse discs (S33) was not
applied to leaks, counts, times and bands, because the record never tested those.

**Controls, as required.** Form B survives with exactly its four fails (G0b, G2, G10c, G11a); LCDM with its own (G2, G7, G10c, G11a).

## Five that would be worth a lane, and what would decide each

Frozen order: fewest forced fails, then fewest added numbers, then most gates met. All five have no forced fail. **None is attractive**: each has 16 or 17 of 17
gates open, and each needs one of the unbuilt cold components as well. No lane has built any of them. Form B on the same count uses 5 numbers.

| | theory | added numbers | the one computation that decides it |
|---|---|---|---|
| 1 | Three-potential gravity (TRIMOND type) | 5 | Fix the galaxy law, then solve the Sun and a wide binary in the same Galactic field: can the Saturn tide be under 5.2e-27 s^-2 while the binary boost is in the band? |
| 2 | Nonlocal gravity with a preferred rest frame | 5 | Rerun NLW1's step (ii) with the inverse operator taken in the local rest frame: is the law still there today and at z = 0.5? |
| 3 | Berwald-Finsler geometry | 5 | Derive light bending from its field equation: does lensing mass equal dynamical mass? |
| 4 | Changed inertia for matter (state-dependent memory) plus a separate field for light | 5 | Delay of light against gravitational waves for GW170817: the record already expects trouble here |
| 5 | Split field with two free functions | 6 | Is there one function of two arguments, convex everywhere, that gives both the galaxy law and the binary band? The band would then be an input, not a prediction |

Passed over, with reasons: the vector and superfluid cells with a sharp transition rank first on numbers (4), but their
weak limit is the one-field law whose sharp version already fails binaries and Pal 4, and the superfluid already fails G7,
G10c and G11a on RVL1's card. The one-field cell with a field-switched length and the law read from baryons only (6 numbers) is
passed over because at the Sun's measured field no such length passes (HSX `SYNTHESIS.md`:80-90). These exclusions are the lane's judgement, not rows.

**Best supported, though not first in the frozen order.** One-field law on a clock, field-switched length, form B's clock-borne cold component,
steep high-pass stabiliser. With rule 6 kept it has three forced fails (G0b, G10c, G11a), ten gates each met by some member, four open: one better
than form B. With a density band in place of rule 6 it has no forced fail and seven met. But the gates were met by
different members, it costs 9 or 10 numbers, and the measured-field problem above applies to it too. Deciding computation: a
body moving through form B's clock (lane MBF), then the same with the stabiliser. The band itself is NWT4's question, and
the no-wave class NWT3's; their results were not used.

## The ten heaviest premises (pessimistic run)

Weight = combinations that come back if the row is dropped, plus combinations that enter the short list.

| row | weight | what it says | how solid |
|---|---|---|---|
| S26 | 7,236 | charge made by the vacuum has the wrong shape and price | exact for a vacuum payer; other payers failed one by one. Its weight comes from one choice crossed with every key |
| S14 | 4,480 | a law wave slower than light would drain cosmic rays | strong numerically (ten orders) but found after the run; escaped by a coupling cut off below about a TeV |
| T01 | 1,608 | no time-local action for changed inertia | published theorem (Milgrom 1994) |
| T02 | 1,608 | no single fixed memory kernel | structural argument; its numbers used an older form of the law |
| T14 | 1,024 | no single constant stiffness | solid: gap of about ten million between element formation and galaxies |
| S33 | 583 | nothing local separates ultra-diffuse discs from spirals | data, on LAW2's variable list; changes the card of 3,400 combinations, the most of any row |
| S08 | 544 | ghost-free Weyl nonlocal gravity only weakens | post hoc, weak-field, quarantined lane: the softest here |
| S09 | 544 | covariant nonlocal models lose the law today | one part exact, one part a single representative |
| S10 | 544 | f(Q) loses the law in an expanding universe | one construction |
| T07 | 544 | Palatini f(R) has no force outside matter | exact |

With theorems only, the heaviest are T01, T02 (1,752 each) and T14 (1,530). Row S22 changes nothing if dropped.
Granting the contested ultraviolet premise would remove 861 more survivors in the pessimistic run (1,281 with theorems only); it is in neither run.

## Limits

- The list is only as good as its rows. A blind reader found 6 of 20 rows too wide, none wrong; all were narrowed and the solver rerun. At that rate
  roughly ten of the 35 unread rows may also be a little wide. The author reread them and dropped one; no second blind round.
- Two of the original author's choices came after seeing the first list (D1, D2 in `DEPARTURES.md`).
- "Met" gates were met by different theories under different settings. They cannot be added up into a pass.
- Gates not asked in one combination (for example growth for three-potential gravity) are open here even where a hand argument would expect a fail.
- No Lean was written. No physics was computed. kappa stays an input in every combination.

NWT; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
