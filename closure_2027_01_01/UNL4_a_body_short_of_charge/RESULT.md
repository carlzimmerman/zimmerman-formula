# UNL4 result: NO GAP, FRAGILE, on both footings, by a hair. The law's region needs 13 times a body's ordinary mass; a body that kept all its ordinary matter holds 5.41 and ends short, with 2.9 times inside the measured radius where 2.1 is measured

1 January 2027. [Page](FROZEN_CRITERIA.md) 998939121d, committed alone at 23:00 EST before any program of the lane. [Program](unl4.py) 6fb5915387. [Output](unl4.out), [sabotage](unl4_SAB_ten_times_the_charge.out), [departures](DEPARTURES.md). [Lean](UNL4.lean) ([build](build.out)): the sum by hand, 8 theorems, no `sorry`, the three standard axioms. **Information only; adopts nothing; moves no gate word; only Carl adopts.** kappa = 1/2, 5.41 and L\* are FITTED. Footings never pooled. Cold dark energy, never a particle. At rest. One program. Not blind to the measured numbers.

**In plain words.** The candidate's law is a ceiling: a lone body on the law out to its let-go radius holds **13.07 times its ordinary mass** in settled cold field. Capture gives a body 5.41 times the ordinary matter of its patch. So a body that lost most of its ordinary matter, as ordinary galaxies did, has more than enough. **A body that kept more than 0.41 of it does not,** and with the clause only cold field whose path enters the lit middle can settle at all. This lane works that state out at rest for the 143 gas-rich ultra-diffuse galaxies, taking them to have kept everything. A body that has just lit then holds **2.9 times its ordinary mass in cold field inside the measured radius (2.1 is measured, 1.1 to 3.6)** and pulls at 0.61 of the law on alt and 0.68 on canonical, which is the upper end of the measured range. With 0.41 kept or less the same sum puts the body on the law. The measured middle is lower: at rest nothing lies between the unlit state and this one, so the middle needs bodies still settling. That is run in [UNL5](../UNL5_the_least_amount_in_motion/FROZEN_CRITERIA.md).

## The sum by hand

At the let-go point the push is 0.08 of a0, the cold pull 0.07431 and the ordinary pull 0.005686. Their ratio is the settled charge over the ordinary mass: 13.07. Capture gives 5.41 / k, with k the share of its patch's ordinary matter that the body kept. The two are equal at **k = 0.414**. The program gives 13.070 and fills a point body to its let-go radius within 6e-8 (known answer 4). With k = 0.414 the 143 come out at -0.011 and -0.001 on alt; with k = 0.3 at -0.002 and 0.000.

**In Lean** (`UNL4.lean`): the let-go point in exact fractions (cold pull 25081/337500, ordinary pull 1919/337500, `let_go_point`); the full amount 25081/1919, between 13.069 and 13.070 (`full_amount`); a body with X / k times its ordinary mass is short exactly when k is above X times 1919/25081 (`short_iff`), which for 5.41 lies between 0.4139 and 0.4140 (`share_541`); charge cannot rest on the law where the ordinary pull is below its let-go value (`no_rest_below`); and the ordinary pull at rest rises strictly with the push, so the law is one curve and a ceiling (`rest_pull_strictMono`). Arithmetic and algebra only: that capture gives X / k, and that X is 5.41, are inputs.

## The word

P is log10 of the pull at the measured radius over the law's, mean of the 143. Row (a): the cold field's paths as they are in the unlit halo. Row (b): the paths drawn in as the middle grows heavier. The truth at rest lies between.

| | measured range | just before lighting | row (a) | row (b) | word |
|---|---|---|---|---|---|
| alt | -0.510 to -0.187 (middle -0.352) | -0.540 | **-0.216** | -0.081 | **NO GAP: A BODY THAT HAS JUST LIT SITS WHERE THE GALAXIES ARE, FRAGILE** (k = 0.84) |
| canonical | -0.472 to -0.149 (middle -0.314) | -0.522 | **-0.166** | -0.051 | **NO GAP: A BODY THAT HAS JUST LIT SITS WHERE THE GALAXIES ARE, FRAGILE** (k = 0.84; c = 1.2 c_top) |

Row (a) is inside the range by 0.029 on alt and 0.017 on canonical. Row (b) is above it on both.

| rows | alt (a), (b) | canonical (a), (b) |
|---|---|---|
| the ordinary matter as a point | -0.257, -0.129 | -0.207, -0.091 |
| k = 0.84 | -0.157, -0.040: A GAP AT REST | -0.111, -0.022: A GAP AT REST |
| the edge at 200 times the mean matter density | -0.274, -0.118 | -0.224, -0.080 |
| c = 1.2 c_top | -0.195, -0.079 | -0.147, -0.049: A GAP AT REST |

**Known answers:** all hold (Eddington's formula against Hernquist's own distribution 0.0002; speeds against the balance of pressure and pull 0.003; paths; the full amount; all charge settled). **Sabotage** (ten times the charge): both rows at 0.000, the word turns. It bites.

## Shown

1. **Share that settles:** 0.52 (a) and 0.82 (b) on alt, 0.55 and 0.85 on canonical. The law is filled out to 0.63 (a) and 0.88 (b) of the measured radius on alt, 0.70 and 0.98 on canonical. The lit zone grows from the middle in all 143.
2. **Cold field inside the measured radius over the ordinary mass:** 2.85 (a) and 4.33 (b) on alt, 2.96 and 4.37 on canonical. Measured: 2.1 (1.1 to 3.6).
3. **Spread over the 143,** row (a), 16 to 84 per cent: -0.318 to -0.093 on alt, -0.265 to -0.037 on canonical.
4. **More concentrated bodies settle more.** Row (a) on alt: -0.216 at 1.02 c_top, -0.171 at 1.5, -0.146 at 2, -0.107 at 4. It leaves the range at 1.30 c_top on alt and 1.18 on canonical.
5. **The concentrations.** c_top is 6.8 on alt and 5.9 on canonical for the middle body. Cold collapse gives halos of this mass 13.5 with a scatter of 0.11 dex (Dutton and Maccio 2014, from memory). So a body that has just lit is 2.7 (alt) to 3.3 (canonical) scatters below the middle, and a body at the middle (twice c_top) sits at -0.146 and -0.104 at rest, above the range.
6. **Against UNL2's second group** (-0.341, -0.307): row (a) is 0.13 and 0.14 above it.

## What it means

1. **One number sorts the bodies, and it is not new:** the share of its patch's ordinary matter that a body kept. Below 0.41 the law holds out to the let-go radius. Above it the body runs out of cold field, first in its outer part. Ordinary galaxies lost most of their ordinary matter and are on the law. [UNL3](../UNL3_growth_histories_with_the_clause/RESULT.md) ran bodies that kept 0.27 and 0.09, and all twelve histories ended on the law.
2. **The amount comes out right at rest.** 2.9 against 2.1 (1.1 to 3.6) measured, with no number fitted to these galaxies.
3. **The pull comes out at the edge, not the middle.** -0.22 and -0.17 against -0.35 and -0.31. At rest the candidate has nothing between -0.54 and -0.22 with this amount, so the middle is reached only by bodies whose cold field is still settling, or by paths rounder than those taken here.

## Limits

At rest; one program; not blind. The unlit halo's form is cold matter's, taken over. Its paths have no preferred direction; cold collapse leaves them more radial far out, which lets more settle. Row (b) is a rule for slow change, not a run. k = 1 for these galaxies is an assumption: the literature's share of ordinary matter for them comes from the same speeds, so it is no independent measure. What would measure it is their metals: a body that kept everything kept its metals too. Bodies that have just lit are rare among cold collapse's halos (shown 5). The word holds by 0.03 and 0.02 dex.

## Owed

The state in motion (UNL5, running). The metals of these galaxies as a measure of what they kept. A second program.

Termination line: UNL4; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
