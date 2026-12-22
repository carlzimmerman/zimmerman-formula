# LCK4 RESULT: wording under the coupling reading (information only; applies nothing)

Criteria `../FROZEN_CRITERIA.md` section 4. Nothing in README.md, STANDING.md or the flagship is changed by this lane. Whether to adopt any of it is Carl's decision.

## 1. Draft (two or three sentences that would replace "kappa = 1/2, fitted, not derived")

> kappa is a measured coupling, not a derived number: the value used is 1/2, and the law's own fits measure it (SPARC 0.533 +- 0.087 on the dark-energy footing, 0.441 +- 0.072 on the critical-density footing), with the Milky Way, weak lensing and two HI surveys agreeing with each other within their errors (their mean lies 0.8 sigma below 1/2 on the first footing and 2.8 sigma below on the second). Read this way, the testable content is the lock: the ratio of the dark-energy density to a0^2 stays fixed, so a0 is constant for a cosmological constant and follows the square root of the dark-energy density if that evolves; no sample in hand can tell the two apart. No derivation of the number is claimed or promised.

Notes for whoever adopts it:
- The record already says this in other words: kappa "an empirical boundary condition this class of actions cannot derive" (README, standing rev. 8 of 2026-09-06, k01 to k04, DOI 10.5281/zenodo.22559892), and the 2026-10-06 reading that a0 follows the dark-energy density. The draft adds the measured windows and the word "lock".
- "Follows the dark-energy density" is a statement about the law. The adopted action holds a0 constant (AZT1). On the critical-density footing the same lock would make a0 follow H(z), which A0ZB3's primary row puts outside its 95 % interval (row-dependent); the draft therefore names the footing with each number.
- The agreement clause rests on LCK3: CONSISTENT on both footings, p 0.32. With statistical errors only, LCK3 reads TENSION (p 0.006), so the clause holds only with the systematic errors. Distances are the leading candidate on record for the spread.
- The clause says the data sets agree with each other, not that each agrees with 1/2 (corrected after the audit). The pulls of 1/2:
  - from the canonical mean: 0.8 sigma;
  - from the alt mean (0.377 +- 0.044): 2.8 sigma;
  - from WALLABY: 2.2 sigma (canonical) and 3.2 sigma (alt).
- The Milky Way row is fragile to its level term (LCK3 RESULT section 3).

## 2. Places where a derivation is promised or implied
`PLACES.md` is the full list. It comes from a read-only sweep by an Opus agent of README.md, STANDING.md and `deepseek_push/another_kappa_attempt/paper/kappa_half_flagship_2026.tex` (v1.21). The lead checked the title, abstract, highlights, the four PROMISE lines and README lines 11 and 113 at source. The sweep records the sha256 of each file.

| file | PROMISE | IMPLIES, current text | IMPLIES, dated history | lines that say "fitted / not derived" correctly |
|---|---|---|---|---|
| README.md | 0 | 7 | 48 (42 of them DOI index rows) | at least 44 |
| STANDING.md | 0 | 0 (the Revision 13 block is clean on kappa) | 6 | at least 20 |
| flagship v1.21 | 4 | 19 | 1 | at least 12 |

**The current places a reader meets first:**
- flagship title (lines 20-22): "a thermal-vector derivation";
- flagship abstract (31-35) "gives the complete derivation", and Highlights (100-101) "derived given TVP-1 and TVP-T ... no fitted number". The flagship states the conditions: derived inside the thermal-vector completion given its postulates TVP-1 and TVP-T, and fitted in the frozen theory (lines 82-83, 216-219, 1273);
- README line 113: "κ = ½ is derived inside one completion and stays fitted in the frozen theory";
- README line 11, the page headline: "set by the dark-energy density";
- README line 717 (working rule 1): "horizon-derived a₀" (STANDING line 1510 has the same words in a dated section);
- README line 731, the first badge: the flagship title, at v1.11.

**The four PROMISE lines are all in the flagship** (382-383, 938-940, 953-956, 1275-1276). Each names an open step whose solution would turn the conditional derivation into an unconditional one: why the bath scale carries no 2 pi, and deriving TVP-1 and TVP-T from an action. The SHO swing of 2026-12-21 found no derivation by any route (SWING_SUMMARY.md), so the reading under test would turn these from promises into open questions.

**a0(z) wording** (the adopted action gives a constant a0, AZT1):
- STANDING lines 112-113 keep "the a₀(z) prediction" in the current block.
- README line 511 says "derived a₀(z) law".
- README line 539 says "ties a₀ to the dark energy's equation of state".
- The rest are dated history (README 16, STANDING 3).

Nothing here is changed. The flagship's conditional derivation and the coupling reading can stand together only if the title and highlights carry the condition as plainly as lines 82-83 do. That is Carl's call.
