# QW12_CA0_LITE: reseal robustness of the a1 click (frozen before any number)

This is part 1 of instructions 09, run because Qwen is out of credits. It uses the monkey grader (local nu ratio) on the MMR1 rows. The record's projected grader and the Lean obligations stay OPEN.

**Objects.** Each is F_B(z m)/m:
- the click: m = exp(e^-q);
- sibling A: m = 1 + e^-q;
- sibling B: m = exp(e^-q/2);
- sign flip: m = exp(-e^-q);
- the law: m = 1.

**Test.** Target G11a (SPARC, KiDS-G11a, KiDS-ISO), both footings separately.
- 200 random seals, stratified per family as one third (seeds 1-200).
- For each seal, the object WINS on a footing if its sealed score is below both the law's and the family-mean bar (the bar computed on that seal's search part).
- Report the fraction of seals won on BOTH footings, per object.
- Also report the full-data chi2/n per family versus the law.

**Words.**
- ROBUST: the click wins at least 80% of seals, AND its fraction exceeds each sibling's by at least 20 points.
- ROBUST-NOT-DISTINCTIVE: the click wins at least 80%, but a sibling is within 20 points.
- FRAGILE: the click wins less than 80%.

The sign flip and the law must win at most 20%; otherwise the test does not bite and the word is VOID.

Termination line: kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
