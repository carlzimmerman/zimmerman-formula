**ANSWER**

The simplest rule uses only a+b and one fixed scale. It misses a clear dependence on the object's make-up. The scale at which y departs from a+b is not the same for all objects: it rises with the stuff-1 fraction A/(A+B). One constant is enough to capture most of this. A second constant (a power) helps slightly, at about the 2-sigma level. A third is not needed.

**Method**
- I fitted log10(y) by generalised least squares.
- The error model was a per-object shared error of 0.11, a radially correlated part of 0.07 and a point error of 0.025. I repeated everything with 0.13 / 0.03 / 0.036, and the conclusions did not change.
- Every formula was refitted 63 times, leaving out one whole object each time.
- "Misfit" is the mean |log10(y/f)| within an object, averaged over the 63 objects.
- Constants' errors are jackknife over objects.

**Reference: simplest formula, one constant**

`(a+b)/(1-exp(-sqrt((a+b)/c0)))`, c0 = 1.165 ± 0.15
- Misfit is 0.154 (0.156 left out).
- Its mean residual per object runs from -0.18 ± 0.04 dex for A < 0.3 to +0.11 ± 0.02 dex for A > 3.

**Formula 1 (best)**

`(a+b)*(0.5+sqrt(0.25+c0*(A/(A+B))**c1/(a+b)))`

c0 = 3.145 ± 0.30, c1 = 1.48 ± 0.14
- Misfit is 0.0960 in sample, 0.0981 left out.
- Gain over the simplest formula is 0.0584 in sample and 0.0583 ± 0.0113 left out, so about 100% (± 19%) survives.
- Chi-square gain left out is 106 ± 24.

**Formula 2 (most economical, one constant)**

`(a+b)*(0.5+sqrt(0.25+c0*(A/(A+B))/(a+b)))`

c0 = 2.336 ± 0.18
- Misfit is 0.1032 in sample, 0.1043 left out.
- Gain is 0.0512 in sample and 0.0521 ± 0.0088 left out, so about 100% (± 17%) survives.
- Chi-square gain left out is 97.5 ± 20, with no more constants than the simplest formula.
- Far out, where a+b approaches (A+B)/r², this gives y → sqrt(c0*A)/r. Stuff 2 then drops out of the leading term and only the amount of stuff 1 sets the outer value.

**Formula 3 (saturating version, two constants)**

`(a+b)/(1-exp(-sqrt((a+b)/(c0*minimum(1,(A/B)/c1)))))`

c0 = 2.19 ± 0.17, c1 = 1.83 ± 0.26
- Misfit is 0.0945 in sample, 0.0963 left out.
- Gain is 0.0599 in sample and 0.0601 ± 0.0113 left out, so about 100% survives.
- It has the lowest misfit, but I rank it third. The kink is ad hoc, and its advantage over the one-constant rule fell from 9.9 ± 5.4 to 1.8 ± 7.5 (left-out chi-square) under the other error model, where c1 also became poorly determined (± 0.9).

**Are the second and third constants needed?**
- **Second constant (the power c1): marginal.** Formula 1 beats the one-constant A/(A+B) rule (exponential shape) by 0.0073 ± 0.0047 in left-out misfit and by 10 ± 5.5 in left-out chi-square (13 ± 5 with the other error model). Formula 2 itself is within 0.0012 of that rule. If you want only what is firmly established, use Formula 2.
- **Third constant: no.** Added to A/(A+B)^c1, a free scale on a, a free curve shape, a power of A+B or a power of r changed the left-out misfit by between +0.0024 worse and essentially zero.

**What the misfit does and does not depend on**
- **A, B, A+B, A/B:** each correlates with the residuals of the simplest rule (rank correlation 0.61 to 0.66), and they are strongly correlated with each other. As a single power of the scale, A/B and A do about equally well (left-out chi-square gains of about 83 and 81). A+B is weaker (73) and B weaker still (53). The fraction A/(A+B) is best (about 100). After Formula 1's type of correction, no significant trend with A, B, A/B or A+B remains (p > 0.09).
- **r:** no useful dependence. Added to the A/(A+B) rule, the power of r is 0.001 ± 0.032.
- **(A+B)/r²:** no useful dependence. **(A+B)/r:** a small gain on top of Formula 2's type (0.0056 ± 0.0019, power 0.087 ± 0.023), comparable to the second constant and not clearly separate from it.
- **Scale of a:** 1.09 ± 0.04 with the one-constant rule and 1.11 ± 0.04 with the power. This is only suggestive and gives no secure left-out gain.
- **Curve shape:** the square-root form and the exponential form are indistinguishable here.

**Cautions**
- I tried roughly 60 forms on the same 63 objects. Leaving out objects guards against fitting constants to noise, but not fully against choosing the form. The basic A/(A+B) effect is far too large for that to explain; the ranking among my three formulas is not.
- The effect is carried largely by objects with small A. Using only objects with A > 0.5, it has the same sign and similar constants, but the chi-square gain falls from about 93 to about 15.
- The table cannot separate a true dependence on A/(A+B) from a systematic error in y (or in b) that grows towards small, stuff-2-rich objects. A shared bias of about 0.2 dex in those objects would look the same.
- About 0.12 dex of object-to-object scatter remains, close to the stated error, so there is little left to explain.

RECOGNISED: yes. It looks like galaxy rotation curves: the observed radial acceleration against that expected from stars (stuff 1) and gas (stuff 2). The two curve shapes I used are standard ones in that field, so the choice of shapes was not blind. The A/(A+B) dependence came from the fits to the table.
