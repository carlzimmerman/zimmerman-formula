# NWT21 DEPARTURES

Made after the first run (`nwt21_FIRSTRUN.out`). None changes a chi^2, a word or a rule.

1. **A control had the wrong closed form.** I had written sqrt(2 sqrt2 - 2) for the disc ratio at R = b, which uses only the in-plane
   part of g_N in the size. Rule R2 as frozen uses the full |g_N| just above the disc; its closed form is sqrt(4 - 2 sqrt2) = 1.082, which
   the code already returned. The control was corrected, not the code. The other reading would give 0.910: also not 1.
2. **The pair mismatch was divided by the smaller force** while the text said the larger. Corrected: 0.537, not 1.160.
3. One line added: the radius of the hand switch as an acceleration, to show that every lensing point lies in the authors' domain.

Not blind: the half-lensing result of another theory (+403 to +498) was known before freezing, as CANDIDATES.md says. The nuisance
treatment and the breaker were fixed before they were computed.

The first draft of the Lean file had one leftover tactic (exit 1); no statement was changed.
