# BHS1 A8 — proposed patch for DRV1 row S18 (NOT APPLIED; DRV1 owns its files)

Replace S18's reason (A7's note, which DRV1 A18 kept OPEN for section-level locators) with:

> **S18 (static spherical black hole of (A)): PROVED MODULO HILBERT (cited by equation: Carroll gr-qc/9712019
> (4.66); D41 proved).**
> - The chart and the field equations are BHS1 A5 (`BHS1/Covariant.lean`).
> - The matter variations are BHS1 A6 (`BHS1/Variations.lean`).
> - D41 in full is BHS1 A7 (`BHS1/Stationary.lean`): the combined first variation, the chart identity with explicit
>   flux, int div J = 0, and the interchange of d/d eps with the integral.
> - The total first variation of (A) is 0 at the PG Schwarzschild-de Sitter stealth hole
>   (`stealth_action_stationary`). This holds for every compactly supported smooth variation, with symmetric
>   delta g^mn, inside the chart domain.
> - The one cited statement is `HilbertIntegrated`:
>   - Sean M. Carroll, "Lecture Notes on General Relativity", arXiv:gr-qc/9712019v1, ch. 4, pp. 114-116, eqs. (4.56),
>     (4.61), (4.65)-(4.67);
>   - original: Hilbert, Nachr. Ges. Wiss. Goettingen (1915) 395-407.
> - BHS1 A8 compares the premise with (4.66) term by term and finds it exact. The additions are the Lambda term,
>   through (4.65), which Lean proves as `Sg_line`, and the factor 1/(4K). The variation class is a subclass of
>   Carroll's. The Ricci convention matches (4.60).
> - Checks: standard axioms only (122/122), zero sorry; the MUTATE twin fails.

Reading for A14's words (DRV1 decides):
- DRV1 A18 (8b48745610) withheld the word only for the section-level locator.
- The locator is now at equation level, and the premise matches (4.66) with no extension: A8 removed the
  non-symmetric extension.

Counts: this patch changes no count by itself; S18 moves only if DRV1 applies A14's word.
