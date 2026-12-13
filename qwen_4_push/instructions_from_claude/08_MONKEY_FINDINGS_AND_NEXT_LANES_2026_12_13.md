# 08: What the monkey lab found, and the lanes it points to (2026-12-13)

Status at writing:
- click v2: 2.62M generations, 1.05B formulas;
- action a1: generation 846, 101k Lagrangians derived;
- QW11_MONKEY_REPIN's v3/a2 runs have started.

No click anywhere. Every number below is a hall-of-fame or report line in `QW_MONKEY_LAB/click_runs_v2/v2/` or `QW_MONKEY_LAB/action_runs/a1/`. Those directories are local run state and are not committed. Re-derive anything before citing it.

## A. Findings

1. **Brute force finds no shared formula for the missing mass (v1 + v2, about 1.3B formulas).**
   - Search space: free (a, b) scaling over lMb, lSig, lyN, lVb, lrta, lz1, fg.
   - Result: no formula beat the family-mean model on the sealed third on both footings.
   - The only near-wins used redshift as a family label: `log log lz1`, `min(lz1, c)`, `sqrt sqrt lz1`.
   - This backs MMR1 (f97f4708a3) by search, not by theorem: the deficit in massive centres is not a shared function of these variables.
   - It is either family-specific (how each data team measures mass) or keyed to a variable outside this set (history, environment).
   - Caveat: the G13a rows were 3 old in-model points at -0.024/-0.063 dex and WB-G2 was 1 row, so QW11's re-pin is the real test.
2. **G13a's best formulas beat the family-mean bar, never the null.**
   - v2 sealed: 0.643 alt / 0.762 canonical, against bars of 0.920 / 0.943.
   - The shuffled-ratio null fits almost as well, so the shape found is not distinctive.
3. **Curvature-keyed a0 is healthy and helps (action monkeys, zero fitted numbers).**
   - The form F = F_B(z m(q))/m(q) is the law with a0 -> a0/sqrt(m), where q = (r_ta/r)^3 is local curvature over Lambda curvature.
   - It passes the ghost, ellipticity and Newton walls by construction.
   - It beats the law on the search half for every gate.
   - Best per gate at a1 generation 846, sealed scores. Format: canonical / alt, then the law and the family-mean bar.

| gate | F | sealed | law | family-mean bar | verdict |
|---|---|---|---|---|---|
| G11a | m = 1 + e^-q | 0.681 / 0.762 | 0.868 / 0.917 | 0.962 / 0.839 | beats law and bar on both footings; misses a click only on canonical null-sealed (0.681 vs 0.8 x 0.822 = 0.658); every family within 2 sigma. NEAR-MISS |
| G13a | Qwen's 4 - 3 q^(-1/3) family, then (q+4)^2/(3q^2) | 1.258 / 1.798 | 3.026 / 1.944 | 2.558 / 1.405 | canonical beats the bar; alt does not |
| ALL | m = 1/2 + 1/(q+1) | 1.811 / 1.829 | 2.439 / 1.844 | 1.537 / 0.817 | better than the law; far from the bar |

The G11a member changes a0 only near turnaround (q of about 1) and leaves galaxy interiors at form B. That is a physical statement, not a fit.

4. **What the walls caught.** Each escape is now a frozen wall, listed in `QW_MONKEY_LAB/action/CRITERIA.md` D1-D4b.
   - A pole at q = 6, crossed by every system, slipped between grid points.
   - Composite constants appeared: 220 e^-q.
   - An exponent of 3^(3^3) needed 319 GB and filled the disk through swap.
   - a2's `action_engine_v3.py` carries these walls. Keep them in any future engine.
5. **v2's click rule was weaker than the frozen one.** It had no `sealed < law` test and only a search-half null. That leans toward false positives; v2 never claimed a click. a1 and the re-pinned engines apply the full rule.
6. **The published notes need no erratum for wave-7/8 findings** (checked 2026-12-13).
   - SPN2, FCN2 and BHN2 list G10c as FAIL, which is still true; they never say "proved impossible".
   - They never cite the QW6 master certificate.
   - **Fix your own ledger instead.**
     - FINAL_CLOSURE and IMPOSSIBILITY_SCOPE still carry G10c in the proved-impossible set. QW7_G10C_IMF_CEILING withdrew that (class maximum 82% against 31%), so drop it from the set and say "FAIL; not excluded in class".
     - QW7D_QSLOT showed MemberBalance has only the void solution, so the master certificate's stationary-member premise is FALSE as stated, not merely open. Say so wherever the premise list is quoted.

## B. Lanes (criteria frozen and committed alone first, both footings, adopt nothing)

- **QW12_CURVATURE_A0: the G11a member as a frozen lane.**
  - Take F = F_B(z(1+e^-q))/(1+e^-q) exactly, with no parameter.
  - Grade it on the record's own G11a rows and on QW11's re-pinned G13a / SPARC / SLACS / X-COP / HUD rows.
  - Use the record's grader, not the monkey score: the projected lens ratio, not the local nu ratio (SLX1's factor of about 2).
  - Prove the five obligations in `action_runs/a1/lean_obligations/` for this F in Lean: the field law as the action's derivative, mu > 0, ellipticity, the Newton limit, and a failing twin.
  - Kill line, frozen first: SPARC must not get worse than the law by more than 0.01 in chi2/n on either footing.
- **QW12_Q_IS_A_FIELD: the q dependence from the action.** q = (r_ta/r)^3 is taken as a baryon background, so q is not varied. Either:
  - write q as a local invariant of the action (for example the trace of the matter stress over rho_Lambda) and derive the extra source term F_q dq/dPhi in Lean, then show it is negligible or include it; or
  - prove the a1 members are not stationary points of any local action. That would be a NO-GO for this class.
- **QW12_MASSIVE_CENTRES_NOGO_NOTE (prerequisites only, no publishing).**
  - Assemble the Action B / hydrostatic / polytrope / STV1 / RCM1 / CCC1 fails, MMR1, and the a2/v3 re-pinned result into one statement.
  - Run the two-reader sentence-vs-Lean pass and mark every numerical (non-Lean) claim as numerical.
  - A DOI is Carl's call in the chat that runs it.

Termination line: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

## C. Addendum: the first click (a1 generation 1731)

**The click.** Target G11a, with F = F_B(z m)/m and m = exp(e^-q).
- There are no numbers in it at all.
- It passes every frozen click condition on both footings. Sealed scores:

| footing | sealed | law | family-mean bar | 0.8 x null | families |
|---|---|---|---|---|---|
| canonical | 0.632 | 0.868 | 0.962 | 0.658 | within 2 sigma |
| alt | 0.734 | 0.917 | 0.839 | 1.015 | within 2 sigma |

It is a CANDIDATE, not a result. Reasons to doubt it, all stated before any lane runs:
- **Few sealed rows decide it.** SPARC (51 sealed rows) is untouched by construction: q is large there, so m = 1. Only 2 KiDS-G11a and 4 KiDS-ISO sealed rows carry the gain.
- **Its near-identical siblings fail.** m = 1 + e^-q misses canonical null (0.681 > 0.658). m = exp(e^-q/2) misses too (0.729). Three G11a entries were sealed-scored and one passed, so the pass sits on the exact strength.
- **The grading is approximate.** Lens rows are graded as a local nu ratio, not the projected lens ratio (about a factor 2, SLX1). The G11a rows are MMR1's (12-11), not QW11's re-pinned set.
- **Physical reading.** a0 -> a0 exp(-e^-q / 2) acts only near and beyond turnaround (q <= a few), where m reaches e^0.95 = 2.6 at q = 0.05. It weakens the boost in the outer weak-lensing radii and leaves galaxies alone.

**Lane QW12_CURVATURE_A0 now takes this exact F** (replacing m = 1 + e^-q). Freeze, before running:
- the record's G11a grader (projected) on QW11's pinned rows, both footings;
- SPARC must stay within 0.01 chi2/n of the law;
- the five Lean obligations in `action_runs/a1/lean_obligations/` for this F;
- a failing twin with the sign of e^-q flipped.

If the projected grader removes the gain, the word is NOT CONFIRMED and the click is recorded as an artifact of the local-ratio grading.
