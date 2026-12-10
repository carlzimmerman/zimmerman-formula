# Carl's decision 2026-12-10: apply the forward erratum for the tilt sign of the C5 clock composite

Asked in chat: whether to apply, as append-only notes, the erratum candidate written by FPC1 addendum A6
(`closure_2026_12_10/FPC1_first_principles_chain/RESULT_A6.md`, section "ERRATUM CANDIDATE"). Carl's decision
(2026-12-10): apply it.

What is decided:
- The C5 composite on the record, psi = Phi - xi_t - |grad xi|^2/2 (ZBS2 `zbs2_q1.py` line 67), carries a tilt-sign
  slip. The covariant composite is psi = Phi - xi_t + |grad xi|^2/2, with the charge's flux -grad xi N.
- Form B's own reductions (FLH1, JSS1, SMF1) already carry the correct sign and are not touched.
- An "ERRATUM 2026-12-10 (forward, append-only)" section is appended to: ZBS2 RESULT.md; FPC1 RESULT_A4.md; DSC1
  CLUES.md; OCS1_outside_charge_class RESULT.md; and, in the other stream's folder,
  `deepseek_push/AGENTS_2026_12_10/SPINE3/RESULT.md` and `DERIVE_LEAN/REPORT.md`. MUK_CENSUS's frozen criteria are not
  edited; a separate note file sits beside them.
- No script, Lean file, criteria file or graded number is edited or re-run. OCS1's row F1 is expected to be unchanged
  (its identity is sign-free) and was not re-run.
- Changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. Information only; adopts nothing.

Origin of the finding: an outside review of the chain's equations raised the sign; FPC1 A6 checked it per carrier
(origin 04d029ea47).
