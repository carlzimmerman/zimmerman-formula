# OPR3 -> DRV1 spine patch: row S14b (proposal only, not applied)

Information only; adopts nothing; moves no gate word or count; kappa = 1/2, 5.41 and L* are FITTED. The spine lane decides the
word. Source: `closure_2026_12_22/OPR3_health_row/RESULT.md`; axioms [propext, Classical.choice, Quot.sound].

## 1. Row S14b, add to the R^3 clause

> - (OPR3) Galaxy on R^3, centre included: for K psi_tt = div(G grad psi) with the record's `galG` and any measurable
>   0 < k0 <= K <= k1, every finite-energy start has exactly one weak wave for all times; its energy is >= 0 and
>   constant; int K psi^2 grows at most quadratically in t, so there is no growing mode (`OPR3.galaxy_health`; witness
>   `OPR3.galaxy_witness`; `OPR3.Medium.health` for every measurable, locally bounded, symmetric G >= 0). No smoothness
>   of the medium and no compact support are assumed. False for a negative medium (`OPR3.Twin.negative_medium_grows`).

Replace "conservation at the centre is OPEN (weak form)" (ELV1 patch 7) by "conservation at the centre PROVED (OPR3)".

## 2. A22 checklist, S14b

- Item 1: settled on the shell. Domain, gap and bounded inclusion are QW5's; that the inclusion is injective with dense
  range (QW5's R1) is `OPR3.Shell.inclusion_injective`, `inclusion_dense`.
- Item 2: the self-adjoint operator and its weak form on that domain are settled (`OPR3.Shell.shell_chain`). Reading the
  free inner face as a Neumann condition on the whole domain stays open (Gauss's flux formula on the ball, QW9).
- Item 3: settled by `SPINE4.S14b.medium_bounds`.
- Item 5: settled for the constant medium (ELV1 A5, `morawetzIntegrationW_proved`).
- Item 6: settled: false globally (`galaxy_hardy_fails`), true in the exterior (`galaxy_exterior`).
- Item 7: host settled (`host_morawetz`); galaxy open. Proposal: mark local energy decay "extra, not needed for the
  row's words", since ELV1 A6 fixed "no growing mode" as the meaning of healthy. The spine lane decides.
- Item 8: no longer needed for energy or growth; stays open as a causality statement.
- Items 4 and 9: unchanged, OPEN.

## 3. Word

S14b stays **OPEN** by A9: the quadratic action and its reduction to this equation off Minkowski (item 4) are computer
algebra and numerics with no named postulate behind them. Also to be written in the row: HLT1's post-Newtonian symbol has a
coefficient rho_tau that is negative in host-field lobes, which G >= 0 does not cover.
