# ELV2 — departures from FROZEN_CRITERIA.md (origin 10a6ab2e8a)

All post hoc, written before the RESULT words. None changes a frozen target, word or prediction.

- **D1 (post hoc: wiring to ELV1 A1).** ELV1 addendum A1 landed on origin while ELV2 was being written
  (e4716ef59b; DRV1 patch 2 at 300abbd6c0). A third module `ELV2/Wire.lean` imports `ELV1.FormB3` and proves
  `stationary_unique`: two stationary points of form B's 3-D action on a box (A1's sense) that agree on the boundary
  agree on the box. Criteria section 0 said ELV2 imports nothing from ELV1; this stays true of `ELV2.Monotone` and
  `ELV2.Unique`, which carry B1-B4. Only `Wire` imports ELV1. Information; it does not change the B words.
- **D2 (post hoc: extra theorems).** (a) `strong_is_weak_on` generalizes B3 to fluxes that are C^1 on an open set W
  containing the box; `strong_is_weak` (the frozen B3, flux C^1 on all of R^(n+1)) is its W = univ case. D1 needs
  it, because A1's flux is proved C^1 only where grad phi != 0. (b) `id_strictMono` and `poisson_unique`: the
  identity flux is strictly monotone, so the linear Poisson problem with Dirichlet data has at most one solution on a
  box. This covers the Newtonian potential and QUMOND's second (linear) step. Not frozen; information.
- **D3 (MUTATE harness bug, first run).** The first run of `elv2_mutate.py` compiled the M1 twins with a header that
  opened `MeasureTheory`, which `ELV2/Monotone.lean` does not import. Both M1 copies failed on that line
  ("unknown namespace `MeasureTheory`"), so M1 read MISMATCH. M2 and M3 read AS PREDICTED. This was a harness error,
  not a Lean result. The fix gives each twin its own header (M1 opens `Finset` only). The rerun reads ALL AS
  PREDICTED (`elv2_mutate.out`). The first run's output was printed, not stored; its lines were:
  `M1 control: exit 1 | unknown namespace MeasureTheory`, `M1 mutant: exit 1`, `M1: MISMATCH`, `M2 control: exit 0`,
  `M2 mutant: exit 1 (unknown identifier hbd)`, `M2: AS PREDICTED`, `M3 control: exit 0`,
  `M3 mutant: exit 1 (unknown identifier hJ)`, `M3: AS PREDICTED`.
- **D4 (build note).** `lake build ELV2` built the three ELV2 modules and replayed the cached DRV1 / ELV1 modules
  (`elv2_build.out`: "Replayed ELV1.Variation3", "Replayed ELV1.FormB3"); their warnings are replayed style linters.
  No ELV1 or DRV1 source was edited.
