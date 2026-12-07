# PSR1 blind-handling note 1 (committed alone, before any field table, prediction or sealed value exists in the lane)

About 20:45 UTC 2026-12-07 the coordinating session ran a text search in the built-in browser for another lane (EIM3,
X-ray masses of ellipticals). The browser tab is shared with the look-up agent, which had moved it to a pulsar paper
(Donlon et al. 2024, arXiv:2401.15808). The search therefore returned six sentences from that page to the coordinator.

## What the coordinator saw (in substance)

- that the paper gathers direct acceleration measurements for 26 binary pulsars;
- that parallax and the observed period derivative dominate the error on the line-of-sight acceleration, ahead of
  proper motion and the general-relativistic term;
- that one of its fitted potential models gives Oort constants in broad agreement with earlier measurements, and that
  the three models span a large range;
- that "larger masses" from its fits, if believed, would imply orbits that differ from those in potentials calibrated
  on kinematic data.

## What the coordinator did not see

No per-pulsar acceleration, period derivative, sign, table row, fitted density or Oort-limit number.

## Effect on the lane

- The criteria already state that the coordinator is not blind to the literature's headline. This is a second leak of
  the same kind, now from the page itself; it is recorded so the claim of blindness is not overstated.
- The prediction agent has no web task and was not exposed. The field tables and the evaluation script are still
  committed before the sealed values are opened, and the coordinator makes no choice in the prediction code.
- The tab was returned to the agent's page, the agent was told to re-check anything it read in that window, and the
  coordinator now uses a separate tab.
