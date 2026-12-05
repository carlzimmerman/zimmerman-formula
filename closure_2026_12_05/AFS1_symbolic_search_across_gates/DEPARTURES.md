# AFS1 DEPARTURES (append-only; each entry committed alone before it is used)

> A hit is a description of data, not a theory; a null applies to this grammar, these leaves and this run length only.
> kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D1 (2026-12-05, before any search run): the hard filters are not applied to the planted runs

Seen at this point: no target value of any kind; only the frozen planted forms evaluated at the frozen filter points,
and the incumbent's gate-card known answers. The frozen P1 = sw(lm) sp(lx) is not zero at the Solar-System point: at
Mars lm is about -3.3 and lx about -3.7, so E is about 5e-8 and the anomaly g_N (10^E - 1) is about 2.5e-10 m/s^2
against the 1.4e-15 line. With the filters on, every engine would drop the planted truth from its fronts and the planted
test would fail by construction, not by the engine's power. So the G3 S2 and G6 filters are switched off in the planted
runs (enumeration P1N0 / P1N1, PySR P1 / P2) and in their recovery read; they stay on in every real and scrambled run
and read. The filters themselves are tested by the gate-card twin (section 5).

## D2 (2026-12-05, before any search run): the mutate check on the REAL fronts runs as the first step of the real read

Seen: no target value. Section 5 lists the mutate check (null margin 1e-6) on the real and scrambled fronts among the
controls read before the real read. To keep every real-front loss out of the controls stage, the controls read applies
it to the scrambled and planted fronts only; the real read applies it to the real fronts as its first step and refuses
to continue if any entry passes.

## D3 (2026-12-05, before any search run): gate-card wiring as built (G11c, G12, KiDS incumbent)

Seen: no target value; the incumbent's gate-card known answers (`gatecard_known.json`, all pass) only.
- **G11c** (lensing = dynamics) reads NOT COMPUTED HERE for every candidate: V3W's `w3_lensing.py` is not wired. The
  G11 roll-up for a candidate is therefore FAILS if G11a FAILS, else NOT DECIDED (G11b and G11c uncomputed). The
  incumbent's G11 stays FAILS through G11a, as recorded.
- **G12:** the Milky Way's in-plane Newtonian baryon field on CFG553's P2 + P5 grids is built with LFL1's own
  `baryon_profile` construction (V_b^2 = the sealed NFW-model V_c^2 minus G M_NFW/R, per baryon scale), not by executing
  CFG532's McMillan field as section 8 says. A candidate's model bands are recomputed from its curves (V at the radius;
  slopes by a log-log least-squares fit on the grid points in range); on the sealed form-B curves this reproduces the
  sealed bands within 0.08 km/s and 0.0013 in slope, and the sealed chi2 7.72 / 7.01 reproduce.
- **KiDS incumbent:** KRR1's `M3_formB(f, M_b, z, 3)` is evaluated at z = 0 for every bin (section 8 named no z).

## D4 (2026-12-05, after the controls ran and their first read was printed, before any real read): A1's null is taken WITHOUT the hard filters

Seen: the controls' read only (planted recoveries, scrambled losses, structure controls); no real-data loss. With the
hard filters on, the scrambled fronts keep few entries: PySR W3 keeps 3 per footing and PySR W0 keeps NONE, so N(k) is
infinite for W0 and A1 (L <= 0.9 N(k)) would pass any filter-passing real W0 entry by construction. The look-elsewhere
null measures how well noise can be fitted; the filters are a separate requirement that stays on for every real
candidate. So N(k) is now the best scrambled SEARCH loss at complexity <= k over ALL scrambled entries that are finite
on the search rows, with no filter. An unfiltered set contains the filtered one, so this null is lower (stricter) for
every engine.

## D5 (same time, same numbers seen): the structure tests read NO VERDICT on real data

The frozen structure control on P1 required lm and lx to be the only relevant leaves (Delta R^2_val >= 0.02 for both,
< 0.02 for the rest). It fails on both footings: ly 0.096, lphi 0.108-0.113, lrho 0.22-0.24, le 0.03. Cause, stated
after the fact: the six leaves carry four independent quantities (g_N, r, M_sys, g_e), and lx = (lphi - ly) - 2 lm + a
constant exactly, so dropping one leaf leaves it recoverable from the others and the drop-one Delta R^2 measures the
interpolant's retraining, not relevance. Section 5 names no consequence for this control; this lane applies the
planted rule by analogy: engine (a) reads NO VERDICT on real data, and its real-data numbers are printed as
information only. Engines (b) and (c) are unaffected (their planted forms were recovered).

## D6 (same time, same numbers seen): D4 cannot reach the enumeration's null

The enumeration applies the hard filters inside the engine (section 8), so its chunk files hold only filter-passing
entries and an unfiltered enumeration null cannot be formed without re-running it. The enumeration's N(k) therefore
stays the filtered one (every one of its 1,161-1,222 kept scrambled entries passes the filters); D4 applies to PySR
only. Stated so the reader does not take D4's "every engine" literally.
