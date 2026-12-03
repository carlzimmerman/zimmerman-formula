# Owner decision, 2026-12-03i (about 20:55 UTC): DR4EA1 field samples restricted to G < 17

Written by the DR4CS1 / DR4EA1 side session on the owner's answer in its own chat; committed alone, before any field star's
epoch data is used (only phase A's 20 K0 field stars had been fetched). kappa = 1/2 FITTED; footings never pooled; not
theory closed. Nothing adopted.

## The question and the owner's answer (verbatim, the option label he selected)

Shown: every pair star is brighter than G = 17 (registered cut 2), but the frozen field rule (draft section 1.3) has no
magnitude limit, so only 9,374 of phase A's 20,000 field stars and 5,801 of phase B's lie in a G cell that a pair star
can fall in; proposal: restrict both field samples to G < 17, keeping the same frozen random order and the size 20,000.
Answer: **"Yes, G < 17 (Rec.)"**

## What is decided

Phase A field: the section 1.3 field of the 12-02 base extract, in the frozen `default_rng(20261206)` order, keeping only
stars with phot_g_mean_mag < 17; the first 20,000 of those. Phase B field: the same on the shell base extract with
`default_rng(20261208)`. Injection subsets: 5,000 of each by the existing rules (seed 20261207). K0 = the first 20 of the new
phase A field order. Controls (decision 2026-12-03g), catalogue lists, thresholds, FAR, pass marks and words unchanged.
