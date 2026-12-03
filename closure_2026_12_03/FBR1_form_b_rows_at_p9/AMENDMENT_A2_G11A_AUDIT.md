# FBR1 AMENDMENT A2: an audit of G11a's mass budget under rule 6, with a regrade only if the rule itself requires one

- Committed ALONE, before any script or number of this amendment.
- Asked for by the lead session (candidate 3, 2026-12-03); the owner's words: "keep swinging lanes bro we need to find
  a crafty way to closure".
- This audit may not loosen a gate, tune a parameter to the row, or adopt anything.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## What the rule says (read before any number)

- **Rule 5:** "Counted once. A halo is made of the charge its region brought."
- **Rule 6:** outside R_3, "the rest of the system's share keeps the reference layout's shape".
  (`closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md` lines 24-30.)
- **The reference layout is a whole turnaround halo.** Its total mass to turnaround is "X M_b / (1 - FB)"
  (`closure_2026_11_10/SRH1_settled_radius_history/srh1_lens.py` line 4). Its cold mass X M_b to x_ta is therefore the
  whole cold charge of the lens's turnaround sphere, satellites and neighbours inside it included.
- **KRR1's two-halo term (a2)** already excludes r < r_ex, the lens's turnaround radius. **Its measured-neighbour term
  (a1)** gives every excess neighbour its own halo, at any separation s.

## The checks (each reported per bin and per footing; graded on the CENTRAL corner's inputs)

1. **Mean density.**
   - a1 uses SLS1's excess pair counts, real minus background (KRR1 `FROZEN_CRITERIA.md` line 29), so the mean
     density is subtracted by construction.
   - Numeric check: a uniform sheet gives ESD within 1e-6 of zero in KRR1's projection (`esd_from_M2`).
   - Word: CLEAN or NOT CLEAN.
2. **Counted twice.** For each B21 bin: the excess neighbours' baryonic mass at s < r_ta(lens) per lens, and the cold
   mass rule 6's layout gives them there, as a fraction of the lens's own X M_b.
   - r_ta(lens) is the layout's own x_ta x r_M at the bin's CENTRAL lens mass. KRR1's RRG1 r_ex is printed beside it.
   - The word is MATERIAL if replacing those neighbours' cold halos by their baryons alone moves the CENTRAL model of
     any radius group by >= 0.02 dex (KRR1's MU1 line). Otherwise it is NOT MATERIAL.
3. **The cosmic share.** The cold mass inside the lens's turnaround sphere, its own plus the neighbours' there,
   divided by X M_b.
   - If the ratio is > 1.02, the stack holds more cold mass in that region than the region brought (rule 5). The
     ratio is reported.

## Regrade (only if check 2 reads MATERIAL; the fix is the rule's own)

- **The fix.** Neighbours at s < r_ta(lens) carry their baryons only, as point masses. Their cold charge is already
  in the lens's reference layout, so it is counted once.
  - Neighbours at s >= r_ta(lens) keep their own rule-6 layouts.
  - Nothing else changes: harness, corners, words and variants are as in section 1 of `FROZEN_CRITERIA.md`.
  - No free parameter. r_ta is the layout's own.
- **Words, by the same logic as G11a:** PASSES / NOT DECIDED / FAILS.

## Checks of the audit itself

- **Reproduction.** With the exclusion radius set to 0, the patched harness must reproduce `fbr1_g11a.json`'s CENTRAL
  chi^2 for R6c on both footings, to 1e-9 relative.
- **Twin.** Doubling the neighbour counts inside r_ta must double the check-2 cold fraction, to 1e-6.
- **Second route.** The baryon and cold mass inside r_ta is recomputed by direct summation of SLS1's counts outside
  the harness (numpy), and must agree with the harness's value to 1e-9.

## Compute

One process, nice 17. The DR4CS1 scoring run keeps priority.
