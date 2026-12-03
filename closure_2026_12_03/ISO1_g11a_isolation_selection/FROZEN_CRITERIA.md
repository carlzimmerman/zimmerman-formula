# ISO1 — FROZEN CRITERIA: G11a with the model stack conditioned on B21's isolation selection

- Committed ALONE, before any script or number of this lane.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is never a
  particle. Adopts nothing.

## The question

B21's Fig-3 lenses are the ISOLATED KiDS-bright galaxies. The G11a model (KRR1's harness, rule 6's layout, FBR1 A2's
counted-once fix) is built from three inputs:
- (i) mass bins over all 181,477 lenses in `lr_lenses.npz` (KRR1 lines 148-157);
- (ii) neighbour excess counts from SLS1's host-free set of 40,667 lenses (dmin >= 230 kpc; `sls1_nb.npz`, ex230);
- (iii) a two-halo term with an unconditioned bias.

None of these is conditioned on B21's isolation rule.

## The rule (exactly as the data paper states it)

1. Quote B21's isolation criterion verbatim, from the paper (Brouwer et al. 2021, A&A 650, A113) or from the staged
   README (`real_research/data/lensing_rar/brouwer2021_rar_README.txt`).
2. Identify the record's isolation flag that implements it (`cfg96_isoflags.npz`, f20 / f30) and check it against
   the quote:
   - the flag's isolated count must match B21's stated isolated-lens count, or the record's earlier use of it;
   - if they disagree, the word is NO VERDICT.

## The regrade (only these changes; harness, layout, corners and words as in FBR1 A2)

- **(i)** The mass bins and medians are taken over the isolated lenses only.
- **(ii)** The neighbour excess counts are recounted around the isolated lenses with SLS1's own counting code (W 230,
  real minus background).
  - SLS1's code must first reproduce `sls1_nb.npz`'s ex230 for its host-free set exactly (known answer).
  - Isolated lenses have no neighbour above B21's mass fraction within B21's radius, so the recount applies that cut
    by construction.
- **(iii)** The two-halo term is unchanged and reported. It is a favourable-corner option only, as in KRR1.
- **The counted-once fix of FBR1 A2 stays:** neighbours inside r_ta carry their baryons only.
- **Words per footing:** PASSES / NOT DECIDED / FAILS by KRR1's logic, with the c, m and p variants.

## Checks

- Reproduction: with (i) and (ii) set back to their old inputs, `fbr1_g11a_audit.json`'s R6cX CENTRAL chi^2 is
  reproduced exactly.
- Twin: an isolation flag shuffled across lenses must change the counts, and the run must report it.
- Second route: the isolated count per mass bin by direct numpy counting.

## Working rules

- nice 17, at most two workers. The agent writes only in this folder and commits nothing. No home paths.
- Deadline 16:40 UTC. Not finished means NOT EVALUATED.
