# REDTEAM_MASS1: can the data teams' own mass assumptions absorb the deficit? (frozen before any number)

**Rows.** The monkeys' MMR1 rows (f97f4708a3), both footings, never pooled.
- R is the needed mass over the form-B mass.
- For a changed baryon mass M_b' at the same radius: y' = y M_b'/M_b and R' = R nu(y) M_b / (nu(y') M_b'), with nu = 1/2 + sqrt(1/4 + 1/y).

**SLACS (70).**
- The rows use Chabrier stellar masses; this was checked, and they match Auger+2009 logM_Chab.
- Alternative: each lens's own Salpeter mass, Auger+2009 logM_Salp, from the local `slacs_auger2009_lenses.tsv`. Gas is taken as 0.

**X-COP (12).** Two published-range alternatives, each applied alone and both together, in the directions that shrink the deficit:
- stellar mass doubled, with stars taken as 15% of baryons at the row radius (an upper bound; ICL included). M_b' = 1.15 M_b.
- hydrostatic bias b in {0.0, 0.1, 0.2}: needed mass x 1/(1 - b). This RAISES R; it is reported to show the direction.

**Words, per family per footing.** The deficit is the weighted mean log R, sigma_eff^2 = sig^2 + 0.10^2.
- ABSORBED: the alternative brings it within 2 x its standard error of 0.
- PARTLY: it falls by at least 50% but stays outside.
- SURVIVES: otherwise.

The family word needs both footings to agree, or it is SPLIT.

**Controls.** The Chabrier SLACS row (no change) must reproduce the stored log R exactly. M_b' = M_b must give R' = R.

Termination line: kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
