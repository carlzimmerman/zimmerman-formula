# NWT4 DEPARTURES from CANDIDATES.md

All made after a first full run was seen. None moves a word toward a pass.

- **D1 (own transfer, B0).** At k = 10 alone some bands reach 0.95 because the crossing starts a sound wave that is caught at a lucky
  phase (1.37 on alt). The frozen line at k = 10 stays; the worst value over k = 1 to 10 is printed beside it. The planned scan to z_w 3000 stops at 640: the grower
  has no radiation. A linear-kick estimate (z_w about 3000 needed) printed in the first run was removed, since a large kick does not
  obey it.
- **D2 (walls crossed after z = 3).** The first run counted the 3 and 10 rho_crit walls as transfer failures. They are crossed at z 1.2
  and 2.4, so the line at z = 3 cannot see them. Corrected: own transfer is no longer a row L fails at every setting.
- **D3 (V's own rows).** The two layouts grade L, not V. V's static halo is HSX3's constant-stiffness run, so its stored G13a and G11a
  numbers are used, and the transfer is computed on eight values of K (added, counted).
- **D4 (word).** The word now names the rows per form, because V and L do not fail at the same ones.
- **D5 (MUTATE).** It also changes G13a, because removing the share leaves the law alone, which fails the clusters.

Tried in all: 4 forms, 2 heat readings, 2 layouts, 7 wall densities, 10 values of K (two set by SPARC, eight in the scan), 30 bands.

After the blind review (`../NWT4R_blind_review/REVIEW.md`, c82f10a854), all twelve corrections accepted:

- **D6 (word line).** "Spreading" is now V's alone. For L only conversion on contact remains, as a premise. FAILS AT is unchanged. The spreading
  part was always a fixed string from the lemma; nwt4.py now prints that. Its printed word still says "both forms".
- **D7 (undisclosed until the review).** The G10a arms omit the soft remnant that CANDIDATES item 6 named. The review computed it: every wall
  at 3, 10 and 30 still passes (numbers in RESULT.md).
- **D8 (label).** The 25th percentile of the wells is the shallowest quarter, not three quarters. The label in nwt4.py is fixed, which
  renames one key in nwt4.json; no number changes. The slip comes from HSX3, which was not edited. Comments in the two Lean files
  now say what the lemmas prove; both were recompiled.
