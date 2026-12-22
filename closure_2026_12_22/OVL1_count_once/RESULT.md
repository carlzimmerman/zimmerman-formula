# OVL1: can the law and a full cold halo share a galaxy without counting the same pull twice?

2026-12-22. Carl's request (2026-12-21): the galaxy problem. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled.
Rules: `FROZEN_CRITERIA.md` (94614b7250), `FROZEN_CRITERIA_THRESHOLD.md` (0236588bbf), every change in `DEPARTURES.md`. Proofs: `OVL1.lean`.

## Verdict

**Not solved. But there is now a field equation in which the two share a galaxy, and a proof of what any such equation has to pay.**

1. **The equation works as mathematics.** One field energy gives "the stronger pull wins": ordinary matter feels the law or Newton's pull of everything, whichever is larger, never both added. One solution for every arrangement of matter, no extra wave, action equals reaction, galaxies stay in their halos.
2. **With nothing tuned it does as well as anything on record on the rows, and it is not enough.** It passes rotation curves (G10a), galaxy clusters (X-COP) and cluster shear (G13a). Groups and the Milky Way stay undecided. The wide lensing row G11a fails, as it does for every theory on record.
3. **Real discs strain it.** 3,968 edge-on discs do not bend toward their neighbours. The kindest reading is 2.6 errors off on canonical and 3.8 on alt. With the halo's own answer to its galaxy (post hoc, but it is what the rows use) 2.4 and 4.3, so alt would be ruled out.
4. **Two of its numbers are set by hand**, the strength and the power of the term that keeps structure from growing too fast.
5. **One improvement was tried, a threshold under the law.** It makes early growth exactly standard and needs almost no help from that term. But the law then ends 11 to 30 kpc out in a galaxy with its counted halo (`ovl1_fork.out`), and lensing gets much worse. By the frozen rule it is **not better**.
6. **The choice between the two is general (new, proved in Lean).** For any local field energy: if well mixed matter is left to Newton, then at the same pull no galaxy outskirts can feel the law. Either growth is normal by itself, or the law reaches past the point where a halo takes over. Never both.

By the frozen rule the sentence "the galaxy problem has a field theory" may **not** be said for either equation: word 2 is worse than "fails only G11a".

## The two equations

y = the pull on cold dark energy, y + u = the pull on ordinary matter and light; b, c = Newton's pulls of the two; F(x) = Int t^2/(a0+t), Fc(x) = Int a0 t/(a0+t), together Newton's x^2/2.

| | field energy | for parallel pulls | range term |
|---|---|---|---|
| first | U = Fc(\|y\|) + F(\|y\| + \|u\|) | g = max(law(b), b + c) | n = 8 (10 fails), xi 1.29e4 / 1.17e4, by hand |
| second | U + s a0 \|u\| | g = max(law(b - s a0), b + c) | n = 2, any xi above about 36 |

s = (1 - sqrt(1 - f))^2 = 0.00661 is not chosen: it is the least threshold that leaves matter in the cosmic mix (ordinary share f = 1/6.41) to Newton at every pull.

## Words

| | first, canonical | first, alt | second, canonical | second, alt |
|---|---|---|---|---|
| 1 theory | HEALTHY EXCEPT HAND | HEALTHY EXCEPT HAND | HEALTHY EXCEPT HAND | HEALTHY EXCEPT HAND |
| 2 rows | FAILS (G11a, groups R2500) | FAILS (G11a, groups R2500) | FAILS (G11a, groups R2500) | FAILS (G11a, groups R2500) |
| 3 attacks | HOLDS | HOLDS | BREAKS (E1) | BREAKS (E1) |
| discs | STRAINED | STRAINED | SURVIVES, no power | SURVIVES, no power |

HAND = T6 (fast bodies) and T7 (Solar System, a screen below about 30 pc), carried from SYN11A, not shown here. Groups: the grader says NO VERDICT, which is not the FOLLOW the criteria ask for. E1 (SPARC below 0.03 a0) is missed by the law alone and by halos alone too, so it tells nothing about which is right.

## Numbers

| test (line) | first | second | same halos, no law | law + halo added |
|---|---|---|---|---|
| G10a rms, dex (0.0660) | 0.0549 / 0.0581 | 0.0545 / 0.0560 | 0.0589 | 0.1251 / 0.1363 |
| G11a KRR (73.68) | **171 / 148** | **429 / 429** | **429** | **865 / 1015** |
| X-COP (0.05) | +0.002 | +0.002 | +0.002 | -0.087 / -0.097 |
| groups R2500 (FOLLOW) | -0.130 +- 0.055 | the same | the same | -0.233 / -0.243 |
| G13a, halos to 2 R200 (2) | -1.17, -1.34 / -1.06, -1.23 | -1.34, -1.52 / -1.33, -1.52 | -1.34, -1.52 | -8.5 / -9.3 |
| Milky Way, V(8.1), V(20) | 230, 213 / 232, 208 | 230, 214 / 231, 210 | 246, 216 | 277, 265 / 282, 270 |
| growth, total matter (2 per cent) | +0.67 at most | 0.000 | 0 | |
| isolated lenses, chi^2 (30.58; not in the criteria) | 17.0 to 27.5 in six halo set-ups | 33.7 to 96.2 | 33.7 to 96.2 | |

The isolated lenses (Li et al. 2023) are the one place where the first equation does clearly better than the same halos without a law, in all six set-ups tried. That is not proof: other halo settings let halos alone pass (NWT31's review), and the lenses lie at z 0.19 where the test uses 0.3.

Two far star clusters, information, no screen: Pal 4 (measured 0.88 +0.20 -0.17 km/s; Newton 0.64) first 1.10 / 1.20, second 0.93 / 0.97. Pal 3 (1.70 +- 0.34) first 0.93 / 1.04, second 0.74 / 0.77. The outside field decides, because the equation reads total pulls.

## The fork

`share_fork`, `fork_price`: let H(y, u) be any local field energy, convex or not, whose state is the one of least energy. If matter with share f of ordinary matter feels no extra pull at total Newton pull N, then at that N matter with a smaller share feels none along N.
Galaxies with full halos have less than the cosmic share of ordinary matter outside about 50 kpc (0.04 to 0.08), at total pulls of 0.07 to 0.004 a0. The cosmic web pulls with 0.01 to 0.06 a0. So the same pulls occur in both places, and a local law cannot tell them apart in the way one would like.
It needs a reason from outside the local pulls: a range term (first equation, by hand), memory, or dependence on place, density or depth of the well. The proof does not say that no such term exists. It says that it is needed.

Also proved: the rule fixes the energy for parallel pulls (`energy_fixed`), and a law that reads ordinary matter alone is impossible if the two kinds of matter always fall alike (`swap_unseen`).

## New and not new

Not new: the rule "the stronger pull wins" (CFG4, CFG34, DW2, MX1, NWT31 arm M), the parallel parent of MX1, the rest of the action (SYN11A, NWT9, NWT3, NWT26). New here: the energy for all directions with its proof of one solution, the tests, the threshold, the fork.
In print, nine papers on joining a MOND-type law with dark matter were read (arXiv 0811.3143, 0805.4046, 0901.3114, 0904.2935, 1005.3537, 1407.1207, 1507.01019, 1602.05961, 2305.19986). They add the two pulls, switch between them, keep the halo light, or have one pull only. None uses the stronger of the two, a threshold at the cosmic share, or states the fork.
Li and Zhao (0904.2935) come nearest: they argue that a switch must know both the local pull and the expansion rate. The older works these papers cite were not read, so this is "not found", not "first".

## What is weak

- Directions that are not parallel: the rule says nothing there, the form of U is the simplest convex choice.
- The disc test takes the bend of one median disc, scaled to each disc's own c/p.
- T6 and T7 are carried. Without the screen the Solar System fails for both equations.
- The cold part is a smooth fluid in most tests; its shells were followed only in round halos (D4).

## Files

`ovl1_exact`, `ovl1_count`, `ovl1_background`, `ovl1_growth`, `ovl1_round` (theory); `ovl1_rows`, `g13a/`, `ovl1_lens`, `ovl1_faint` (data); `ovl1_static`, `ovl1_shells`, `ovl1_push`, `ovl1_bend`, `ovl1_discs`, `ovl1_discs_response`, `ovl1_clusters` (attacks); `ovl1_fork` (second equation and fork by numbers).
Each runs as `python3 -W ignore -B <name>.py [threshold] [MUTATE]`; `threshold` is the second equation. Lean: `bash compile.sh`, `python3 -B check_lean.py` (25 theorems, standard axioms only; 25 altered copies fail and are proved false).

Termination line: OVL1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
