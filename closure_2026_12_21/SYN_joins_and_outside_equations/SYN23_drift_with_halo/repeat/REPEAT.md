# Blind repeat of SYN23: the Milky Way's drift if its cold dark energy carries momentum

2026-12-22. Separate program (tree gravity, `rp_tree.c`; the lead uses multipoles). Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.
Sections 1 to 6 were written before the lead's results were opened. Before that I saw the file names in the lead's folder once, by a stray listing, and no content; the coordinator's messages gave me no result.

## 1. Result

Drift at 40 to 120 kpc, km/s; z against 32 +- 4. Three ways to read the same stars (section 4 says why this matters).

| reading | footing | whole, SYN22's own fit | whole, plain rotation taken off | line of sight, from the centre | word |
|---|---|---|---|---|---|
| **S** (bends) | canonical | **28.2 +- 3.5, z 0.7** | 21.9 +- 3.9, z 1.8 | 29.6 +- 3.8, z 0.4 | **MATCHES** in all three |
| **S** | alt | **29.0 +- 3.6, z 0.6** | 22.2 +- 4.1, z 1.7 | 30.7 +- 4.0, z 0.2 | **MATCHES** in all three |
| **H** (stiff) | canonical | **7.3 +- 2.8, z 5.1** | 6.7 +- 1.6, z 5.9 | 6.4 +- 1.9, z 5.8 | **FAILS** in all three |
| **H** | alt | **8.6 +- 3.0, z 4.7** | 7.3 +- 1.8, z 5.7 | 6.9 +- 1.7, z 5.8 | **FAILS** in all three |

- H against the nearest other average (Li, 24.0): z 3.2 to 4.2. All sixteen side rows stay FAILS on both footings, in all three fits. The nearest to the edge is the Clouds with all the Stream's gas on alt, 13.9 by SYN22's fit, z 2.09 against Li.
  "Nearest" here is nearest in value. Taken as the smallest z it would be Bystrom (error 10.6), and that one row would soften.
- H also points the wrong way: north, (92, 50) canonical, where every survey says south.
- **S is not graded for FRAGILE.** Of the frozen side versions only the line of sight was done; it keeps the word. With a quarter less Clouds the drift is 22.3 by SYN22's fit (still MATCHES) but 17.2 by the plain fit (STRAINED). So by the plain fit "Clouds alone" (0.79 of the main mass) would probably turn the word.

## 2. H+, asked for by the coordinator during the work (not in the rules I was given)

As H, but every far star also gets the disc's own push: the stiff ball's acceleration minus the Clouds' plain pull at the disc's place.

| | SYN22's fit | plain rotation off | line of sight |
|---|---|---|---|
| canonical | 25.4 +- 3.8, z 1.2, MATCHES | 18.8 +- 3.6, z 2.5, STRAINED | 26.2 +- 3.9, z 1.0, MATCHES |
| alt | 26.4 +- 4.1, z 1.0, MATCHES | 20.4 +- 4.1, z 2.03, STRAINED | 27.3 +- 4.3, z 0.8, MATCHES |

The word depends on the fit. Between disc and stars the push cancels: what is left is the Clouds' pull on the star minus their pull at the disc. So H+ is the usual shortcut (each centre feels the other's plain pull), with the stiff path. The push today is 117 / 125 (km/s)^2 per kpc.

## 3. By distance and direction (SYN22's fit)

| kpc | 40-50 | 50-60 | 60-80 | 80-120 | 90-110 | toward (l, b) |
|---|---|---|---|---|---|---|
| S canonical | 16 | 24 | 34 | 43 | 44 | (-70, -78) |
| S alt | 17 | 24 | 36 | 43 | 45 | (-71, -78) |
| H canonical | 14 | 13 | 5 | 4 | 5 | (93, 56) |
| H+ canonical | 17 | 21 | 28 | 37 | 37 | (-54, -82) |
| Li et al. 2026 | | 18.1 +- 3.6 | 20.0 +- 4.4 | 44.0 +- 5.4 | | (-35, -38) |

S rises as Li's outer bin asks (43 against 44) but is too high at 60 to 80 kpc: 34 against 20 +- 4.4, about 2.5 errors (25 by the plain fit).
S points 65 degrees away from the primary's direction, 40 from Li, 17 from Chandra, 22 from Bystrom.

## 4. The frozen number has two readings, 6 to 8 km/s apart

"The disc's velocity against the mean of the stars, a rotation taken off, as in SYN22." The plain reading (mean velocity plus a rotation about any axis) equals the plain mean to 0.1 km/s. SYN22's program fits three more terms instead: turning about the axis, moving in or out, and moving over the pole.
The last one is not independent of a drift along the pole: averaged over the sky it has a net part along z. The Clouds' effect is mostly along z, so the two fits differ: 28.2 and 21.9 on the same stars. Petersen and Penarrubia fit terms of that kind, as far as I know (from memory, not checked), so SYN22's fit is probably the like-for-like one; I put it first for that reason, but I chose after seeing both. It is also the kinder one for S.

## 5. Checks

| check | outcome |
|---|---|
| K1 canonical, alone 3 Gyr | drift at most 0.25 km/s, mass inside 20 to 200 kpc within 2.2 per cent: **pass**, but mostly by construction: each tracer has a mirror twin (-x, -v). Without twins (250,000 tracers) the disc wandered by up to 2.8 km/s in the first 750 Myr, over the 1.5 limit; that run was stopped |
| K1 alt | **not run** |
| K2 textbook, bending | first try, frozen comparison **not met**: 32.9 / 33.6 with SYN22's own recipe and fit, against 28.1 / 31.7. See below. Repaired comparison 29.9 / 30.7: **pass** |
| K2 textbook, stiff | 2.35 by the plain fit (asked 2.7 +- 1.5): **pass** (4.6 by SYN22's fit; 2.7 came from a plain fit) |
| K3 momentum | 0.12 per cent of the Clouds' on both footings: **pass** |
| K4 a quarter of the tracers | 27.6 against 28.2, line of sight 29.0 against 29.6: **pass** |
| K4 half the time step | **not run** (cut off) |
| halo tables | equal to the hand rule inside R_3 to 1e-11; masses as the rules say |
| tree against direct sums | median error 0.2 per cent |

**On K2.** SYN22's control kept its grid in a box of half-width 320 kpc, and the Clouds start at 304 kpc, so part of their halo lay outside and pulled nobody. Its pair met 70 Myr late. When I copy that fault I get 29.9 / 30.7 and lose 5 per cent of the momentum. So 28.1 / 31.7 is probably not the right answer of that set-up; about 33 / 34 is. I looked for this only after missing the target.

**Start and today.** S canonical starts 241 kpc out, 74.5 km/s sideways, 1.97 Gyr ago; it arrives with 71.9 outward and 313.5 sideways (wanted 68.2 and 312.7). S alt starts at 217 kpc, 82.7 km/s, 1.75 Gyr ago; it arrives with 72.8 and 315.4. **That misses the 4 km/s rule by 0.6 outward**; the corrected run was lost. An earlier canonical run 21 km/s off outward gave 29.4 instead of 28.2, so this cannot turn the word.
The Clouds keep their halo: 7.7e10 Msun of their own inside 50 kpc against 7.4e10 at the start (canonical).

**Faults of mine, repaired before the numbers above:** a pull table that ended at 100 kpc; halo tails beyond the cut (runs in `parts/before_tail_repair/`, which also holds later runs whose start was not yet right).

## 6. What was left out, and objections

**Left out** (the computer restarted; long runs were not started again): for S every frozen side version, the Milky Way's mass and today's speed in the error, a full second start, half the time step; K1 alt.
The S errors are therefore put together: Clouds' mass from S canonical (used on alt too; these two runs miss today's speeds by up to 9 km/s), the Milky Way's mass and today's speed from H+, the second start from the quarter run. For H, "1.3 times farther out" was replaced by one turn earlier. No side version of H+ beyond those for its error.

**What would most easily turn the word round**
1. **How a halo answers a push.** This decides everything: 28 or 7. The theory does not say, so neither word tests form B as it stands. H+ shows that even "stiff" gives 7 or 25 depending on whether the stars are pushed too.
2. **The fit** (section 4): it decides H+, and the margin of S.
3. **The direction.** Only the size is graded. Along the primary's own direction S gives 9 km/s, not 32. As a vector it would miss the primary badly, though the surveys disagree among themselves by as much.

**Unphysical, or kind to the theory**
- H holds a ball of 2.2e12 Msun as rigid out to 400 kpc with the Clouds inside it. It is a limit, not a model, and it makes the fail easy.
- S treats cold dark energy as settled streams, which is just what an ordinary halo does. Its match is a match for any halo of this weight.
- The start is tuned to today's speeds, so the path is not a test. The arrival speed is touchy: with a quarter more Clouds, a run 41 km/s too fast outward gave 37, not 28.5.
- Round, isolated, no Andromeda, no survey footprint, no Sagittarius stream.

## 7. Files

`rp_halo_tables.py/.npz/.out` (inputs), `rp_tree.c`, `rp_lib.py`, `rp_S.py`, `rp_H.py` (H and H+), `rp_checks.py` (K1, K2), `rp_measure_two_ways.py`, `rp_far.py` (never run), `rp_queue.sh`, `rp_table.py` -> `rp_table.out`, `parts/`. Build: `clang -O3 -ffast-math -mcpu=native -shared -fPIC -o $RP_SCRATCH/rp_tree.so rp_tree.c`. Star files were in the scratch folder and are lost.

## 8. Added after opening the lead's `RESULT.md` and `syn23_drift.out`

Nothing above was changed after opening them. The lead's "main fit" is SYN22's fit.

| km/s | lead | repeat | | lead, plain fit | repeat, plain fit |
|---|---|---|---|---|---|
| S canonical / alt | 27.6 / 26.4 | 28.2 / 29.0 | | 21.7 / 21.6 | 21.9 / 22.2 |
| S by line of sight | 29.7 / 28.3 | 29.6 / 30.7 | | | |
| H canonical / alt | 8.4 / 7.3 | 7.3 / 8.6 | | 7.5 / 6.8 | 6.7 / 7.3 |
| H+ canonical / alt | 24.6 / 25.9 | 25.4 / 26.4 | | 18.8 / 20.2 | 18.8 / 20.4 |

**Every main word is the same on both footings: S MATCHES, H FAILS, H+ MATCHES.** The largest difference is 2.6 km/s (S alt), inside the lead's own scatter from the random draw. Directions and the rise with distance agree too.

**Where I disagree, or would write it differently**
1. **H+ depends on the fit, and RESULT.md does not say so.** By the plain fit it is STRAINED on both footings in both programs (18.8 and 20.2 in the lead's: z about 2.4 and 2.1). The table there should carry that.
2. **"Its direction (south, as measured)" says too much.** South is right, but S points about 65 degrees from the primary measurement's direction. Along that direction it gives 9 km/s, not 32. It does lie near Chandra and Bystrom.
3. **H's FRAGILE hangs on the word "nearest".** With the Stream's gas we find the same drift (12.8 / 13.2 there, 12.4 / 13.9 here). It is STRAINED if "nearest average" means the smallest z (Bystrom's wide error), FAILS if it means nearest in value (Li). The rule does not say which. The lead's reading is the more careful one and I would keep FRAGILE; my "stays FAILS in every row" holds only for the other reading.
4. **K2.** The lead passes with the mean of four draws using SYN22's starting speeds (30.1 / 31.1) and gets 36 with better settled ones; I get 32.9 / 33.6 and, settled, 35.3 by line of sight. Same picture. But RESULT.md does not name what I think is the other cause: SYN22's grid box cut off part of the Clouds at the start (section 5). The target 28.1 / 31.7 is itself off, so this check is weaker than PASS sounds.
5. **The lead's halos are about 5 per cent heavier:** Milky Way 2.37 / 2.41e12 Msun in H, against 2.25 / 2.28e12 here, which is what the adopted table gives inside 400 kpc plus the ordinary matter. I do not know why; perhaps a softened edge. It is worth a line. It moves the starts (285 against 270 kpc in H) but no word.
6. **Small mismatches between RESULT.md and its own output:** order 6 on canonical +0.3 in the text, +0.8 in the file; momentum "within 1.6 per cent", but 2.0 on canonical in the file. Both still pass.

**What this repeat does not cover:** S's side versions, half the time step and K1 on alt rest on the lead's program alone. So does everything about form B's action and SYN24, which I did not look at.
