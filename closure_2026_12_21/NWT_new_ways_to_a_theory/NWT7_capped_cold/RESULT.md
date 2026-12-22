# NWT7 RESULT

| | canonical | alt |
|---|---|---|
| **step 1, the mass profile** | **NO SPEC** (frozen grid) | **NO SPEC** (frozen grid) |
| step 2, what makes the cap | no word (runs only after a pass; rows below are information) | the same |
| step 3, the action | statement, no grade | the same |

**In plain words.** Suppose the galaxy law responds only to ordinary matter, and cold dark energy just adds its own weight, but cannot be
squeezed beyond some fixed density. We asked whether one such density fits galaxy rotation, the lensing around isolated galaxies, and the
outer parts of clusters. At the seven densities fixed in advance, none does: at 30 times the critical density the clusters get too
little extra pull, at 100 times too much. A finer scan in between, made after seeing this, finds a narrow range near 60 to 70 where rotation
and the one graded cluster number fit, and where lensing is much better than in form B. Lensing still misses its own line there, and
the same clusters miss most of their other checks. A cap also cannot supply the missing pull deep inside clusters. No cause of such a
cap was found that works as it stands.

Information only. Adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled; numbers are canonical / alt.
Not independently reviewed. NWT4's numbers are quoted from d4e7ce1db7 (its blind review is NWT4R).

## Step 1: M = law(baryons) + min(uncapped cold, wall density x volume)

| wall, rho_crit0 (`core`) | G10a (0.0660) | G11a KRR (line 73.68; form B 199.1 / 195.8) | raw D7 (68.71) | G13a Z, h0672 (\|Z\| <= 2) |
|---|---|---|---|---|
| no cold | 0.0541 / 0.0537 | 127.0 / 95.1 | 84.6 / 85.1 | +4.76 / +3.99 |
| 3 | 0.0541 / 0.0537 | 115.3 / 88.5 | 93.0 / 92.8 | +4.70 / +3.93 |
| 10 | 0.0541 / 0.0538 | 104.9 / 82.0 | 86.8 / 87.1 | +4.50 / +3.72 |
| 30 | 0.0541 / 0.0539 | 94.4 / 76.8 | 78.9 / 79.8 | **+3.58 / +2.80** |
| 100 | 0.0543 / 0.0542 | 88.8 / 80.0 | 66.3 / 67.7 | **-2.14 / -2.93** |
| 300 | 0.0550 / 0.0554 | 90.0 / 93.1 | 64.6 / 65.6 | -7.62 / -8.41 |
| 665 | 0.0567 / 0.0580 | 116.6 / 129.1 | 74.0 / 73.8 | -8.28 / -9.07 |
| 2000 | 0.0625 / 0.0654 | 130.7 / 149.1 | 70.6 / 70.4 | -8.29 / -9.08 |
| uncapped (DCS1) | 0.0644 / 0.0720 | 130.7 / 149.1 | 70.6 / 70.4 | -8.29 / -9.08 |

- `ball` (the whole share at the wall density) gives the same up to 30, is a little worse at 100, much worse above, and fails G10a at 2000.
- **G11a never reaches its line, on the grid or in the scan:** least 88.8 / 75.6. What remains is mostly the 1 Mpc group, still +4.1 / +2.5
  sigma short; the cap cannot touch it, because at walls of 30 and up the whole share is already inside that radius.
- "Better than form B on G11a" is a low bar: the law alone already clears it. So does uncapped cold.

**Finer scan between 30 and 100 (FITTED, not in the word).** G10a and G13a pass, and G11a beats form B, at 60, 70, 80 canonical and
50, 60, 70 alt. At 60: G11a 90.1 / 77.3, G13a +1.04 / +0.26. With these walls the wording would be PARTLY, never SPEC FOUND.

**Trying to break the scan at 60:**

| test | outcome |
|---|---|
| f* 0.0615 | holds: +0.90 / +0.11 |
| share 5.41 M_b instead of the harness's gas-scaled halo (8.7 M_b) | holds: +0.67 / -0.11 |
| `ball` instead of `core` | holds: +1.07 / +0.29 |
| halo concentration x 0.67, x 1.5 | no effect in galaxies: below 200 rho_crit the wall lies outside the halo, so its inner shape is erased |
| raw D7 (68.71) | **breaks it: 72.6 / 73.7** (80 gives 69.2 / 70.5, 100 passes, but G13a fails at 100) |
| the other G13a keys | **break it.** Middle mass third -5.6 / -6.2, all clusters -4.5 / -5.3, G-MID-T3 +4.4 / +4.0. LCDM's halo in the same harness: -2.0, -1.7, -0.7. The graded key passes while its neighbours miss on both sides |
| X-COP inside R500 | **breaks it.** A wall w adds at most w/500 of the mass there. Law alone +0.467 / +0.435 dex; at best +0.34 / +0.31 at 60; the line 0.05 needs a wall of at least 275 / 262, where G13a fails badly |
| groups, Bullet | fail as the law alone does: groups at best +0.25 / +0.22 dex; Bullet gains at most 1.2e13 Msun against a gap of over 1.5e14 |

**The X-COP conflict is the main finding.** Inner clusters need a wall above about 260; the outer clusters need one below about 80. One fixed
wall cannot do both.

## Step 2 (information only): causes of a cap, at the fitted walls

| cause | profile rows | what stops it |
|---|---|---|
| C1, constant-density liquid | by construction | The smooth cosmos is denser than the wall before z 4.7 to 5.7, so a hard cap cannot hold then. A liquid that appears at the crossing and keeps its heat has transfer -0.14 to -0.61 at k 10, z 3 (line 0.95). If a further field removes the heat, the transfer is dust's; that is one more ingredient (NWT4) |
| C2, phase-space limit, wall as speed cubed | met at 0.15 (canonical), 0.1 and 0.15 (alt) rho_crit in galaxies, 40 to 70 in clusters | Own transfer: 0.00 at k 10, z 3, growth wiped out. It means a mass near 1 eV; the record already lost 11 eV (HC1) and 189 eV (WM1). In galaxies it is only the law alone: G11a 126.5 / 95.7 |
| C3, late kick of the smooth part (about 170 km/s today) | same rows as C2 | A kick after z 2 passes own transfer and G14 by the letter; growth at z 0.3 is then 6 / 6 per cent (k 0.1) and 23 / 24 per cent (k 0.2) low. Kicked after z 1: 6 per cent at k 0.2. **Not closed here**, because the wall formula assumes the kick comes before halos form, and most halos exist by then. CK1 found that kicked cold stays bound in clusters, only puffed; CK2 that the action releases no kick; CK4 that kicks inside halos above about 560 km/s fail the forest. Speed and time are two more fitted numbers |

My guess in CANDIDATES that C2 would fail on the galaxy-to-cluster ratio was wrong: the ratio (about 440) is tolerated, because galaxies
accept having no cold component at all. It fails on the early universe instead.

## Step 3: which action lets the law read baryons only?

**None on the record.**

- **Form C at coupling zero** (FMC1, DCS1) splits the law-clock from the cold field, but both sit on one metric. The law's field then sees
  the total mass. That is the "read twice" case NWT4 failed. It is not this one.
- **R541A** couples the clock to baryons, but the law still acts on the total; the coupling size it needs breaks the equal-fall test by
  6.6e11 and it is EXCLUDED.
- **The price in general.** If one interaction energy W gives all forces, the push of cold on baryons mirrors that of baryons on cold. A
  law read from baryons only then cannot pull on the cold component. So the two fall differently: **the added premise is a second metric,
  or a separate coupling, for the cold component.** (Argument only; NWT9 is building and testing such actions.)
- **Gates.** G8 is touched: any new action needs its own proof of health. G2 is not derived here. On the linear web, a law reading baryons
  only gives them 3.2 / 3.5 times extra pull (SHO30, M1), so G14 needs the law switched off there: another premise.
- **NWT1's bound.** A cold component capped at 60 rho_crit is far too thin to carry the law itself (at 30 kpc and 100 km/s the need is about 2,000
  to 35,000 rho_crit, for a medium at rest). It can only add weight. Something else must carry the law.

## Checks

- Controls: uncapped and law-alone arms return DCS1's stored values on all three rows; `core2000` equals uncapped to 0.01. `nwt7.py` exit 0.
- `MUTATE=1` (no cold mass): law alone returned exactly, fitted window empty, exit 1. It cannot change a word that is already NO SPEC, so
  `MUTATE=line` (G13a line 3.3) shows the word can move, to PARTLY, exit 1 (DEPARTURES D3).
- Lean: 8 theorems, standard axioms, exit 0. Capping lowers the pull inside the wall radius and changes nothing outside; reading the cold
  mass twice always adds pull; the w/500 ceiling; the cube rule. The twin's 8 altered statements all fail, exit 1.

## Limits and what was not done

- The word depends on a coarse grid: 30 and 100 straddle the zero of G13a. The scan shows this, and is FITTED.
- `core` drops the mass above the wall instead of moving it outward; `ball` keeps it. Both are round, centred and static.
- X-COP, groups and Bullet use a ceiling against stored law-alone readings, not a new run. The X-COP ceiling treats the mean residual as one cluster.
- Lensing keeps the record's neighbour bookkeeping (counted once), as DCS1 did.
- Not done: the forest itself, fsigma8 and CMB lensing for a late kick; a kick inside forming halos; any action; an independent review.

Files: CANDIDATES.md (0f134b2da3), DEPARTURES.md, nwt7.py, nwt7_g10a.py, nwt7_g11a.py, nwt7_g13a.py with outputs, cache_g13a/, NWT7.lean,
NWT7_MUTATE.lean, compile.sh, compile.txt, compile_MUTATE.txt.
