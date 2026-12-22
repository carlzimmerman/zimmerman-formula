# NWT35, a quick look: one kick for every bit of cold dark energy

**One kick speed fits galaxies, groups and X-COP clusters together (600 to 900 km/s canonical, 700 to 900 alt), but not the outskirts of G13a's clusters, and not G11a. As a single kick it fails two rows on both footings.**

2026-12-22. By the coordinating session. Not a lane: no criteria were frozen first, one simple halo model, no review. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled.

## Why

NWT34 was to say how much cold dark energy a kick leaves in lumps of every size, and was NOT RELIABLE. NWT33 needs that number. Before another lane is spent on it, this asks whether any single late kick could work at all.

## What was done

- `nwt35_halo.py`: an NFW lump in balance (16,000 shells, 5.41/6.41 of it cold, the rest held fixed). Every cold shell gets one kick v_k in a random direction and moves on by itself for 3 and 7 R200/v200 (about 4 and 10 Gyr). Control: without a kick the lump stays put (within 1 to 10 per cent, worst inside 0.05 R200).
- The share left depends on v_k / v200 and hardly on time: about half at v_k = v200, a tenth at 1.6, nothing above 2.5.
- `nwt35_rows.py`: that share is put on NWT33's counted lumps and graded with NWT33's own function `rows`: law on baryons only, on everywhere, cold part with its own Newtonian weight. Nothing else is fitted.

## What came out (`nwt35_rows.out`)

| v_k, km/s | G10a (0.066) | X-COP (0.05) | groups R2500 | Milky Way | G13a (2), canonical / alt | G11a (73.68), canonical / alt |
|---|---|---|---|---|---|---|
| 500 | pass | fails | fails | not failed | not run | 119 / 92 |
| 700 | pass | -0.025 / -0.036 | FOLLOW | not failed | **-5.5 / -6.3** | 127 / 95 |
| 900 | pass | +0.013 / +0.001 | FOLLOW | not failed | **-4.0 / -4.8** | 127 / 95 |
| 1200 | pass | **+0.080 / +0.066** | **fails** | not failed | -1.7 / **-2.4** | 127 / 95 |
| 1500 | pass | **+0.160 / +0.144** | **fails** | not failed | +0.6 / -0.2 | 127 / 95 |

- **No speed passes both X-COP and G13a.** X-COP and the groups need 600 (alt 700) to 900; G13a needs about 1200 (alt 1300) or more. X-COP's clusters are heavier than G13a's, and a single kick does not rise steeply enough with mass between them.
- **G11a is no better than with the law alone,** because a kick this fast empties the lenses. Li et al. was not graded; the law alone fails it.
- Hydrostatic masses that read too low would push the wanted speed down, further from G13a.

## Which speeds the early universe allows

NWT34's section 3 (rerun: same survivors, numbers within 5e-5) lets one kick at redshift 0.3 to 2 go up to 500 to 700 km/s. For redshift 0.3 the limit is not real: at 800 km/s the only line missed is "growth never above 1.001", by 0.0001, just before a kick that the model makes sudden (NWT34 says so itself). The measured growth allows it.
Such a late kick has another problem: before it, galaxies would hold their full lump and the law together. That is what NWT28 found to be far too much weight. Rotation at redshift 0.9 to 1.5 (CFG215, RCR1: at or below the law without a lump, except RC41, 0.1 dex above) leaves little room for it. That was not computed here.

## What it leaves out

Later infall (it could only add cold matter, which makes G13a worse), the growth of the lump since the kick, the pull of the law on nothing but baryons, mergers. The lumps are today's. Two concentrations, one set of random directions.

## What it is good for

It says how a survivor would have to look: nearly nothing kept in galaxies up to 7e12 Msun, about 0.2 to 0.6 in groups, 0.7 to 0.8 inside 0.4 R200 of the heaviest clusters, and yet only about a third in the outskirts of G13a's clusters (heaviest third, about 6e14). NWT33's part B tests whether any smooth rule does that.
