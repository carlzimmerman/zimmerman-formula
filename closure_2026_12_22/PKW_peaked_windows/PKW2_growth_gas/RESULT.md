# PKW2 RESULT: does the peaked-window law leave growth and the early gas alone?

| | canonical | alt |
|---|---|---|
| **m = 3, the law alone (decides)** | **FAILS AT (growth, gas)** | **FAILS AT (growth, gas)** |
| m = 4, the law alone | FAILS AT (gas) | FAILS AT (gas) |

Past discs hold for both m on both footings. Beside it, information for PKW5 ("the stronger pull wins", mesh rows only, no word):

| join, m = 3 | growth | gas |
|---|---|---|
| J1, all cold matter counted | holds, both footings | holds, both footings (one seed at 128^3) |
| J2, only its lump part counted | holds, both footings | **fails on seed 1, FRAGILE**: seeds 1 and 2 over the line, seed 3 under it |

2026-12-22. Information only; adopts nothing; moves no gate word. `CANDIDATES.md` (5a8b62ea1a, alone, first), `DEPARTURES.md` (eleven). kappa = 1/2, 5.41 and L* FITTED; m chosen by hand. Footings never pooled. Not blind, no blind repeat.

## In plain words

It is proved that small enough ripples feel nothing extra for m = 3. It does not help, because "small enough" means very small. In windows a megaparsec wide the law's factor e is above 100, so a ripple of a few per cent already feels it. The real universe has larger ripples than that on all scales that matter here. So the gas clumps too much, by a quarter instead of at most a twentieth, and the 30 Mpc waves today are 3 per cent too strong instead of at most 2.

m = 4 is quieter: growth holds and gas is 10 to 16 per cent over. Letting the cold part's own pull win where it is stronger quiets nearly everything.

## 1. Gas: ordinary-matter density at k = 3 per Mpc, z 4.2 / 3 / 2.2, per cent over standard (line 5)

| | canonical | alt |
|---|---|---|
| m = 3, 64^3 | +16.9 / +23.8 / +27.5 | +18.9 / +26.3 / +30.4 |
| **m = 3, 128^3, seed 1** | **+17.8 / +25.2 / +26.6** | **+19.9 / +28.4 / +28.6** |
| seed 2 | +17.7 / +22.7 / +26.6 | +19.7 / +25.2 / +29.2 |
| seed 3 | +19.5 / +24.0 / +21.0 | +21.8 / +26.7 / +22.7 |
| twice the time steps; half the window step | +17.9 / +25.6 / +27.3; +17.9 / +25.4 / +26.7 | not run |
| m = 4, 64^3 | +4.6 / +8.0 / +10.0 | +5.1 / +8.8 / +11.0 |
| m = 4, 128^3 | +5.4 / +10.2 / +14.7 | +6.1 / +11.3 / +16.1 |
| J1, 64^3 | 0.0 / +0.2 / +0.8 | 0.0 / +0.4 / +1.1 |
| J1, 128^3 | 0.0 / +0.1 / +2.6 | 0.0 / +0.2 / +3.7 |
| J2, 64^3 | +0.4 / +2.2 / +4.4 | +0.6 / +3.0 / +5.5 |
| J2, 128^3, seeds 1, 2, 3 | +0.2 / +2.0 / +7.6; +0.3 / +2.0 / +5.3; +0.3 / +2.1 / +4.1 | +0.3 / +2.9 / +9.1; +0.5 / +2.7 / +6.5; +0.5 / +2.8 / +5.0 |

m = 4 with J1 or J2, 64^3 only: at most +0.2 / +0.8 canonical, +0.3 / +1.0 alt.

**Is it only collapsed lumps?** Information, does not change a word. 128^3:

| | cells clipped at contrast 100 | forest flux |
|---|---|---|
| m = 3, canonical, three seeds | +9.6 to +13.8 | -1.2 to -2.2 |
| m = 3, alt, three seeds | +10.9 to +15.5 | -1.4 to -2.4 |
| m = 4, canonical / alt | +0.6 to +3.0 / +1.0 to +3.3 | -0.7 to -2.2 / -0.7 to -2.5 |
| J2, canonical / alt, three seeds | -0.9 to -3.0 / -1.0 to -2.9 | -0.3 to -3.8 / -0.4 to -4.3 |

- **m = 3: not only lumps.** The clipped density still misses the line at every z. (Clipping at 100 keeps gas of contrast 10 to 100, which the forest hardly sees.) The stand-in flux itself moves by about 2 per cent only.
- **m = 4 and J2: on 128^3 they fail only because of dense lumps** the forest does not see; clipped, they are inside 5 per cent. On 64^3 m = 4 clipped is still at +4.5 to +8.3, so this is not settled.

## 2. Growth: all matter, per cent over standard (line 2)

| | z 2, k 0.05 | z 2, k 0.2 | today, k 0.05 | **today, k 0.2** |
|---|---|---|---|---|
| m = 3 canonical, 64^3 | +0.12 | +0.54 | +0.54 | +2.25 |
| **128^3, seeds 1, 2, 3** | +0.21, 0.13, 0.12 | +0.83, 0.66, 0.74 | +0.72, 0.48, 0.59 | **+3.04, 3.51, 2.91** |
| m = 3 alt, 64^3 | +0.13 | +0.60 | +0.59 | +2.48 |
| **128^3, seeds 1, 2, 3** | +0.24, 0.15, 0.14 | +0.92, 0.73, 0.82 | +0.79, 0.53, 0.65 | **+3.30, 3.91, 3.22** |
| m = 4 canonical / alt, 64^3 | +0.01 / +0.01 | +0.07 / +0.08 | -0.01 / -0.01 | +0.30 / +0.32 |
| m = 4 canonical / alt, 128^3 | +0.02 / +0.02 | +0.13 / +0.15 | +0.03 / +0.03 | +1.05 / +1.13 |
| J1, J2, all runs, both footings | 0.00 | -0.01 to 0.00 | -0.19 to -0.03 | -0.38 to -0.03 |

Only one of the four places fails for m = 3, on every mesh and seed. Finer time or window steps give 3.05 and 3.06. **Ordinary matter alone** moves far more today at k 0.2: +13.4 to +15.2 canonical, +14.8 to +16.9 alt for m = 3; +5.3 / +5.7 for m = 4; -0.4 to +2.2 for J2.

## 3. Discs in the past: extra pull at 10 kpc over the full law (line 0.90)

Least of z 1 and 2.5, 1e10 and 1e11 Msun, in an even medium at the mean: **m = 3 0.985 / 0.985, m = 4 0.973 / 0.973: HOLD.** The worst case is 1e10 at z 2.5. In a medium 10, 100, 1000 times the mean it falls to 0.94, 0.78, 0.41 (m = 3) and 0.89, 0.65, 0.19 (m = 4), so a small early galaxy inside a thick gas cloud would lose much of the law.

With a cold halo (masses PROVISIONAL), whole pull over the law's: halo and Newton alone 1.00 to 1.99, J1 1.12 to 2.02, J2 1.25 to 2.19, plain sum 1.35 to 2.66. So J2 is up to half too strong already at z 1.

## 4. Clouds, threads, sheets: extra over ordinary pull (cold included) at the surface

Contrast 1 / 3 / 10 / 30, radius 0.1 Mpc, canonical; alt is about a tenth higher:

| | z 2 | z 3 | z 5 |
|---|---|---|---|
| round, m = 3 | 1.42 / 2.13 / 2.26 / 1.84 | 0.91 / 1.37 / 1.45 / 1.17 | 0.49 / 0.73 / 0.77 / 0.61 |
| thread, m = 3 | 1.00 / 1.46 / 1.49 / 1.16 | 0.64 / 0.94 / 0.95 / 0.74 | 0.34 / 0.50 / 0.50 / 0.38 |
| sheet, m = 3 | 0.48 / 0.66 / 0.61 / 0.43 | 0.31 / 0.42 / 0.39 / 0.27 | 0.17 / 0.22 / 0.20 / 0.14 |
| round, m = 4 | 0.26 / 0.74 / 1.24 / 1.28 | 0.17 / 0.48 / 0.79 / 0.81 | 0.09 / 0.25 / 0.42 / 0.42 |
| round, J1 | 0 / 0.14 / 0.97 / 1.04 | 0 / 0 / 0.39 / 0.48 | 0 / 0 / 0.03 / 0.09 |
| round, J2 | 0.17 / 1.27 / 1.75 / 1.45 | 0.01 / 0.56 / 0.94 / 0.81 | 0 / 0.07 / 0.29 / 0.27 |

Smaller clouds feel more (0.05 Mpc, z 2: up to 3.2 canonical, 3.6 alt), larger ones less. Sheets feel nothing under J1 and at most 0.18 under J2.

## 5. Do galaxies form earlier? Yes for m = 3, most of all small ones

Time of falling in over the standard time, even ball that falls in at z 2.1 / 5.1 / 9.8:

| all matter in it | m = 3 canonical | m = 3 alt | m = 4 canonical | m = 4 alt |
|---|---|---|---|---|
| 1e9 Msun | 0.51 / 0.65 / 0.77 | 0.49 / 0.63 / 0.75 | 0.70 / 0.81 / 0.88 | 0.69 / 0.79 / 0.87 |
| 1e12 | 0.74 / 0.85 / 0.92 | 0.72 / 0.84 / 0.91 | 0.87 / 0.93 / 0.96 | 0.86 / 0.92 / 0.96 |
| 1e14 | 0.86 / 0.93 / 0.97 | 0.85 / 0.93 / 0.96 | 0.94 / 0.97 / 0.99 | 0.93 / 0.97 / 0.98 |

A peaked lump gives nearly the same at equal times (1e9, standard z 9.4: 11.8 / 12.0 for m = 3). J1 and J2 at 1e12: 0.96 to 1.00 and 0.90 to 1.00. In the 20 Mpc box the share of ordinary matter in cells above contrast 100 at z 6 is 1.8 to 2.5 times the standard one (canonical), 1.9 to 2.7 (alt); at z 10 it is about 0.01 per cent or less and says nothing.

## 6. Proved, and what it is worth

Lean (`PKW2.lean`, exit 0, standard axioms; the twin with five altered statements fails, exit 1): the extra energy of a ripple of size eps on an even medium is at most a constant times eps^m, all windows together; for m = 3 nothing is left at second order in the energy; the order is exactly m; m = 2 would not do; at a fixed lump, more even matter always means less extra energy for m = 3. Premises, not proved: the ripples are bounded and e is bounded in the windows counted.

**Many small clumps on a long wave** (`longwave.py`). The even-matter part of the pull does push a long wave apart, as the last theorem says, but the lump part wins. Net extra over ordinary pull for a 10 per cent wave of clumps of rms contrast 1, m = 3 canonical / alt: at k 0.16 +1.6 / +1.8 per cent at z 3, +6.9 / +7.6 today; at k 1.26 +42 / +46 and +171 / +189. For m = 4 it nearly cancels at k 0.16 (-0.7 to +0.2 per cent for rms 1 and 3). So the pull on long waves comes back through the clumps, though the linear answer is exactly zero.

## Checks

e(u) agrees with SYN19's within 4e-5 (m = 3) and 1.4e-3 (m = 4). e = 1, w = 1 gives the ordinary self-pull within 0.5 per cent. A point mass gives the law within 4 per cent (m = 3) and 6 (m = 4) at 4 to 8 cells. The pull is the slope of the energy within 0.5 per cent for the law and both joins. e = 0 is the standard run bit for bit. Waves at 1e-4 of their real size: 1e-5. e times 2/3 trips six mesh controls and the disc control, exit 1.

## What is weak or not converged

- **Only two meshes; 256^3 was not run.** Growth at k 0.2 today rises from 64^3 to 128^3 (2.3 to 3.0; m = 4: 0.3 to 1.05). A finer mesh would probably raise it more. That m = 4 holds growth is therefore not safe.
- **Gas at z 2.2 for m = 4, J1 and J2 grows with the mesh.** J1's pass rests on one seed. J2 is undecided.
- **The flux is a stand-in**, with a smoothing length and mean flux from memory, and for m = 3 its change switches sign between the meshes (+1 to +3 on 64^3, -1 to -2 on 128^3). Do not quote it as a pass.
- **No gas pressure, stars or feedback.** Pressure would calm the small clouds, where the law is strongest.
- Lines are for density amplitudes; the forest does not measure those directly. The growth line of 2 per cent is NWT26's.
- Lone lumps ran on 64^3 only, with ordinary matter following the cold part from z 49. The lump's measure was changed after the first look.
- One program, not blind.

Expected before: GROWTH FITS 0.03; gas holds 0.07, growth 0.2, discs 0.75; J1 growth 0.5, J2 0.25 (too low, both hold).

Files: `mesh.py` with `pm.c`, `law.py`, `run_all.sh`, `words.py` -> `words.out`; `discs.py`; `clouds.py`; `collapse.py`, `run_collapse.sh`; `longwave.py`; `runs/`; Lean files.

Termination line: PKW2; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
