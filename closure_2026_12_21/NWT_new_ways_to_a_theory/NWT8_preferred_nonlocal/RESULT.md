# NWT8 RESULT: nonlocal gravity with a preferred rest frame

**Word: FAILS AT (iii), growth of structure. Canonical: FAILS AT (iii). Alt: FAILS AT (iii).**

**In plain words.** An earlier attempt (NLW1) lost the galaxy law because its field felt the expanding universe as well as the galaxy. If
the theory instead has a preferred "now" and compares places only within that now, the expansion is the same everywhere and drops out. That works: the
galaxy law holds today, light bends as mass pulls, and a moving galaxy keeps it. But the field then also acts between
galaxies. Structure grows about five times too fast. One repair, letting the field forget anything beyond 2 to 3 million parsecs, cures
the largest scales. It leaves two problems: gas clouds in the young universe would still be far too clumpy, and the cold dark energy the theory still needs
falls into galaxies and is counted twice.

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled (canonical / alt).
The favourable part, step (ii), is UNREVIEWED.

## The action

S = Int sqrt(-g) { (M/2)(R - 2 Lambda) + M a0^2 F(|D chi|/a0) } + matter + cold,   Lap chi = J on each slice,   F = 2[x - ln(1 + x)].

F is solved backwards from the law: **one input function**, plus a0. The rescue adds one length. 5.41 and a Solar System screen
(L* = 25 pc) are still needed.

| member | source J | (i) static, lensing | (ii) law today | (iii) growth | what it is |
|---|---|---|---|---|---|
| T0 | D_a a^a | law, Phi = Psi | **FAILS**: its clock carries a charge that starts at zero and stays zero | - | **already on record**: chi = ln N exactly, so it is local. The law on a clock without charge (JSS1 I2a, FMC2); with the charge, form B's hold term |
| T1 | R_ab u^a u^b | the same | keeps the law | fails | also fails GW170817: waves 1.4e-8 / 1.6e-8 faster than light, 677 / 745 days against 1.7 s |
| **T2** | R_ab u^a u^b + sigma_ab sigma^ab | the same | **keeps the law** | **FAILS** | waves at exactly c. At linear order in flat space the same as NWT3 E1 and FMC4 C2; non-linearly not found on record |
| T3 (rescue) | T2, with (Lap - m^2)^-1 | the same | keeps it for reach 2 Mpc or more | growth line met at 2 and 3 Mpc; second clause fails | new here, one more length |

## Steps, canonical / alt

- **(i)** Exact. Equal potentials force chi to be the time potential alone; any share of the space potential gives slip.
- **(ii) The repair works.** On the expanding background J = -3 a''/a, the same everywhere, so D chi = 0. Around a galaxy the other terms are at most
  8e-6. The clock standing still solves its own equation and is the only solution where the weight -2M phi_law is positive (Lean, reduced form). At the
  Newtonian order the field reads the tidal field and not the clock's fall, so no charge is needed, and motion changes nothing before (v/c)^2.
- **(iii) with the cold component:** growth at z = 2 is **4.76 / 5.40** times the standard one (line 1.02), today 9.2 / 10.7. NWT3's E4 comes back within 2 per cent.
- **(iii) without it:** baryons alone overshoot at z = 2 for every start tried, 1.7 to 2.3 / 2.1 to 2.7 times. The CMB was not computed.
- **Rescue T3**, reach following the expansion:

| reach today | law share at 100 kpc, 1e9 Msun | growth at z = 2, k 0.2 | growth at z = 3, k 1 and 3 per Mpc |
|---|---|---|---|
| 1 Mpc | 0.78 / 0.77 (lost) | 1.000 / 1.000 | 1.05, 2.2 / 1.05, 2.2 |
| 2 Mpc | 0.92 / 0.91 | 1.003 / 1.003 | 1.4, 5.7 / 1.4, 6.2 |
| 3 Mpc | 0.96 / 0.95 | 1.014 / 1.014 | 2.0, 8.3 / 2.0, 9.2 |
| 5 Mpc | 0.98 / 0.98 | 1.071 / 1.073 (fails) | 3.6, 9.8 / 3.8, 11.2 |

  - The frozen growth line is met at 2 and 3 Mpc. The word stands on the second frozen clause: with the cold component in galaxies G10a reads
    0.105 / 0.120 dex against 0.066 (DCS1, read, not recomputed).
  - The last column is my own extra line, not a gate (10 per cent). No reach passes it and keeps the galaxy law.
  - Without the cold component the rescue leaves under 2 per cent of the needed structure at z = 2.
  - A reach of constant length fails growth everywhere (1.27 or more at k 0.05).
- **(iv), information:** unscreened, Cassini fails (Q2 3.1e-26 / 3.5e-26, stored). The frame limits would pass with NWT3's formula, not derived here.
- **(v), information:** one extra mode, omega^2 = k^2 mu/(3(1 - mu)): no ghost, no runaway for 0 < mu < 1. Two open worries: in flat
  empty space the clock has no quadratic term of its own (strong coupling), and the weight in the clock's equation changes sign between galaxies and voids.

## What is left

The rest frame removes NLW1's failure and does not need form B's charge to switch the law on. The remaining failures are the ones NWT3 and DCS1 already met: a law
that reads all mass acts on the web, and cold dark energy in galaxies is counted twice. T3 would need a cold component that stays out of
galaxies, which the record does not have, and something for the forest's scales.

## Not done

A full expanding-universe perturbation solve (growth is below-horizon, as in NWT3); the terms from varying m with the expansion; CMB peaks; the forest itself; G11a and
G13a for T3; alpha1 and alpha2 for T2; non-linear stability; an independent review of step (ii). The failure is for these members, not a theorem about the class.

## Files

`CANDIDATES.md` (a69eea1086, alone, before any number). `nwt8_exact.py` (15 of 15 identities, exit 0). `nwt8.py` (exit 0), `MUTATE` and `MUTATE2`
(exit 1, word changed; see `DEPARTURES.md`). `NWT8.lean` (11 theorems, exit 0, no sorry, standard axioms), `NWT8_MUTATE.lean` (exit 1, all 11 fail).
Lean certifies that conclusions follow from the premises, not the premises.

Termination line: NWT8; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
