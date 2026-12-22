CONFIRMED WITH CORRECTIONS

# NWT16R: blind review of NWT16 (what could set the amount 5.41?)

The word NEEDS ONE INPUT / NEEDS ONE INPUT (canonical / alt) stands under the frozen rules, for the uniform universe. The amount equals the
change of the coupling, about 5.07 GeV per baryon, and that is 5.41 moved, not derived. Two things found here matter more than the word:
**the candidate as written, with a coupling that follows the plasma temperature, does not survive hot matter today**, and **the friction it
uses is not needed**. Information only; adopts nothing. 5.41, kappa = 1/2 and L* FITTED. Footings never pooled.

Order kept: `BLIND_NOTES.md` was committed (17d7f6477e) before the lane's results were opened. Disclosure: commit titles visible at the start of
the review had already shown the word. Files: `blind_check.py/.out` (before), `review_check.py/.out` (after). The lane's script and Lean file were
rerun: outputs identical, exit 0 and exit 0. The MUTATE run and the twin were read, not rerun.

## 1. My derivation, in short

- p = a^3 (n + eps n_B) is conserved for any eps(t), so n_after = n_before - (Delta eps) n_B. Date and shape drop out. Positive for
  Delta eps < 0. Energy n + n^2/(2M) is positive; dust once n << M (below 1 + z = 1.6e7 at mu_K 8.887e6 per Mpc), stiff before.
- Passive friction drives Q to 0, n = -M. It erases the start and leaves -M (a_d/a)^3, negative dust.
- While n < 0, c_s^2 = (Q-1)/Q < 0. Ripples inside the horizon grow as exp[(k eta)^2/6] during the friction, whatever its strength, and as
  exp(2.43 k eta_d) after it. This is for the bare clock term of the lane; no other term of form B was included.
- For eps a function of the plasma's entropy density, the action conserves the entropy exactly. The 5.07 GeV per baryon is work of the
  expansion through a pressure term, not heat. The baryon-to-photon ratio is then the same before and after.

## 2. Comparison

| question | lane | here |
|---|---|---|
| leftover free of history, sign | yes with friction; sign chosen | agree; friction not needed (section 3) |
| friction ends above | z 7.3e7 | 7.3e7, agree; not "tuned" only above 1.05e8 (correction 5) |
| energy taken at z 1e7 | 3.3e-4 of radiation | agree as an upper limit; zero heat if reversible |
| ripple limit 9e-6 | applied to the uniform remainder | right for scales outside the horizon; k eta at the CMB's scales is about 1e-7 at z 1e12, so the instability does not reach them |
| clock energy at 1 MeV | 1.9e-21 | agree (late change); the full amount in place at 1 MeV would be about 13 times the radiation, so the change must be late |
| Lean | says what the text says | agree; the conservation law and "start forgotten" are hypotheses, and `every_ratio_reached` is arithmetic only |
| forms | 0 of 11 | agree, count differs (correction 7) |

## 3. Attempts to rescue a stronger claim

**One succeeds: the start is harmless without any friction.** A start is stiff energy at early times. If the clock merely does not outweigh the
radiation at 131.7 GeV, the start is at most 3.3e-6 baryons (6e-7 of the amount) at mu_K 8.887e6, both footings, so it passes P1, and P2
even for an order-one ripple. For P1 alone it is enough that radiation leads from 30 MeV down (0.8 %). Nucleosynthesis alone caps a start at
0.39 baryons (7 %), the lane's own post hoc number. So friction, its bath, its two numbers, the negative phase and the instability can all go.
The price is one premise, "radiation leads by 30 MeV". The bound scales as mu_K, so softer clocks pass more easily.
Limit: this works for the late-on variant only. The released variant starts with a coupling that must itself be switched on, and on plus off
gives zero without friction. So the friction-free version keeps the vacuum problem of R541D GD4.

**The size cannot be fixed inside this action.** For eps an external function, the pass holds for every R from 0 to about 57 with the same
action and dates (upper end set by P4). A constant shift of eps is a total derivative, and no equation of the action contains Delta eps except the one
that reads off R. That is a proof for this class only. If eps is a field, its end values are inputs of its potential. If the clock is
periodic and eps -> -eps is a symmetry, the step is half a quantum, pi hbar over the period, which trades 5.41 for the period.

## 4. Corrections

1. **RESULT.md:59 and :61 (most important).** "It ends, or becomes a total derivative, afterwards" is false wherever matter is hotter than the
   change. The window z 2e6 to 1.6e8 is 0.47 to 38 keV. Burning white dwarfs (about 500 keV) and supernova cores (about 30 MeV) are above
   all of it. There eps returns to its early value and the potential energy steps by 5.07 GeV per baryon, against about 0.15 GeV of
   neutron-star binding. With the lane's own shape and date (z 1e7, width 0.2) the Sun's centre differs by 20 MeV per baryon, against about
   0.003 to 0.004 MeV of gravity. So a local temperature cannot be the switch. (Stellar temperatures are textbook values.) Add to "Weak points".
2. **RESULT.md:14, :35, :59.** Friction is presented as needed. It is not, for the late-on variant (section 3). Count for that version: one
   function, one tuned number, date and width in windows, one premise.
3. **RESULT.md:40, DEPARTURES.md:7-10.** A start of 1000 baryons at 131.7 GeV carries 9e16 times the radiation's energy. The fixed radiation
   background used is then wrong, and the heat would raise the temperature by 1.8e4, to about 2e6 GeV, where sphalerons act again. So "the ratio to
   the baryons is not affected, since baryon number is conserved" (DEPARTURES.md:8) is wrong for such starts. The range tested is not a physical one.
4. **RESULT.md:23, :26, :64.** Say that the friction phase has n < 0 and a negative c_s^2, with growth independent of the friction's strength, so
   P1 to P6 are statements about the uniform universe. "Ripples inside the horizon not done" understates this.
5. **RESULT.md:48, nwt16.py:107, :110, :119.** (i) The window uses the centre of the change at z 2e6; the frozen line asks for it to be done by then. With
   width 0.2 the lower end is 3.2e6 and the smallest mu_K 1.8e5, not 1.2e5. (ii) P7 varied z_d only from 1e11 to 1e13. At the quoted edge 7.3e7,
   z_d and mu_K count as tuned (0.03 and 0.02 against 0.01). Quote 1.05e8. The word does not change.
6. **RESULT.md:48.** "It works only for a stiffness of 1.2e5 or more" rests on P4 alone, which is from memory and does not apply to a reversible
   change (DEPARTURES.md:14-15 says so, RESULT does not). Without P4, mu_K 2.512e4 has a window, z 1.6e5 to 1.2e6. RESULT also omits that the
   record's galaxy limit is mu_K <= 79 per Mpc (KD1), so the candidate passes only at a stiffness that record already rules out for galaxies.
   The gap is form B's old one, not made by this lane.
7. **RESULT.md:50-55.** Fair count: 10 forms can hit (Z7 is negative). Six of them use mu_K, which has no value on record, so they are not free of
   a new number; the radiation tie would give 5.41 at mu_K = 18 per Mpc. The chance range 0.3 to 6 % is right for this list alone (0.3 to
   5.6 %). With R541D's 79 energies, cited in the same paragraph, it is 2.5 to 37 %.
8. **RESULT.md:24.** The photon number per comoving volume is not conserved while electrons and positrons annihilate (factor 11/4). Say entropy.
9. **RESULT.md:44, CANDIDATES P5.** "In place by z 1e5" is too weak. New dust inherits the baryons' ripples inside the horizon, k above 0.22 per
   Mpc at z 1e5 and 4.3 at 2e6, so small-scale structure is weakened there. Published late-formation limits are near z of a few 1e6 (from memory,
   PROVISIONAL). Not computed here either.

No quoted number of the lane was found wrong, and no correction changes the word.

## 5. The next step

**Replace the temperature by the expansion of the clock's own slices, eps(nabla_m u^m), drop the friction, and test it next to a moving star.**
This version is shift symmetric, needs no bath, keeps p conserved, and one function is all that is added. The deciding number is the slices'
local expansion near a body. If the slices rest in the CMB frame, a star moving at 370 km/s gives about v g/c^2: 1e-9 per s at the Sun, 1.2e-5
at a white dwarf, 6 at a neutron star. The expansion rate at the change is 2e-7 (z 3.2e6) to 5.6e-4 per s (z 1.6e8). So the Sun is safe, a white
dwarf only for an early change, and a neutron star would fire the switch, unless form B's own equations make the slices expand evenly.
Solve form B's clock equation near a moving compact body for that one quantity. If the slices do not even out, the mechanism is dead with
any local switch found so far; if they do, the ripples of the friction-free version are worth computing. These are order-of-magnitude estimates.
