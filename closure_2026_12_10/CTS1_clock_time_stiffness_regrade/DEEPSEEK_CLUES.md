# CTS1: clues read in the DeepSeek handoff folder (2026-12-10, evening)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L*
FITTED. Reading only: every DeepSeek statement is a claim to check, and none of its numbers is used as a result
here. The folder `deepseek_push/` is a local handoff folder and is not on origin; paths below are local.

Read for this lane (all newer than lane DSC1's sweep, or not read there for this question):
`FINISH_2026_12_10.md`, `V4_BRIEF_2026_12_10.md`, and under `AGENTS_2026_12_10/`: `MUK_CENSUS/MUK_CENSUS.md`,
`STIFF1/` (report and departures), `ONESHOT/ONESHOT.md`.

## What bears on a clock-time stiffness

1. **The two bounds are one density contrast (MUK_CENSUS.md:206-222).** Its crossover rule, cold term equal to the
   baryon source in a well of depth DeltaPhi, gives 199.8 per Mpc for a galaxy (rho_b 1e-21 kg/m^3, depth
   4e10 m^2/s^2) and 1.26 per Mpc for a cluster (1e-24, 1e12). It reads the record's 198 per Mpc and 1.00 per Mpc
   bounds as those two lines and concludes that one value cannot do both. (Arithmetic checked by the lead in SI:
   mu^2 = 8 pi G rho_b / DeltaPhi gives 199.8 and 1.264 per Mpc. The factor 1/2 is DeepSeek's normalisation.) That is the one-stiffness problem again,
   stated for a stiffness that is one number at all times.
   - What it leaves open: the 198 per Mpc bound is a bound at z 3400 and the 1.00 per Mpc bound is a bound at
     z 0.1-0.5 (OSP2 T1). A stiffness that depends on the clock's time meets each at its own epoch. DeepSeek's census
     does not test that case.
2. **A suppression scale between galaxies and clusters (V4_BRIEF_2026_12_10.md, section 3, trap 1).** Its v4 brief
   asks for a cold source that clusters in cluster wells (escape speed about 1000 km/s) and not in galaxy wells
   (about 200 km/s), cold at z 1100, with the scale derived from the action and not assumed.
   - The proved lock already has that shape: in a held well the cold density is (m / K) times the well's depth
     (DJN1 `lock_m`), so the kept cold mass scales with depth, and with m = mu^2 near 1 per Mpc^2 today the
     crossover rule of item 1 puts a cluster near its line and a galaxy four orders below it. The lane CTS1 does
     not grade this; it is a pointer for a later cluster-budget check (G11a, G13a) if CTS1 leaves a window.
3. **What DeepSeek built instead (ONESHOT.md section 0; STIFF1 departures D2, D3).** Its v4 uses a separate
   chameleon field with a density-keyed coupling eps(rho). ONESHOT's own word is NOT ALL-PASS: the card stays
   11 / 4 / 2 (its count) and G11a still fails. STIFF1 notes that eps(rho) is a coupling, not a mass, and that the
   chameleon's mass function is underdetermined.
   - A density key is the class OSP2 closed (forest and KiDS wells share densities). DeepSeek's result is
     consistent with that closure and adds no test of a time key.
4. **Its reading of mu_K as a Jeans wavenumber (MUK_CENSUS.md:140).** Agrees with the convention frozen here
   (k_J = mu). It treats the cold carrier alone; it does not use the law's field P, so it does not contain the
   split m / (k^2 + m) that CTS1 grades.

## What was not taken

No DeepSeek number, card count (its 11 / 4 / 2 against the record's 10 / 4 / 2 + NO-GO, lane VG13) or word is
adopted. Its claim that the 1.72 normalisation was a unit slip (FINISH_2026_12_10.md, CHAIN_CLOSE paragraph) was
not checked in this lane.
