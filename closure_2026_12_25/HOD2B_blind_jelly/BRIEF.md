# HOD2B brief: a second program for calm charge that keeps its shape, beside a growing disc

2026-12-25. Written for someone who has seen neither the first program nor its results. Committed alone. **Information only; adopts nothing; moves no gate word.** kappa = 1/2 and 5.41 FITTED; footings canonical (a0 9.3603e-11 m/s^2) / alt (1.1312e-10), never pooled. Cold dark energy, never a particle. No download.

**Not to be opened:** `closure_2026_12_25/HOD1*`, `closure_2026_12_25/HOD2_*` (any file), their folders under `_external_data` except the inputs named below, the git log, and the memory notes. **Free to use:** the earlier blind program of a flat galaxy, `closure_2026_12_24/FDS1B_blind_flat_disc/` (fds1b.c, fit.py, its RESULT_BLIND.md): it already has gravity, the push, the bits, the meetings and the reading of the 14 pulls, and was not written by the author of the first jelly program.

## What to add to it

1. Calm charge (bits that have turned round once and are calm) that moves slower than 30 km/s keeps a shape. Charge that moves faster has none.
2. Energy per volume alpha W S^2, alpha = 1. W is the push's own energy density at the place: with x the push's strength over a0, W = a0^2/(4 pi G) [ln(1+x) - x/(1+x)] (or e D(e) - V(e) from the program's own law, the same thing). n is the direction of the push, 1 the direction across it in the plane through the axis, 2 round the axis. h is the metric of the shape at the last setting, carried along by the charge (h = 1 when set; dh/dt = -(h L + L^T h) with L the gradient of the charge's mean flow). S^2 = (h_11 - h_22)^2/(8 h_11 h_22) + h_n1^2/[2 (h_nn h_11 - h_n1^2)]. For small strains this is (e_11 - e_22)^2/2 + 2 e_n1^2.
3. The force on the charge is the slope of that energy. The energy's small back-reaction on the push itself may be left out.
4. Setting afresh: when a bit slows below 30 km/s; and when two calm bits touch (the program's own meetings) with a relative speed above 30 km/s, both are set afresh (h = 1). Slower touches lose energy as before and leave the shape alone.

How to carry the shape is yours to choose (a grid for the mean flow, neighbours, material points). Known dangers: the discrete force must be the exact partner of the discrete strain, or the scheme makes energy; flows below the grid's spacing must not slip past the stiffness; the scheme must not be sluggish by itself (known answer 3).

## Known answers, before the runs

1. alpha = 0: the earlier program's own answer, share and strength 1.00.
2. The stress against the numerical slope of the energy.
3. Every touch sets afresh however slow: the charge must lie down, share 0.8 or more.
4. Charge set at rest round (ordinary matter with the same mass inside every sphere but round, no expansion, no new charge), then the disc grown over 2 billion years, no fresh setting: a separate solution at rest gives share 0.19 / 0.18 at alpha 1 and 0.00 when very stiff. Line 0.08.

## Runs

Halo shells: `_external_data/hod1/shells_{canonical,alt}_aa{1,0.5}_k500_rat20_tau1.5_tg3.txt`; ordinary matter: `_external_data/fds1/matter.txt`. Both footings, supply 20, growth 1 and 0.5 (four runs), disc gathering round 3 billion years with spread 1.5, from 3 billion years to today, as in the earlier program.

**Reading:** share, strength and the 14 cold pulls over the last billion years, as `fit.py` reads them.

**Lines, fixed now:** the two programs AGREE on a run if the shares lie within 0.15 of each other and the strengths within 0.05.

Report: `RESULT_BLIND.md` in this folder: the four numbers pairs and pulls, the known answers, what was hard. Plain words, no home paths, no names.

Termination line: HOD2B; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
