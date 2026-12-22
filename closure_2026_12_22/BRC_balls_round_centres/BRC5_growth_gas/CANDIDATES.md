# BRC5 CANDIDATES (committed alone, before any number of this lane)

Rules: `../FROZEN_CRITERIA.md`. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED; five numbers by hand (power 1/2, blur r^2/3, X = 100, sigma = 0.05, cut L); none is re-tuned here.
Footings canonical (a0 9.3603e-11) / alt (1.1312e-10 m/s^2), never pooled. **Not blind:** the quick look, PKW2, BLW2 and NWT28 were read first.

## The energy as this lane reads it

- b = density over its own cosmic mean (mean 1), blurred by a Gaussian of variance s = r^2/3. For a term that reads b: **D = det(-s Hess b)^(1/2) / (b + X)^(3/2)** at a peak; this is the frozen formula with one b cancelled. **b holds the mean** (reading A, decides).
  Reading B, information: b less the mean, as the masses are counted.
- Ball masses M, Mb, C are less the mean. A ball with less than the mean counts as empty; C < 0 counts as 0.
- H2 and H are solved for a lone point mass in empty space with D's own push counted, for each sigma. Where the law asks for no extra pull at all (N above sigma a0 / (1 - sigma)) the bracket cannot go negative, so the least-squares answer with a bracket >= 0 is used and its miss is printed.
- Everything feels T2. T1 pulls ordinary matter and pushes cold dark energy by its own variation in C.
- Extra potential = minus the slope of the energy in the mass at a place: ball part, D's own push, and the move of the peak. All three are kept.
- r runs in physical length; the cut L = 30 pc is far below every mesh. a0 constant in time.

## 1. Ripples (to prove or refute)

Claim: for density 1 + eps g, T1 and T2 are O(|eps|^(3q + 3/2)) with q = 1/2 the power in D: q times 3 slopes from the determinant, 3/2 from the ball (deep law, Int m^(1/2) dm). That is **eps^3**, so the pull starts at eps^2 and small ripples feel nothing at first order. It would fail for q <= 1/6.
A peak that dies as the window widens makes the slope of D blow up like (distance in r)^(-3/4), which can be integrated; to be checked by numbers. Lean for the bounds, with an altered twin that fails. Mesh: waves at 1e-4 of their real size change by less than 1e-3.

## 2. One halo (first after 1)

Shells of cold and ordinary matter, z 50 to 0, with crossing, a little angular momentum set at turnaround, Newton + Lambda + T1 + T2 round the one centre. Starting profile: the mean profile round a peak that falls in today in the standard picture (linear spectrum of PKW2), for 1e11, 1e12, 1e13, 1e14 Msun.
Printed: M200c today over Newton's; the time at which half of it, and at which Newton's whole mass, is in place; the mass that has fallen in once; the linear height a peak needs to fall in today (the barrier), over 1.686. Laws: T1 + T2, T2, T1, larger of the two. Controls: Newton's ball falls in at height 1.686 within 1 per cent; twice the shells and half the step within 0.02 dex.

## 3. Mesh

PKW2's code, copied: two fluids, z 49 to 2.2 or 0, boxes 20 and 100 Mpc, seeds 1 to 3, 64^3 then 128^3, 256^3 if time allows. New part: r from 1.7 cells to a third of the box, step 0.2 in ln r, coarser mesh for wide balls. Peaks = cells above their 26 neighbours, place refined inside the cell; slopes by differences; ball masses by a sharp ball sampled in real space.
**The approximation** is the mesh itself and the first-order place of the peak. It is tested on lumps made of Gaussians (one, two unequal ones, three), for which blurred densities, peaks and ball masses are exact: extra pull on the mesh over the exact one, three cells and more from the centre. The error is stated; line 10 per cent.
Controls: law off = the standard run bit for bit; the pull is the slope of the energy; lone point mass; weak waves. **MUTATE: H and H2 times 2/3; must trip a control, exit 1.**

| row | line |
|---|---|
| growth | all matter within 2 per cent of standard, k 0.05 and 0.2 per Mpc, z 2 and today, 100 Mpc box |
| gas | ordinary-matter density amplitude within 5 per cent, k 3 per Mpc, z 4.2, 3, 2.2, 20 Mpc box |
| halo count | lg M200 at fixed ordinary mass moves by at most 0.2 dex, for lg M_b 10 to 11.3 |

Runs: T1 + T2 (decides), T2, T1, both footings. Information beside gas: clipped at contrast 100, forest flux (PKW2's stand-ins).

## 4. Halo count

Two ways, neither decides alone: (a) every halo keeps its place and grows by section 2's factor; (b) the barrier of section 2 put into NWT28's count (sigma divided by barrier / 1.686). Then NWT28's own matching, giving lg M200 against lg M_b per footing as a table that BRC4 can read. Check on the mesh: the same halos (same seed) with and without the law, 1e13 Msun and up.

## 5. sigma 0.02, 0.03, 0.05, 0.08

Sections 2 and 4 for all; mesh on 64^3 or 128^3 for growth and gas. Information only.

## The word, per footing

- **GROWTH HOLDS**: all three rows hold for T1 + T2 on the finest mesh, seed 1, and for both ways of counting.
- **GROWTH FAILS** (rows named): a row misses its line, and by more than the stated error of the method.
- **FRAGILE**: the only misses change side between seeds, meshes, ways of counting or readings A and B, or are smaller than the method's error.
- If the mesh cannot settle growth or gas, the word is given from what is settled, and that is said.

## Hand estimates, written now

Round a 1e14 Msun halo at 5 Mpc today Newton's extra-to-mean pull is 5.6e-13 m/s^2; sigma a0 is 4.7e-12, so the far law adds 1.9 times Newton, times D about 0.7. Round 1e12 at 1 Mpc it adds about 5 times Newton, times 0.6 to 0.8. At z 2 it adds 0.3 to 0.5. So infall today should be much too fast, mostly since z 1.
Odds: ripples silent 0.93; growth row holds 0.2; gas row holds 0.25; halo row holds 0.25; GROWTH HOLDS 0.04. T2 alone passes gas 0.5. Halos heavier today by 0.15 to 0.4 dex.
