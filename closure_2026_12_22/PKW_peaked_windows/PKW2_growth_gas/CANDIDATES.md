# PKW2 CANDIDATES (committed alone, before any number of this lane)

Rules: `../FROZEN_CRITERIA.md` (section 1 the law, PKW2 in section 3). Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED; m chosen by hand.
Footings canonical (a0 9.3603e-11) / alt (1.1312e-10 m/s^2), never pooled. **Not blind:** quick_look/, PKW3's result, PKW4's table and BLW2's numbers were read first.

## Equations

b_s = ordinary matter (mean included) smoothed by a Gaussian of variance s per axis; p = -(s/3) Lap b_s; c = p/b_s; u = G b_s sqrt(s)/a0. Extra energy
-2 pi G Int ds Int d3x W, **W = b_s^2 e(u) max(c,0)^m**. With e' = de/dln u, at fixed p: W_b = b_s [(2 + e'/e) - m] e c^m, W_p = m b_s e c^(m-1). Pull of the extra on
ordinary matter: Phi_k = -2 pi G Int ds exp(-s k^2/2) [ (W_b)_k + (s k^2/3)(W_p)_k ]. **Only ordinary matter makes and feels it.** Newton's pull: made and felt by cold
dark energy and ordinary matter. m = 3 decides, m = 4 beside it. The cut (84.4 / 89.5 pc) lies far below every mesh and is not used.

**Part 5, information for PKW5 ("the stronger pull wins", BLW6's member B).** Extra slope at fixed c: x(b') = d[b'^2 e w]/db'. Extra energy density V = Int_0^b max(x(b') - 2 K, 0) db'.
**J1:** K = k_s, all the cold matter, mean included. **J2:** K = max(-(s/3) Lap k_s, 0), its lump part. V is varied over b_s, Lap b_s and k_s (Lap k_s for J2), so the cold
part feels the counterforce. Run for m = 3 (m = 4 on the small mesh).

## Runs and lines (NWT26's, as in BLW2)

| test | line |
|---|---|
| growth | total matter within 2 per cent of standard, k = 0.05 and 0.2 per Mpc, z = 2 and today; 100 Mpc box |
| gas | ordinary-matter density amplitude within 5 per cent, k = 3 per Mpc, z = 4.2, 3, 2.2; 20 Mpc box |
| discs | extra pull at 10 kpc at least 90 per cent of the full law, z = 1 and 2.5, 1e10 and 1e11 Msun, point mass **in an even medium at the mean ordinary density** (this law reads its surroundings, so BLW2's empty surroundings would flatter it) |

**The word.** GROWTH FITS if all three hold for m = 3 on that footing, else FAILS AT (names). Set by the finest mesh run for that footing, seed 1; other seeds and meshes are the spread. If the
meshes disagree about a line, it is marked FRAGILE. Nothing below changes the word.

- **Mesh:** a copy of BLW2's two-fluid code (z 49 to 2.2 or 0, same seed with and without). Windows from 0.7 cell to a third of the box, step 0.2 in log width; for wide windows a coarser
  mesh. 64^3, then 128^3 (seeds 1 to 3), 256^3 if time allows.
- **Information beside gas:** the flux ratio, exp(-A Delta^1.6), gas smoothed by 0.1 Mpc, mean flux 0.39, 0.70, 0.84 (PROVISIONAL, BLW2's); and the density amplitude with cells above contrast 100
  clipped at 100. If gas fails only because of lumps the forest does not see, that is said, and the word stays.
- **Clouds, sheets, threads:** even bodies of contrast 1 to 30 in both fluids, radius (half thickness) 0.05, 0.1, 0.3 Mpc, z 2, 3, 5, mean matter outside: extra over ordinary pull (cold included) at the surface, and averaged.
- **Discs beside the line:** surroundings 10 and 100 times the mean; a disc 3 kpc in length by 3-D sum if cheap; J1 and J2 inside a cold halo.
- **Early galaxies:** an even ball and a peaked (Gaussian) lump, 1e9, 1e12, 1e14 Msun in all, that collapse at z 2, 5 and 10 in the standard picture; with the law, on a mesh. Collapse = the lump's ordinary matter has
  shrunk to half its largest physical size (rms). And the share of ordinary matter in cells above contrast 100 in the 20 Mpc box at z 10, 6, 4.2, 3.

## To prove or refute (Lean, with a failing twin)

(a) On an even medium the extra energy of a ripple of size eps is at most a constant times eps^m, so for m = 3 its first two derivatives at 0 vanish and small enough ripples feel nothing. (b) It is not smaller than that: order
exactly m. (c) At fixed lump part p, more even matter always lowers the extra energy (W_b < 0 when e'/e < 1): so many small clumps push a long wave the wrong way, weight (k sqrt(s))^2.

## Controls (own files; MUTATE = e times 2/3 everywhere, deep constant with it; must trip one, exit 1)

e = 0: standard growth bit for bit. e = 1, w = 1: extra pull equals ordinary matter's own Newton pull. One point mass: the law on the mesh within 8 per cent. Very weak waves: unchanged for m = 3. The pull is the derivative of the energy on the
mesh, for the law, J1 and J2. e(u) against SYN19's table.

## Hand estimates, written now

"Small" is very small here: e is about 170 at u = 1e-4, which is what megaparsec windows have, so the extra beats ordinary matter's own pull once c exceeds about 0.06, and the cold part's once it exceeds about 0.2. Ripples of that size are everywhere
below 10 Mpc. So the proof should hold and help little. Odds: gas holds 0.07; growth holds 0.2; discs hold 0.75; GROWTH FITS 0.03. J2 growth holds 0.25, J1 0.5. Galaxies form earlier with the law: 0.9.
