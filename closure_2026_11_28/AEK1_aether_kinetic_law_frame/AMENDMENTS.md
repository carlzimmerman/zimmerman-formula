# AEK1 AMENDMENTS (all after FROZEN_CRITERIA.md, sha256 469b98bd...; each marked)

## A0 (implementation, before any graded number was quoted)
`aek1_front.py` was fixed twice before its numbers were used: (1) F(p) = p^2/(1-p) is wrong for p < 0; P = J'(|a|) a_hat is
odd, so F = p|p|/(1-|p|) and G_F is even in p. (2) The spherical divergence used x_{i+1/2}^2 dx as the cell volume, which is
not the negative adjoint of the face gradient at the origin and produced a grid instability there; it now uses the exact
cell volume (x_{i+1}^3 - x_i^3)/3, so the semi-discrete energy is conserved. (3) The stop rule: a run stops when |p|
exceeds 1.8 x max p_law (energy allows overshoot to about sqrt(3) p_law in the deep regime) or the energy drifts by more
than 1e-2 of the initial excess. Only the fixed runs are quoted.

## A1 (POST HOC, reported): two extra front runs
The frozen run (Plummer b = 1 r_M) folds at the centre at sigma tau = 9.14 / 8.62 (N / 2N; 8.67 at dx 0.0125 in a scratch
check), with grid-scale oscillation at x -> 0 that converges in dx: a genuine gradient catastrophe of u's spin-0 sector, not
a numerical fault. The front has then reached only x ~ 4-5, short of every R_k (x_k 6.3-24.1). To read the front past
that, two runs not in the criteria were added: b = 3 r_M (folds at the centre at sigma tau = 83.6-84.1) and b = 1 with the
core x < 2 held at the static law (no fold to sigma tau = 700). The galaxy line, the window and Q3's f_out are quoted from
the held-core run and are POST HOC.

## A2 (POST HOC, reading of B4): Cherenkov
Frozen B4 asks the spin-0 speed to be >= c at the solar circle and in the IGM. Evaluated with the long-wavelength speed it
fails at the solar circle (c_S/c <= 0.62 canonical / 0.54 alt at the BBN maximum c2). After the freeze it was noticed that
gravitational Cherenkov limits come from very high momenta, and in regions with q >= 1 (the solar circle, galaxies) the
gamma_L term screens the law's c14 at high k (A2_gammaL_Ck), so the phase speed grows as s Lstar k / 2 and is
superluminal in the ultraviolet: the solar-circle failure does not stand as physics. In the IGM (q < 1/2, F'' = 0) the
mode is subluminal at every k (c_S/c <= 5.8e-3 / 5.3e-3 at any BBN-allowed c2), but it is heavy there (K_0 ~ a0 / |a|) and
its coupling to matter was not computed. So B4 is NOT EVALUABLE on this lane's information. The frozen literal reading
(EMPTY at B4) is reported beside this one; neither changes the lane word, which Q4 sets.

## A3 (POST HOC, reported): an ultraviolet band for the frame-acceleration key
Not in the frozen list for Q4(i): where q >= 1, gamma_L screens the law's positive |delta a|^2 coefficient at high k but not
the key's negative one (the key acts on a[u] directly, not through P). So any key with a nonzero slope at a point where
q >= 1 makes u's inertia negative for k Lstar > sqrt(2/W): sub-6 pc at z 0 at the cosmic mean cold density, every scale by
z 3. Reported; the frozen Q4 word does not depend on it.
