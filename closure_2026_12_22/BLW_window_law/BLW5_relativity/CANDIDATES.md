# BLW5 CANDIDATES (committed alone, before any script of this lane)

Spec: `../FROZEN_CRITERIA.md`, row BLW5. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings
canonical (a0 9.3603e-11) / alt (1.1312e-10 m/s^2), never pooled. c = 1, M2 = 1/(8 pi G). Not blind: the quick looks, NWT2, NWT3, NWT8, NWT9
were read first, and section 5 holds hand estimates made on paper before this file.

## 1. Notation

A preferred time T gives slices with unit normal n, lapse N, metric h, derivative D, Laplacian Lap, A = D ln N, K the trace of the extrinsic
curvature. eta: the law's extra potential. phi: an auxiliary potential. Both live on the slices and have no time derivative of their own.
**Mass density read by a window:** mu = Lap phi / (4 pi G). phi is set by the equations, not by hand.

**Windows on a curved slice, two ways.**
- **Balls (B):** geodesic balls B(z,R) of h, M(z,R) = Int_B sqrt(h) mu. H as in the frozen file. This is P (all R) or L (extra part only for R > L*).
- **Heat windows (K):** m(z,s) = e^(s Lap) mu, the density smoothed by the slice's own heat flow for a "time" s (a length squared; the ball of the
  same rms size has R^2 = 10 s). On every slice -Lap^-1 = Int_0^inf ds' e^(s' Lap), so Newton's energy is exactly
  -(4 pi G) Int ds Int d3z sqrt(h) m(z,s)^2. The law: d(energy)/dm = -8 pi G m H_K(u), u = G m sqrt(10 s) (4 pi/3)/a0. H_K is fixed by
  asking for the exact law around one point mass. Members PK (all s), LK (extra part only for s > L*^2/10).
- T(D), the switch on windows denser than D times the mean, is looked at for health only. Mean = slice average.

W_ex = the extra part of the window energy (H replaced by H - 1). E[phi] = Int N sqrt(h) d3z Int dR W_ex(M(z,R),R), or the same with s.

## 2. Actions

**W1, one metric, windows read all mass through the metric (from NWT8's T2).** J = R_ab n^a n^b + sigma_ab sigma^ab
= D.A + A^2 - n.K - K^2/3.
S = (M2/2) Int sqrt(-g) { R - 2 Lambda - 4 (eta J + D eta.D eta/2 + D eta.D phi) - lambda K^2 } + Int dt E[phi] + everything[g].
eta and phi vanish far away (on a closed slice: their slice mean is taken out). One small number lambda.

**W2, ordinary matter only (from NWT9's C2).** As W1 with -4 eta J replaced by +4 A.D eta, plus NWT9's term -xi K^2 eta^2; baryons, light and neutrinos on g;
cold dark energy on g_c = g + (1 - exp(-2 eta)) n n.

**W3, no clock wave (from NWT3's E4).** GR in Hamiltonian form with the constraint pi/sqrt(h) = q(t) on the trace of the momentum, plus N sqrt(h) (M2/2)
{4 A.D eta - 2|D eta|^2 - 4 D eta.D phi} and E[phi]. One metric, all mass.

Each with windows B and K, cut (L, LK) or not (P, PK): 3 x 2 x 2 = 12 cells. The time slices: W1, W2 the clock's own equation; W3 the constraint
(constant q on a slice). All three expand with slices of constant K.

## 3. What is computed, and the lines

| row | asks | line |
|---|---|---|
| R1 static | equations of eta, phi, Phi, Psi; H_K exists and gives the law for a point mass | exact; 1e-3 numerically |
| R2 slip, G9/G5 | Phi - Psi | zero at leading order; size of the rest printed |
| R3 gravity waves, G4 | does any term touch the transverse part | speed within -3e-15 to +7e-16 of light |
| R4 modes | number, sign of kinetic and gradient terms as a function of S, the extra part's second variation; S for balls and heat windows at every density | no ghost, no gradient instability; elliptic parts named |
| R5 energy | second variation; bound under collapse; self-energy of one particle and its change of inertia | bounded as Newton's; inertia change under 1e-13 of the mass for bodies in free-fall tests |
| R6 moving galaxy | pull at 600 km/s at 30, 100, 300 kpc, 1e9 to 1e11 Msun | within 10 per cent |
| R7 frame numbers | alpha1, alpha2 at Saturn with the law off below 24 pc | 1e-4, 4e-7 |
| R8 even universe | extra terms in the expansion law | can they be zero |
| R9 cause | | record's criterion B (all signals run forward in the one cosmic time); criterion A printed |

Also printed, no line: pull left at Saturn (6.9e-15 m/s^2) and its tide (5.2e-27 s^-2), the ball cut against the heat cut. BLW3 grades those.
Growth, discs and lensing are other lanes'. A favourable word here is not a theory that passes.

**Word.** A cell is HEALTHY if R1 to R9 are met with no new premise beyond the law; HEALTHY AT A PRICE if met with premises that are named;
otherwise FAILS AT the first row missed. The lane's word per footing is the best cell's, and the result names the cell and says how the frozen
members P and L themselves (balls) do.

MUTATE: deep constant of H changed (3/4 to 1/2) and the auxiliary phi put on matter's side with the wrong sign in the wave part; the word must change, exit 1.
Lean: logic of the mode signs, convexity to S >= 0, the reciprocity of W2; a twin that must fail.

## 4. Attacks planned

(a) S < 0 anywhere; (b) uniform eta kills the universe (NWT9's H7); (c) a clock with no quadratic term of its own (NWT8's worry); (d) windows shorter than the
distance between particles; (e) clumping rate of cold gas at short wavelengths; (f) slices around the background of a galaxy: sign of the K^2 coefficient.

## 5. Hand estimates (disclosed, unverified)

- W1, W2 have one scalar with gradient term 2 k^2/S: they need S > 0, that is d[u(H-1)]/du > 0 on average, not only d(uH)/du > 0. For balls
  u(H-1) falls beyond u of about 2 as 128/u^2, so S should be **negative** inside anything with surface gravity above a0: balls FAIL AT R4 in W1, W2.
- H_K should have u(H_K - 1) rising for ever, about sqrt(ln u): heat windows should be safe.
- W3 has no such wave and only needs 1 + S > 0: balls allowed.
- lambda in W1 must exceed (8/3)|eta| of the deepest halo, about 1e-4.
- Expected: HEALTHY AT A PRICE 0.6; FAILS AT R4 0.25; other 0.15.

Termination line: BLW5; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
