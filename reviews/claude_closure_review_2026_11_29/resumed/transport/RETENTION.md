# Does newly arrived cold charge stay inside the halo?

In the reduced spherical calculation, a rank that reaches R₃ in pressureless collapse rebounds after polarization turns on. With the finite turn-on tested here, all 387 ranks must return outward through R₃ even if every baryon in the halo contracts at the time most favorable for retaining that individual rank. The outward return can be prevented only by changing the stated force or history, or by transferring additional energy. The lower bound on additional specific energy loss is 4.57–69.07% of the incoming kinetic energy on canonical and 6.00–68.71% on alternate. This is an individual-rank result. A steady aperture can exchange incoming and outgoing ranks.

## Initial state, force and switch

Use the 191 canonical and 196 alternate [common-bang pressureless arrivals](RESULT.md). Each rank independently carries the required cold mass Q, first crosses R=R₃ physically inward at the present epoch and has its radial velocity fixed by that collapse. Initially the co-moving uniform patch encloses baryon mass bQ with b=f_b/(1−f_b). The per-rank baryon cap cQ is the complete archived turnaround baryon mass. No final density or rest velocity is specified. The calculation follows the subsequent orbit, so it does not deliver a stationary halo by today.

After arrival use the isolated regular spherical force with unchanged enclosed cold rank, zero angular momentum and any allowed baryonic mass inside the rank. Lengths x are in R, energies in GQ/R and w=√(GQ/a₀)/R. For the full polarized endpoint, the outward acceleration is proportional to 1/(x²−w²), while cold gravity is inward with magnitude 1/x². At constant interior baryon ratio b, the potential per unit charge is

    V_b(x) = −(1+b)/x + H(x),     H(x) = atanh(w/x)/w,     x>w.

The logarithmic wall ensures a first inward turning radius above w. At fixed enclosed Q the ordinary and polarized cold forces appear once each. An actual crossing where Q changes, flux from other ranks, and a field stress transporting energy between shells are outside this force equation. The action-level cost of changing the stiffness is separate from the positive orbital work from changing the effective force.

Start with the physical inward kinetic energy K from the pressureless solution. Two explicit comparison histories turn on the coefficient of H. One is immediate at x=1. The other increases smoothly as λ=3t²−2t³, t=(1−x)/0.1, on first descent from x=1 to x=0.9, then stays at one. Every row has enough incoming kinetic energy to finish that interval even when the inward attractive force is dropped. The work added by the changing force, fixing its potential to zero at infinity, is W=∫H(x)dλ. This is H(1) for the sudden switch. W/K ranges from 0.953–1.116 and 0.952–1.109 (sudden), or 1.005–1.186 and 1.003–1.177 (finite), in canonical and alternate order. This interpolates the two limiting accelerations; it supplies neither a finite-stiffness field solution nor a dynamical predictor for the transition radius or duration.

## Bounding what baryonic assembly can remove

The strongest inward orbit at every first-descent radius has all cQ baryons inside from the start. Let m be its pericentre. With its full potential after turn-on, m is the inner root of

    V_c(m) = K − (1+c) + W.

The sign follows directly by integrating the radial work from x=1. Every allowed first descent has x≥m because its inward baryon acceleration never exceeds the comparison force. This remains true if baryons also assemble during the switch. We test escape through two finite radii Y, either 1 or T=r_ta/R. The relevant energy is its excess over the instantaneous potential at Y. This removes any time-dependent additive potential.

Consider any spherical baryon shell with mass db in units of Q and radius s. Its potential difference between x and Y per unit db is p(x,s)=−1/max(x,s)+1/max(Y,s). For x≤Y and monotone shell contraction, work removes relative energy only while x<s<Y. Its maximum loss before first outward passage through Y is bounded by the loss at fixed x=m, since x≥m throughout the first excursion. This follows by integrating ∂p/∂s=1/s² on that interval and zero elsewhere. Include the shell's actual initial potential at x=1. Integrating the resulting inequality over all allowed mass gives

    E−V(Y) ≥ K − (1−1/Y) + W − H(Y) − c(1/m−1/Y) + b(1−m²)/2 .

The final positive term uses the actual initial homogeneous baryons within x=1: their differential mass is 3bs²ds and their contribution is ∫₀¹3bs²[1/max(m,s)−1]ds. Exterior baryons may start anywhere outside x=1. Arbitrarily fast contraction is allowed in deriving this upper bound on work. A speed limit would reduce the permitted class.

If this excess stays positive after the switch, an outward turning point below Y is impossible. At an outer turning point the net force must be inward. The condition is B(<x)/Q ≥ w²/(x²−w²), which remains true at larger radii at that same time because the left side is nondecreasing and the right side decreases. The potential at the putative turning point would then be at most V(Y), contradicting the positive gap. The wall gives an inner reversal; a limiting rest state in a monotone baryon history is likewise inconsistent with the strict positive gap. A nonpositive bound is inconclusive.

| Switch | R₃ recrossings certified, canonical / 191 | R₃ recrossings certified, alternate / 196 | Turnaround recrossings certified, canonical / alternate |
| --- | ---: | ---: | ---: |
| Sudden | 188 | 195 | 127 / 135 |
| Finite inward ramp | 191 | 196 | 133 / 141 |

The finite-ramp energy shortfall at R₃ ranges from 105 to 7,686 (km/s)² on canonical and 85 to 10,428 (km/s)² on alternate. These are per-rank lower bounds on additional specific work if the rank must remain inside on its first outward motion. They cannot be added across the independent halo examples. For sudden turn-on the four unresolved R₃ cases remain open under this broader shell contraction bound.

## A narrower construction and its limits

If the initial bQ always stays inside the cold rank and later mass increases the central point source from bQ up to cQ, its greatest possible relative work is bounded by (c−b)(1/m−1/Y). This point-source class forces every rank to recross R₃ for either switch. Without any subsequent assembly all ranks cross turnaround in this isolated model. In contrast, putting the remaining mass in at the unperturbed first pericentre gives an explicit negative excess at turnaround for 39/35 ranks after sudden turn-on and 34/30 after the finite ramp. The final fixed potential then confines these ranks inside turnaround, though they still leave R₃. The assembly impulse is a deliberately favorable external work supply. A strict negative margin survives sufficiently narrow smooth perturbations of that schedule. No gravitational assembly history producing the needed timing is exhibited.

The post-arrival isolated model omits cosmic expansion, background subtraction in the polarized source and the cosmological constant. Evaluated at arrival, the maximum ratios of the omitted Λ acceleration to GQ/R₃² are 0.00084 and 0.00080. The maximum homogeneous cold mass inside R₃ is 0.000163 and 0.000155 of Q. At turnaround the corresponding omitted Λ force can reach 2.04 / 1.95 times the cold force and the background charge can reach 0.396 / 0.378 of Q. The outer-aperture results are therefore properties of the isolated force and require a cosmological re-evolution for halo applications. The mass cap is held fixed. CLA2 or survey-selected phase-space velocities and a prior on seed amplitude enter none of the post-arrival work inequalities. The arriving rank, its velocity, and the aperture do inherit the CMB-conditioned KD1 background and archived halo construction.

TFD1's baryon-work example reconstructed incoming velocities from a resting final state. TFD2's assembly and adiabatic tests used measured CLA2 tracer velocities in a frozen target potential with prescribed endpoint polarization. CKC1 priced a proposed stiffness switch in the field energy at fixed dust charge. Here the incoming speed comes from a common-bang collapse; a rank's own excess charge generates its subsequent recoil and its endpoint follows from the forces. The missing physical input is a rule for when the force changes and what exchanges energy or replaces the rank after crossing. A multiple-stream steady mass, a genuinely evolving stiffness, anisotropic forces and moving boundaries could change the result.

## Reproduction

From the repository root, with NumPy and SciPy available:

```bash
python3 -B reviews/claude_closure_review_2026_11_29/resumed/transport/retention.py /tmp/retention.json
python3 -B reviews/claude_closure_review_2026_11_29/resumed/transport/assembly_bound.py /tmp/assembly-bound.json
```

The scripts use the versioned primary result in their parent calculation. Radial-force quadrature independently reproduces the analytic potential difference; analytic and numerical integration of the initial baryon contribution agree within 10⁻¹². SHA-256 source/result hashes for the point-source work test are `2122885769193c4715f3fdbe79fee88585d0d138b42f26acce695ed641eb6581` and `355347712fadf944317836f5fea569fe8ecfe33dc5f4015e3eedd68b2a9c68b0`. For the general contracting-shell bound they are `53d5b1f4b4d3f6625f8349a20c2a467c8c2aae764632d26071c0634b67bac000` and `7c2ddb3e696a4d27d81d48f71f3d4637c56432f0695089084a46b04a933b0d8b`. Both Mathbox manifests passed current-input and result hash validation.
