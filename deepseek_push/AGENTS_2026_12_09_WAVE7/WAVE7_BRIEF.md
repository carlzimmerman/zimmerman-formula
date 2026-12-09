# Wave 7 brief (2026-12-09): the final mile — five fails, one structure

**The five fails on FRZ1's closure sheet (the source behind the CLN1 note): G0b, G13a, G10c, G2,
G11a.** They are not five independent problems. The record's closed routes point to one structure:

> **The cold sector is one U(1) modulus. Its charge (5.41 per baryon) is the modulus's own
> solution, not a delivered quantity. The law's boost couples through a self-gravity band-pass
> `S(q)`, `q = g_self(R)/g_ext(R)`: the boost is felt only in a window of self-gravity,
> `q1 < q < q2`, with `q1 ~ 0.16`, `q2 ~ 4`, a steep edge `n ~ 8`.**

Why this is the first single structure that can fit the record's four acceleration words at once:

| system | \(q=g_{\rm self}/g_{\rm ext}\) | \(S(q)\) | word |
|---|---|---|---|
| 105 outer HI (\(R_{\rm out}=3R_{\rm HI}\)) | ~0.05-0.15 | ~0 | Newtonian (G10c) |
| 1.5 M☉ pair, 20 kAU (MW field) | ~0.125 | ~0.14 | 14 % boost (G2's DR4 1.14-1.16) |
| SPARC/dwarf inner curves | ~1-3 | ~1 | full boost |
| Pal 4 core (41-49 pc, MW field) | ~5-15 | ~0 | Newtonian (G6) |
| Sun / Cassini (1 AU) | huge | ~0 | Newtonian (G1) |

The wide binary sits **at the low edge** of the window, so it gets a partial boost; the 105's outer
gas is **below** it; Pal 4's core is **above** it; the inner curves are **inside** it. The "same
acceleration" is irrelevant — the band-pass is in self-gravity, not acceleration. The band-pass is
also what a U(1) modulus with a finite coupling range would produce: too shallow, the charge is not
engaged; too deep, the field is screened by its own stress.

The other three fails are the charge profile, not the screen:

- **G0b:** the charge is the modulus's own solution (`J^mu = |q| u^mu`, conservation exact); rules 5
  and 6 become boundary conditions on the modulus at the third caustic, not hand-drawn layouts.
- **G13a / G11a:** the same charge profile at 0.5-1.1 Mpc / cluster outskirts supplies the outer
  shear; the band-pass modulates it. The record's multipliers (OSK1, CRL1, TAS1) are replaced by
  the profile's own integral.

**Rules.** Each lane must derive its number from the action/ontology with no gate-specific fitted
constant beyond the four allowed (5.41, the modulus mass, q1, q2). A lane that only fits the gate
is not a resolution and must say so. Pre-registered kills are named per lane. Lean only if fully
proven (zero sorry, axioms subset {propext, Classical.choice, Quot.sound}); the parent re-runs
every script and recompiles every Lean file. Footings never pooled; kappa = 1/2 and 5.41 remain
FITTED until a derivation passes; no gate word changes.

## Lane 1 — G0B_FIRST

Derive the cold charge from the one-object action. The modulus `Psi = (phi/sqrt2) e^{i theta}`,
`J^mu = |q| u^mu`, `grad_mu J^mu = 0`; the third-caustic crossing is where the clock's `u^mu`
becomes null and the modulus's phase is forced. Compute the charge per baryon, the 5.41 ratio, and
the CMB constraint (K1_CMB's `c_s^2` pass and its mass premise `mu >= 1.06e-24 eV`). Prove the
conservation identity and the boundary condition in Lean. The kill: if the modulus's own solution
cannot produce 5.41 without a hand-drawn layout, G0b stays FAILS.

## Lane 2 — G13A_FIRST

Derive the cluster outer shear at 0.5-1 Mpc from the charge profile + the band-pass, not the OSK1
multiplier. Use the committed cluster rows and KLC1; compute the profile integral, the
hydrostatic/miscentering bracket, and the predicted shear. The kill: if the profile undershoots
KLC1 by more than the justified bracket, the row stays FAILS. Lean the integral if algebraic.

## Lane 3 — G10C_FIRST

Compute `q` row-by-row for the 105 HUDs and SPARC (all, faint quartile, gas-rich) at the measurement
radius (`R_out = 3 R_HI` for the 105; the flat-curve/disk radius for SPARC), fit the band-pass
`S(q) = [q^n/(q1^n+q^n)] [q2^n/(q2^n+q^n)]` with q1, q2, n, and test the four words (105 ~0,
SPARC ~1). Report the per-row q, the fit, the AUC, and the first kill (the q errors, the R_out
convention). The kill: if no (q1,q2,n) gives the 105 ~0 and SPARC ~1 with the record's errors,
G10c stays FAILS. Lean the band-pass arithmetic.

## Lane 4 — G2_FIRST

Compute the wide binary's q (1.5 Msun, 20 kAU, MW field 1.78-2.2e-10) and the band-pass value the
DR4 boost needs (`gamma-1 = 0.14-0.16` corresponds to S ~ 0.14-0.16 of the full boost). Check Pal 4
(q high, G6 Newtonian) and Cassini (q huge, G1) with the same band-pass. The kill: if the band-pass
that gives the binary 14 % also boosts Pal 4 or Cassini, G2/G6 stay in the squeeze. Lean the
band-pass and the G2/G6 inequalities.

## Lane 5 — G11A_FIRST

Derive the 0.5-1.1 Mpc KiDS lensing from the charge profile + the band-pass, not the CRL1
multiplier. Use KLC1's committed numbers (form B 199 vs LCDM 8954; 2.3-2.4 sigma short). The kill:
if the profile still undershoots by more than the justified bracket, G11a stays FAILS. Lean the
two-halo integral if algebraic.

## Lane 6 — PUZZLE

Read the record and the five lanes' briefs. Construct the unified candidate: the action (one U(1)
modulus + the self-gravity band-pass coupling), the parameter count, the five resolutions, the gate
table it would produce, and the first measurement that would kill the whole structure. It is a
candidate, not an adoption; it changes no gate word. Include a Lean certificate of the algebraic
consistency (the band-pass and the charge-conservation core), zero sorry, axioms clean, mutant
bites. If the five lanes' numbers do not close, say exactly which fail is the load-bearing one.
