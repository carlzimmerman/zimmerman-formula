# HSF1 frozen criteria: does CLF3's term make a galaxy's halo by itself?

2026-12-22. Committed alone, before any program or number of this lane. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) graded apart, never pooled. Cold dark energy, never a particle. No download, no data.

## 1. The question

In form B the size and the charge of a galaxy's halo are put in by rule (rules 4 and 6). CLF3's term (stiffness mu where the clock falls, none where it is held) ends static halos by itself. Start from the expanding universe, let ordinary matter gather into a galaxy. **Does the clock get held, does the medium come to rest in the static halo, and is the charge that ends up inside the same for every history, and close to what the law needs?**

## 2. What the record already settled (not repeated)

| lane | settled |
|---|---|
| COL1 (`fable52_push/COL1_clock_collapse`) | constant mu_K 0.1 to 3.71, no key, point seed: clock falls like test particles, folds at the centre after 0.06 to 0.15 Gyr; only about 1.06 M_b of charge turned round by today, 1 to 4 per cent of the law's halo |
| FLD1, VSH1 | folded region ends at 0.52 of the turnaround radius; with a shock and heat the medium comes to rest, but holds 0.9 to 1.4 M_b, short by 28 to 95 times |
| LFS1 | charge comes only with the flow; a halo at rest cannot grow |
| SHO6 | for any term that conserves charge, every inflow is an exact solution: the amount is starting data |
| GCR1, NED5 | other switches, mu 8.9e6 per Mpc: never held, 2 to 50 M_b against 59.5 |
| MBF3 (w = 0, no held start), MBF6 | mu 0: gathers far too slowly; streams cross and three continuations differ |
| CLF3 and its blind reader | static halos of this term form a continuous family of sizes |

**New here:** a key on |grad Xi| (a falling clump then repels itself, theta/(1 - theta) times its own gravity), mu 4 to 10 per Mpc and mu falling with time, ordinary matter that gathers from a region instead of a seed added on top, overdense starts, and halos that need only about 4 to 30 M_b (CLF3's table) instead of 60. **Not seen:** any time run of this term.

## 3. Equations (sources in brackets)

Clock field Xi = Phi - d_t sigma + |grad sigma|^2/2, v = -grad sigma, u = |grad Xi|/a0, S = mu |Xi|/a0, eta(u, S), s = -d eta/du [CLF3 section 2, `clf3_term.py`]; time-dependent action L = (a0^2/4 pi G)[u - ln(1 + u) + eta] - |grad Phi|^2/(8 pi G) - rho_b Phi [COL1 part 1 with the stiffness term replaced].

1. Hold: div(a0 f e) - a0 mu eta_S sign(Xi) = 4 pi G N, f = u/(1 + u) - s.
2. Poisson: lap Phi = 4 pi G (rho_b + N), plus the usual Lambda term.
3. Charge: d_t N + div(N v) = 0. Motion: Dv/Dt = -grad Phi + grad Xi.
4. Mean universe: v = H r, Xi = -4 pi G N/mu^2, so grad Xi = 0: nothing held, plain dust.
5. mu(t) set by the clock's own time adds a charge source of order |Xi|/c^2 (about 1e-6); dropped, size printed.

**After streams meet** the equations need a continuation. Three, never merged: **S** (one clock, charge and momentum conserved, collisions lose energy), **H** (one clock, velocity jump regardless of charge), **M** (streams pass through each other). S is the only one that conserves momentum and can bring the medium to rest, so it is the kindest to the idea. **S votes**; H and M are printed beside it.

## 4. Runs

One radial dimension, start at redshift 20, h 0.674, omega_b 0.0224, medium 5.41 times ordinary matter. theta 0.8.
- M_b 1e9, 1e10, 1e11 Msun; Hernquist body, half-mass radius 2, 4, 8 kpc. It gathers from its own share of a region that holds X M_b of ordinary and 5.41 X M_b of cold dark energy; the rest stays spread out.
- **Histories, 12 per cell:** gathering centred at 1.5 or 6 Gyr; lasting 0.3 or 2.5 Gyr; start of the region: no overdensity (X = 1); overdense so that plain dust would turn round at the gathering time, X = 1; the same, X = 3.
- **Stiffness, 5 cases:** 4, 6.3, 10 per Mpc constant; STEP: 1000 above redshift 2, falling to 6.3 (tanh in redshift, width 0.5); POWER: 6.3 (1 + z)^4.
- 360 runs in reading S. Readings H and M: 1e10 Msun, mu 6.3 and STEP. Brackets, no vote: theta 0.5; X = 10; start redshift 40; body twice as large.

Recorded: held radius, charge inside, total pull over the law's pull at 10, 20, 50 kpc, time to settle, first crossing or shock.

## 5. Words (values at redshift 0, averaged over the last 0.5 Gyr)

R_s, Q_s = edge and charge of the largest static halo of the term for that mass, today's mu and footing.
- **A run FORMS** if a region from 2 kpc out to at least R_s/4 is held: u above u1(S), speed below 0.1 of the circular speed, a0 u within 10 per cent of the pull.
- **Amount** A = charge inside R_s over Q_s. **Unique:** (largest - smallest)/(2 median) over the 12 histories at most 0.20. **Close:** median A between 0.8 and 1.25.

Word of a stiffness case, per footing:
- **FORMS BY ITSELF:** at all three masses at least 10 of 12 runs form, and A is unique and close.
- **DOES NOT FORM:** at two or more masses fewer than 6 of 12 runs form.
- **FORMS BUT AMOUNT DEPENDS ON HISTORY:** everything else.
- **NOT EVALUABLE:** a known answer below fails, or more than 2 of 12 runs of a cell stop before today; the reason is given.

**The lane's word per footing is that of the kindest case.** All cases are printed.

## 6. Known answers, before any run counts

1. A static halo of the term (the three masses) stays put for 5 Gyr: edge within 2 per cent, speeds below 0.02 of circular.
2. Key off, mu 1e5 per Mpc: a dust ball turns round and collapses as the textbook cycloid (0.5 per cent); outer shells follow secondary infall, turnaround radius growing as t^(8/9) within 0.02 in the power.
3. Small waves in a uniform medium at rest: omega^2 = 4 pi G N (theta k^2 - mu^2)/((1 - theta) k^2 + mu^2), KYN1's formula, both signs, within 2 per cent.
4. Charge exact; energy, dissipated part counted, within 2 per cent of the energy exchanged, in a box without expansion.
5. Twice the shells: A and the three pulls within 5 per cent, six runs that vote.
6. MUTATE: grad Xi force lowered by 10 per cent must break 1; key left out of the hold equation must break 1 or change A.

## 7. Afterwards

If A is not unique: what sets it (tested by a fit of A on the charge of the region and on the other inputs), and the smallest extra ingredient that would fix it, on paper only. Attacks on the lane's own word before the page is written: kindest continuation, kindest supply, larger region, no shock.

## 8. Expected, written now

DOES NOT FORM 0.35, AMOUNT DEPENDS 0.50, FORMS BY ITSELF 0.05, NOT EVALUABLE 0.10. Reason: the charge is conserved and the static family is continuous, so the supply should set the amount; a stiff medium at 4 to 10 per Mpc resists gathering before redshift 2.
What a word means: FORMS BY ITSELF would remove rules 4 and 6 from the list of things put in by hand for this one term, today, in a sphere. It would not make the term right: CLF4's slow fall and the early universe stay. DOES NOT FORM or AMOUNT DEPENDS leaves form B as adopted untouched, since its rules are put in by hand.

HSF1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
