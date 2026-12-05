# FMC1 result: form C's first build. NO VERDICT as frozen (a check could not be met as designed); under D1, the core idea clears form B's energy wall and sorts galaxies from clusters, but not groups at v*

**Frozen word, both footings: NO VERDICT.**
- KA-pot failed as frozen. It compared the potential integral with the deep-MOND closed form at 1e8 Msun to 1e-3, but
  at that mass R_3 is not deep enough in the MOND regime: g_N / a0 is 1.2e-3 there, and the integral reads 1.00612 of
  that form.
- The independent review showed no layout mass reaches the 1e-3 line, so the check was unreachable as designed.
- The code is right: the numerical integral equals the law's exact closed form to 1.00000000 (DEPARTURES D1).
- The words below are read under D1. Changing the frozen word would need an owner-dated amendment.

**Record.**
- **The owner's ask:** "common bro.. we need to figure it out", "ultrathink", then "Build form C (Recommended)".
- **Decision:** b3f427e8c7. **Criteria:** origin f0fd88247b, committed alone first. Commit 6145365abc on origin is an
  empty replay duplicate of that criteria commit, with no file changes, made when the result was pushed. **Code:** committed before the
  first run.
- **Departures:** D1-D10 in `DEPARTURES.md`.
- **Review:** an independent Opus review found one real bug, the X-COP radius units (D6). It was fixed, the lane was
  rerun, and no word moved.
- **Files:** `fmc1.py` -> `fmc1.out` / `fmc1.json`; log `run_fmc1.txt`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B stays adopted. The cold field is a field, never a particle. POST
HOC, not blind. Adopts nothing.

## What form C is (version 0)

Form B's clock carries both the CMB's cold share and the law's halo. The record shut every door that keeps both in one
field (JCL1). Form C splits them:
- **A law-clock:** the v3s law sector, with no cosmic charge.
- **A separate cold field:** P9's pure dust, carrying the 5.41 share.
- **A coupling:** where the law-clock stands, the cold field's energy per unit mass rises by up to v_b^2 / 2, with
  v_b = v*(0).

Slow systems reflect the cold field. Fast systems' infall pays the step. Nothing converts into the law's halo.

## Part A: the action's limits (sympy). All PASS under D1

| limit | result |
|---|---|
| A1 FRW | U(0) = 0 and dU/d\|A\|(0) = 0. The background is P9's dust + GR + Lambda, with the law-clock inert |
| A2 linear | S(y) - y^2 = -y^4. U is second order about A = 0, so linear cosmology is P9's plus the law-clock's own response (W-C1) |
| A3 static | v^2/2 + Phi + U is conserved along a path, so a step U reflects every element whose energy is below its top |
| A4 Solar System | g(1 AU) / a_b is about 6e9, so U = v_b^2/2 (1 - S underflows to 0) |

## Part B: the walls ledger

| wall | word | why |
|---|---|---|
| W1, the law and the supply are one structure | **OPEN** | The law is not limited by the cold share. But the law-clock's phantom charge has zero cosmic mean and must be compensated somewhere. E17 graded a Gauss-neutral layer around each system (5-28 % of the law at 100 kpc). Where form C's dynamics put the compensation is not computed |
| W2, one length | **BYPASSED BY CONSTRUCTION, conditional on W-C1** | Exclusion is by the step U, not by a stiffness. The cold field keeps P9's stiffness everywhere |
| W3, the switch's price | **PAYABLE IN BUDGET (TRANSFER NOT COMPUTED)**, both footings | Cost / the law-clock's standing energy is 6.9e-9 to 9.9e-9 (canonical) and 9.2e-9 to 1.3e-8 (alt) per B21 bin. Form B's conversion cost 5.7-242 times the infall budget; form C's step costs about 1e-8 of a far larger budget |
| W4, no outlet | **NOT NEEDED** | Nothing converts. The kicked cold field carries the energy as its own motion |
| W-C1, the law and the barrier on the cosmic web | **OPEN (decisive)** | Below 1/mu_K (10 Mpc) the law-clock is not geodesic on the web. If it stands there, the law turns on in filaments (growth enhanced) and so does U (the cold field expelled from the web) |
| W-C2, a single-valued cold field | **SHARED WITH FORM B** | A single-stream scalar cannot multistream. The clusters' collisionless reading (Bullet) is the same open question as for form B's reference layout |
| W-C3, the Solar System | **PASSES BY CONSTRUCTION** | No SPARC galaxy keeps its cold share, so the Milky Way holds none for JDB1's band to act on |
| W-C4, new numbers | **STATED** | a_b = a0 / 100 is one new choice. v_b reuses v*(0) |

## Part C: one barrier, three classes

The rule: a system keeps its cold share if the escape speed from R_3 to r_ta, in the law's potential of its baryons,
exceeds v_b.

| class | canonical (v_b = 668.5 km/s) | alt (v_b = 807.9 km/s) | the record's content |
|---|---|---|---|
| SPARC galaxies (175) | **0 / 175 keep it: CONSISTENT** (escape 64-554 km/s) | 0 / 175: CONSISTENT (67-581) | none |
| Lovisari groups (20) | **20 / 20 keep it: INCONSISTENT** (832-1,431 km/s) | 20 / 20: INCONSISTENT (872-1,497) | partial (f 0.9-3.5) |
| X-COP clusters (12) | **12 / 12 keep it: CONSISTENT** (2,004-2,730 km/s) | 12 / 12: CONSISTENT (2,098-2,857) | most (f 4.2 / 3.8) |
| **Part C word** | **ONE BARRIER SORTS GALAXIES, CLUSTERS** | the same | |

**Fragility.** Upsilon 0.4 and 0.6 for SPARC, stars x 1.3 for groups, and stars x 1.15 where clusters lack a stellar
profile all leave every class word unchanged.

**Information, POST HOC (D4).** A single barrier at 881-1,316 km/s (canonical) or 923-1,377 km/s (alt) would put every
class on the record's side. That is 1.3-2.0 x v*(0) on canonical and 1.1-1.7 x on alt. It would be a new number, not v*.

**Checks.**
- KA-v*, KA-node and both twins pass. Raising v_b tenfold empties the clusters, and lowering it tenfold fills the
  galaxies.
- The scipy second route agrees to 1e-9.
- KA-pot fails as frozen (D1).

## What it says

1. **The idea clears the wall that killed form B.**
   - In form B the cold charge had to convert into the law's halo, at a cost 5.7-242 times the infall energy, with no
     outlet.
   - In form C nothing converts: slow systems reflect the cold field.
   - The step's cost is about 1e-8 of the law-clock's standing energy. Whether the coupled equations actually move that
     energy is not computed.
2. **One barrier separates galaxies from clusters with room to spare.** The fastest galaxy escape speed is 554-581
   km/s; the slowest cluster's is 2,004-2,098 km/s. At v* the barrier puts every group on the cluster side. The record
   says groups hold part of their share. A barrier near 1.5 v* would put groups in between, but that is a new number.
3. **The decisive question is still open (W-C1).** Does the law-clock stand on the cosmic web? If it does, both the law
   and the barrier switch on in filaments, and the cold field cannot build the web the CMB-era growth needs. This is
   the next lane.
4. **Form C is not a theory yet.** This lane wrote its action (version 0), checked its limits and screened its core
   idea against the record's numbers. It did not solve its field equations, compute the energy transfer, place the
   phantom's compensation (W1) or settle the web (W-C1).

## What form C needs next, in order

1. **W-C1.** The law-clock's linear response on the web: is A about 0 there with I0 = 0 and mu_K 0.1 per Mpc? If not,
   find a law-clock stiffness that keeps the web geodesic while galaxies stand.
2. **The coupled equations of S_bar:** the energy transfer and stability across the step.
3. **W1.** Where the zero-mean phantom charge goes.
4. **The groups:** whether a barrier tied to the record's own numbers, not a new one, sorts them.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B stays adopted. Adopts nothing.

## Addendum 2026-12-05: where the step actually sits (the lead session's reading, checked here; no word changes)

- **Where the action puts the step.** U turns on where the law-clock's acceleration exceeds a_b = a0 / 100. In the
  deep regime g = sqrt(G M_b a0) / r, so that is r_step = 100 r_M:
  - about 0.85 Mpc for a Milky-Way M_b of 6e10 Msun, close to the turnaround radius;
  - about 40 Mpc for a 1e14 Msun cluster.
- **What Part C used instead.** It took the escape speed from R_3, an R_3 to r_ta proxy. The action's own boundary is
  r_step.
- **What follows:**
  - For galaxies the whole turnaround sphere is inside the step, and the kick v_b exceeds the escape speed from it.
    Exclusion holds, and more strongly.
  - For clusters the cold field sits inside the step out to tens of Mpc. It is kicked by v_b and stays bound where
    the escape speed exceeds v_b, as Part C found.
  - **A new consequence.** Around galaxies the cold field is excluded from the whole Mpc-scale sphere. So form C's
    lensing at 0.5-3 Mpc is the law's phantom plus neighbours, with no reference layout. That differs from rule 6, and
    it can be checked against KRR1 / KSY1 / HFG1.
- **Also noted.** Typical accelerations on the cosmic web today, 0.01 to 0.03 a0, sit above a_b. So W-C1 decides more
  than growth: it decides whether the barrier is on almost everywhere outside voids. a_b may be forced, not free.

## Addendum 2026-12-05 (later): the "kick" has no mechanism in the action

- Part C and the addendum above assumed that cold field already inside a standing region "is kicked by v_b" when the
  step turns on.
- FMC5 (origin 36bd03183e), Part 4, shows this does not happen. A step that rises in place forms its plateau around the
  cold field already there and exerts no force on it. Only matter crossing the edge later meets the wall.
- In a two-component collapse from the Hubble flow, the cold field leads the collapse and every galaxy ends in the cold
  phase.
- Part C's sorting is therefore a statement about energies only, with no mechanism behind it. W3's "PAYABLE IN BUDGET"
  stands as a budget statement.
- Form C as a whole: FCL1 (origin 874e1a3112).
