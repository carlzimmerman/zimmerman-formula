# AZT1 result: form B's a0 is constant; the evolving a0(z) is the law's, and no healthy action carries it

- **Criteria:** `FROZEN_CRITERIA.md`, 8f7085e378, committed alone first. **Not blind:** KAV1, L189Z1 and DOORS's A0Z1 row
  were read before freezing.
- **Files:**
  - `azt1.py` -> `azt1.out` / `.json`, 9 of 9 checks pass.
  - Mutation J -> -J: `azt1_MUTATE.*`, exits 1 with the ghost check failing, as stated in advance.
  - Independent second path: `azt1_second_path.py` -> `.out`. An Opus subagent wrote it from the action alone. It agrees
    on every number: the divergence of -rho g is -d rho; P_X = 1 + kappa^2 S/(8 pi); the force bracket is -6.30e5 /
    -5.21e5 at 1 AU; the ghost threshold under the mutation is u = 108.94.
  - Inventory: `azt1_inventory.md`, by a subagent (Opus), spot-checked below.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. No dark-matter particle. Adopts nothing.

## 1. Question 2: is a0 constant in form B? **PROVED.**

- **P1. a0 is a coefficient, not a field.**
  - a0, Lambda, b, mu_K, gamma_L and L* are coefficients of the adopted action (QX17 eq. A). None is a field, so no
    field equation exists for them.
  - Promoting a0 to a function adds to the field equation only terms in its gradient. Lambda does not enter the matter
    field equations at all.
- **P2. Lambda cannot evolve.**
  - The stress tensor of the Lambda term, -rho g, has covariant divergence exactly -d rho in an arbitrary metric. This
    was checked in sympy on an inhomogeneous metric, by both paths.
  - Lambda is coupled to no field: not P, not the khronon, not Q, not Pi, not matter. So nothing can exchange energy
    with it, and the Bianchi identity forces rho_Lambda to be constant.
- **P3. No other dark energy hides in the clock sector** (KAV1 R0). On the cosmological background, W(0) = F(0) = 0.
  The dust's quadratic term is w = +1.

**What follows:**
- Form B has no evolving dark energy. Its a0 is the same at every redshift for every solution of the action.
- **Form B's high-z prediction is the Lambda case: Delta = 0.00 dex** (L189Z1's own Lambda rows).
- L189Z1's DESI-envelope rows (-0.039 to -0.101 dex) are the **law's** rows, with DESI's evolving rho_DE(z) put in
  by hand. They are not form B's.

## 2. Question 3: the minimal extension in which a0 follows rho_DE

**The frozen narrow word on E2** (a0^2 = kappa^2 G (X + V), computed from items (i)-(iv)) is **CANDIDATE EXISTS (NOT
GRADED)**. On those items:
- the scalar's kinetic coefficient is P_X = 1 + kappa^2 S(u)/(8 pi) >= 1, with S >= 0 because S' = u^2/(1+u)^2;
- the background is pure quintessence, J = dJ/da0 = 0 at u = 0;
- a0(z) = kappa c sqrt(G rho_phi(z)) exactly.

**Read with the record, that word does not survive.** The inventory found that E2 is the record's **C''**.
`complete_theory_2026_11_04/CT18_CPP_FINAL_VERDICT.md:5` reads "the v3s action with a0^2 = kappa^2 G rho_phi". CT14
graded its full health:
- **"G0 FAILS: a gradient-type instability on static backgrounds wherever g/a0 > s*(1+w)"**
  (`CT14_Cpp_health/README.md:1`).
- The failure is in the mixing of the scalar with the khronon's velocity. That is the joint kinetic matrix both of
  this lane's paths flagged as unchecked.
- Unstable regions: inner galaxies (the Milky Way at 30-100 pc, ellipticals at 100 pc), for any realised thawing
  dark energy with 1 + w0 >= ~0.03.
- CT18 line 20: "only exact Lambda escapes, where the tie is trivial". It agrees with min K_s = 1, which is this lane's
  P_X >= 1.

**Every family on record** (inventory section 4):

| family | form | label |
|---|---|---|
| E1 / A0Z1 (DT1's action) | a0^2 = kappa^2 G V(chi) | a0(chi) FAILS / FAILS (forest gate missed by 600-1800 times; force bracket negative in the Solar System) |
| E2 / C'' (CT14, CT18) | a0^2 = kappa^2 G rho_phi beside v3s | G0 FAILS |
| CT7 (C, C') | portal inside v3s | stops at G3 (slope 0.41-0.66); C' flips phi's gradient at g/a0 > 109 |
| CT5, CT12 | four-form tie; leaf-global tie | G0 FAILS |
| Single-clock density portal (AC2 family) | a0^2 = b [X + V], phi is the clock | candidate, not adopted: positive FRW kinetic block; galaxy-background health unproved; no v3s pass transfers |
| AZC1 | separate cuscuton sets the scale | full health UNDECIDED |
| AZ40 | canonical potential portal | NO VERDICT, "NOT a completed healthy action" |
| AZ42 | a0(z) carrier | NOT EVALUABLE: "no verified healthy carrier" |

**Plainly: no healthy extension in which a0 follows an evolving dark energy is established in the families the record
has searched.**
- The two minimal ones are dead: potential-tracking (A0Z1) and density-tracking (C'').
- Two candidates have undecided health: the single-clock portal and AZC1's cuscuton.

**Gates any surviving candidate must be regraded on:**
- **G0/G8**, health: the joint kinetic matrix of the dark-energy field and the khronon. This is where C'' died.
- **G1**, the S3 quadrupole: a0 becomes a local field value.
- **G3**, PPN and planets: the field is sourced through J in the Solar System, where the bracket is about -6e5.
- **G4**, tensor speed: a new field mixes with the khronon.
- **G9**, preferred frame: the field's gradient is a second frame unless the field is the clock.
- **The forest row:** FRZ2's frozen gate. At the old stiffness (P0) a dark-energy-tracking a0 made the forest deficit
  worse; at P9 it has not been run.
- **G14**, the CMB with w != -1.
- **The DESI background rows** (STF2 / CSA1).

## 3. Question 1: the inventory (`azt1_inventory.md`)

**Hand-classed priority rows: 529.** These are deposited sources, README, STANDING, scorecards, closures and the
website.

| class | rows | deposited |
|---|---|---|
| LAW | 37 | 20 |
| FORM B | 20 | 16 |
| AMBIGUOUS | 115 | 80 |
| NOT A CLAIM | 357 | 249 |

Another 8,495 hits in other folders are keyword-classed only.

**Only one item ties the evolving a0 to QX17's form B: L189Z1** (deposited, DOI 10.5281/zenodo.24766965):
- `RESULT.md:21`: "form B's zero point moves down";
- the deposit tex at line 51: the DESI-centre gap stated beside form B's Lambda result.

The other FORM B rows are about retired theories, each deposited as that theory in its own time:
- the v7/v9 AeST completion ("a₀(z) DERIVED from the action", DOI 10.5281/zenodo.21895046);
- the June 2026 Theory of Gravity paper (DOI 10.5281/zenodo.20576494);
- the July de Sitter-Unruh MI theory (DOI 10.5281/zenodo.20965016).

**Spot-check (frozen rule: every 10th row from the first, rows 1-91): 6 of 10 agree.** I decided the four that did not:

| row | where | subagent | decided | reason |
|---|---|---|---|---|
| 31 | README.md:955 | NOT A CLAIM | LAW | It lists the deposited June paper "Dark Energy Sets the Galaxy Acceleration Scale: A Parameter-Free a0(z) Test": the title states the law's claim. |
| 41 | website `field-theory/page.tsx:27` | AMBIGUOUS | FORM B (older action) | "This programme contributes ... the derived a₀(z)": derived from the v9 AeST action. |
| 51 | website `page.tsx:517` | AMBIGUOUS | FORM B (older action) | "the v9 completion ... a ~13% decline by z = 2 on DESI's w₀wₐ fit" |
| 81 | website `RouteNotice.tsx:47` | AMBIGUOUS | FORM B (older action) | "the derived a₀(z) law — flat below z ≈ 20" |

**What the spot-check means for the counts.**
- The class counts are indicative only. The subagent tends to file "derived a₀(z)" statements about the retired v9
  action as AMBIGUOUS, so FORM B (older action) is undercounted on the public pages.
- The conclusion does not depend on that: no statement other than L189Z1's attributes an evolving a0 to QX17 form B.

## 4. Question 4

`OWNER_PAGE.md`: one page, proposals only.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
