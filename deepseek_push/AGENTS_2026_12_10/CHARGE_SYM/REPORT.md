# CHARGE_SYM — the charge action brute-forced: the best action, the profile, the gates, the no-go

**Word: NO-GO over the field-level charge grammar. The charge action's own terms — a second scalar
with V(chi) and a coupling to the trace of T, a vector B_mu, a Gauss-Bonnet coupling, a non-minimal
derivative coupling, the fifth-force screen — cannot carry the cluster charge. G11a stays FAILS,
G13a stays FAILS, G0b stays FAILS; the tally stays 10 / 5 / 2. The charge stays free: 5.41 and
kappa = 1/2 remain FITTED. No gate word changes.**

The lane's best action is written down in full (§3): a second scalar `chi` with a **bumped
dilaton** potential `V(chi) = V_0 exp(-chi/M) × (one localized feature)`. It reproduces **all
three** of the record's share anchors — 5.41 at the cosmic mean, **20.46 at the G11a bin-1
region**, 5.4070 at recombination — with five fitted constants, and it has two realizations:

- **as a potential** (the brief's grammar: a second scalar with V(chi) and a coupling to T), its
  lensing ESD is **exactly zero**. The first kill is one line of algebra: a field at its potential
  minimum has `p = -rho`, so `rho + p = 0`, and the lensing convergence is
  `4 pi G Int (rho+p) dl`;
- **as dust** (the record's own rotating-phase condensate at the same share), it lenses in full.
  Its derived ESD supplies **69 %** of the 0.762 Mpc datum and takes G11a's 0.5-1.1 band from
  **+6.16 sigma to -0.28 sigma** on the deciding baseline — the closest that band has come in the
  record — but the same ESD lands on 1.3-2.7 Mpc, where the model is already over: G3M goes to
  **-10.24 sigma** and chi^2 stays at 279/48. **G11a still fails on both baselines.**

Candidate physics only. **Adopts nothing. Changes no gate word.** kappa = 1/2 and 5.41 stay
FITTED. Footings are never pooled: every number below is produced on canonical and alt separately
where a footing enters, and the charge-action numbers are footing-blind (they are ratios of
densities), so they are stated once. No network. Nothing is written outside
`deepseek_push/AGENTS_2026_12_10/CHARGE_SYM/`. Every number is produced by the five scripts in
this folder or read from a committed file named inline:

- `cs_action.py` — the exact algebra (sympy, 25 checks, exit 0; mutant exit 1).
- `cs_numbers.py` — the three anchors, the CMB ledger, the six families, the best action
  (20 checks, exit 0; mutant exit 1).
- `cs_solve.py` — the field profile from the Klein-Gordon equation (11 checks, exit 0; mutant
  exit 1; ~12 s).
- `cs_search.py` — the PySR symbolic search and the grammar enumeration (5 checks, exit 0;
  mutant exit 1; ~70 s).
- `cs_gates.py` — the committed G11a and G13a harnesses with the derived ESD, both calibrations
  (20 checks, exit 0; mutant exit 1; ~3.5 min).

---

## 1. The question, and the three densities the record already fixes

The profile grammar (MASTER_CHARGE: 0 / 1,656 and 0 / 901) and the vortex (VORTEX: max dq 0.011
per baryon, 137–1,391× short) are closed. What has not been brute-forced is the charge action's
**own terms**. This lane searches them and tests them against the exact committed gates.

Everything hinges on three densities, each already on the record:

| density | value | anchor | source |
|---|---|---|---|
| `rho_b0` | 1.8097e-12 eV^4 (4.1992e-28 kg/m^3) | **q = 5.41** (FITTED) | F1A B2 / K1_CMB |
| `21.441 rho_b0` | the G11a bin-1 region mean | **q = 20.46** | CLUSTER_AUDIT §5 |
| `1.3349e9 rho_b0` | recombination, z = 1100 | **q = 5.4070 ± 0.0062** | K1_CMB; CSA1's 100 theta* |

The third row is the one this lane found to be decisive, and it is not an upper bound. The
record's cold sector is **present** at z = 1100 at 5.41 per baryon (`rho_d/rho_tot = 0.6330`,
CLUSTER_AUDIT §6): the CMB is a **fixed point** at 5.41, not a ceiling. CSA1's
`100 theta* = 1.04101 ± 0.00025` allows a share change of ±0.00616 per baryon (2 sigma), i.e.
q(rec) in [5.4008, 5.4132]. The estimator is the audit's own and reproduces its 1889 sigma at
dq = 15.05 (`cs_numbers.py` N2b).

The region's mean is computed from the record's committed numbers: `r_ta = 0.6911 Mpc`, the
region's baryons `X/5.41 M_b = 1.8393e11 Msun`, so `rho_region = 1.3303e11 Msun/Mpc^3 =
21.4411 rho_b0` (N1a). A share of 20.46 there is 3.782× the cosmic share and requires the
field's energy density to rise by `20.46/5.41 × 21.441 = 81.09×` over 21.44× in density.

---

## 2. The exact algebra: what each charge-action term can and cannot do

`cs_action.py`, 25 sympy assertions. The four that decide the lane:

### 2.1 The lensing-potential theorem (A1) — a conformal scalar's fifth force does not lens

For a conformal coupling, `g_J = A^2(chi) g_E` with `A = 1 + dlnA`. Expanding the Newtonian-gauge
metric to first order in *both* the perturbation and the coupling,

    Psi_J = Psi_E + dlnA ,      Phi_J = Phi_E - dlnA      =>      Phi_J + Psi_J = Phi_E + Psi_E .

The scalar shifts the two potentials equally and oppositely. **The lensing mass `Phi+Psi` is
untouched; the dynamical mass `Psi` carries `2 beta^2 Phi_N`.** G11a and G13a are *lensing*
ESDs. So the whole fifth-force route — chameleon, symmetron, dilaton, screened or not — is closed
before any parameter is chosen: it cannot move the gates at all. What a conformal scalar *can* do
is change the dynamical mass, which is not what these two gates measure (and which runs the wrong
way, §2.2).

### 2.2 The pressure theorem (A2–A5) — potential energy does not lens

For a static canonical scalar in a cluster (flat background, isotropic average):

| component | `rho` | `p` | `rho+3p` (dynamical) | `rho+p` (lensing) |
|---|---|---|---|---|
| potential minimum | `V` | `-V` | `-2V` (repulsive) | **0** |
| gradient | `(1/2)(grad chi)^2` | `-(1/6)(grad chi)^2` | 0 | `(1/3)(grad chi)^2` |
| dust (rotating phase) | `rho` | 0 | `rho` | `rho` |
| Proca `B_0` | `rho` | `+rho/3` | `2 rho` | `(4/3) rho` |

`kappa = 4 pi G Int (rho+p) dl`. A field sitting at its potential minimum contributes **nothing**
to the lensing convergence, and its dynamical contribution is **negative**. A field at a potential
minimum can hold 20.46 per baryon and remain invisible to G11a and G13a. Only dust (the record's
own A2 completion, `p = 0` exactly) lenses in full.

### 2.3 The chameleon monotonicity theorem (A7–A9) — the share falls with density

With `V'(chi_min) = -beta rho/M_Pl` and `q = V/rho`,

    dq/drho = beta^2/(M_Pl^2 V'') - V/rho^2 ,      q rises with density  <=>  beta^2 rho^2 > V V'' M_Pl^2 .

For the inverse-power chameleon `V = M^4 (Lambda/chi)^n` the identity is exact:

    q ~ rho^(-1/(n+1)) ,        dlnq/dlnrho = -1/(n+1) < 0 for every n > 0 .

At the cluster region that gives q = 1.17 (n = 1), 1.95 (n = 2), 2.51 (n = 3) — **below** the
cosmic 5.41. A chameleon lowers the local share; G11a bin 1 needs it raised to 20.46. The same
algebra in potential language: `q` increases with density **iff `ln V` is concave in `chi`**
(`V'^2 > V V''`), which the inverse-power family violates at every point of its physical branch.

### 2.4 The dilaton is constant, and the CMB excludes every other monotone family

`V = V_0 exp(-chi/M)` gives `q = beta M/M_Pl`, exactly constant (A10). It is the *only* family
that can be the record's cold sector: the CMB fixed point demands 5.4070 at recombination, and
the dilaton delivers it for any M. But a constant share has no cluster excess — it is form B in
field language.

The ledger (`cs_numbers.py` N3), q at recombination for each family normalised to q(rho_b0) = 5.41:

| family | q(rec) | sigma_theta |
|---|---|---|
| the record (charge locked to baryons) | 5.4070 | 0 |
| inverse-power chameleon, n = 1 | 1.48e-4 | **6.4e3** |
| inverse-power chameleon, n = 2 | 4.91e-3 | 6.4e3 |
| inverse-power chameleon, n = 3 | 2.83e-2 | 6.3e3 |
| tracking dust `q ~ rho^1.434` | 4.94e4 | **4.1e3** |
| Proca vector `q ~ n_b` | 7.22e9 | **4.2e3** |
| Gauss-Bonnet (xi at the cluster need) | 9.92e11 | 4.2e3 |
| the dilaton (`q = beta M/M_Pl`) | 5.4070 | 0 |

For `q` far above 5.41 the `r_s` shift saturates at 100 % and `sigma_theta` saturates at
`1/(2.4e-4) = 4.2e3`; the Proca and GB rows are at that ceiling, i.e. their actual violation is
much larger than 4.2e3 in q (1e9 and 1e12) and only the `theta*` metric conceals it.

Reading: as a **replacement** for the cold sector, every family but the dilaton is excluded. As an
**add-on** (q(rec) <= 0.0062) only the chameleon survives — and then its cluster share is 1.2–2.5,
i.e. it makes G11a worse. The two columns are the same statement: *the family that passes the CMB
cannot bump, and the family that bumps cannot pass the CMB.*

### 2.5 The other terms

- **Symmetron (A13, N6).** `rho_SSB = M^2 mu^2` and `V_0 = mu^4/(4 lambda)`; the meV vacuum scale
  (`V_0 = 9.8e-12 eV^4`) fixes `mu = 2.50e-3 eV`. With `M = M_Pl` that puts
  `rho_SSB = 3.7e49 eV^4 = 2.05e61 rho_b0` — the symmetry is **never** restored at any
  astrophysical density. To put `rho_SSB` at the cluster's 21.44 rho_b0 requires
  `M = 2.49e-3 eV` and `beta_eff = chi_0 M_Pl/M^2 = 9.83e29`: `|gamma-1| ~ 2 beta^2 = 1.9e60`.
  Cassini-dead by 65 orders.
- **Proca vector (A14, N7).** `rho_B = g^2 n_b^2/(2 m_B^2)`, so `q ~ n_b`: 21.4× at the cluster
  (116, over by 5.7×) and 1.3e9 at recombination. The static condensate has `p = +rho/3` and
  `rho ~ n_b^2 ~ a^-6` — it is not a dark sector at all.
- **Gauss-Bonnet (A15, N8).** The source is `xi G`, and `G` is not proportional to `rho_b`:
  `G(cluster) = (4 pi G rho)^2 = 1.07e-131 eV^4` while `G(recombination) = 24 H^4 = 3.23e-113`
  — **3.0e18× larger** where the cluster needs it smaller. To supply 20.46 rho_b at the cluster
  needs `xi = 7.4e121 eV^-2 = 4.4e176 M_Pl^-2`.
- **Non-minimal derivative coupling (A16, N9).** `(1/M^2) G^{uv} d_u chi d_v chi` rescales the
  kinetic term by `1 + 2G^{00}/M^2`; at the cluster `G^{00} = 6.5e-66 eV^2`, so the factor is
  1.3e-5 even for M = 1e-30 eV and O(1) only for M ~ H0. It never shifts the potential minimum by
  rho/M_Pl, so it gives no density-tracking share; it inherits A1/A5 unchanged.
- **Thin-shell gradient energy (N10).** The amplitude has a window: at the screening threshold
  (`dchi/M_Pl = 6 beta Phi_N`) a 0.1 Mpc shell gives `Sigma = 9.97e3 Msun/pc^2`, 4,800× the
  2.061 datum, so the matched `beta = 14.4` — **4.2e3× the Cassini bound 3.4e-3**, with the MW
  left to be screened by a further tuned hierarchy. And the profile is a delta shell,
  `Sigma(R) = M/(2 pi r_s sqrt(r_s^2-R^2))`, not a smooth profile.
- **The sigma^2 matter coupling and CJ1 (A17, N11).** A `(beta/2)(rho/M_Pl^2) sigma^2` coupling
  adds `m_r^2 = beta rho/M_Pl^2` at recombination; CJ1 (`c_s^2 <= 1e-6`, i.e.
  `m_r^2 <= 4e-6 mu^2`) allows `beta <= 9.8e7` while fixing the amplitude at the cluster needs
  `beta = 1.53e21` — over the line by **1.6e13×**.

---

## 3. The best charge action

The share curve determines the potential. With `V'(chi) = -beta rho/M_Pl` and `q = V/rho`,
`V = rho q` and

    chi(rho) = chi_0 - (M_Pl/beta) [ Int_1^x q dlnx' + q(x) - q(1) ] ,      x = rho/rho_b0 .

The curve that passes all three anchors is a **dilaton plus one localized bump**:

    q(rho) = 5.41 [ 1 + 2.782 exp( -( ln(rho / 21.441 rho_b0) / 1.20 )^2 ) ] .        (Q)

- `q(rho_b0) = 5.432`, `q(21.441 rho_b0) = 20.4606`, `q(1.3349e9 rho_b0) = 5.4100`
  (the Gaussian is zero to machine precision at recombination, so the CMB fixed point is exact;
  the 0.4 % offset at the mean is a re-fit of the already-FITTED 5.41, not a CMB cost).
- The bump is **realizable as a single-valued V(chi)**: `dV/drho = q(1 + dlnq/dlnrho) > 0`
  everywhere requires `dlnq/dlnrho > -1`, and the Gaussian's steepest point is -0.843
  (`cs_numbers.py` N4d). A narrower bump (width < 1.02) would fold the potential and is excluded.

**The full Lagrangian** (the deliverable):

    S = Int d^4x sqrt(-g) [ M_Pl^2 R / 2  -  (1/2) g^{uv} d_u chi d_v chi  -  V(chi) ]
        + S_m[ A^2(chi) g_{uv} ] ,        A(chi) = 1 + beta chi / M_Pl ,

    V(chi) = the exact inverse of  V(rho) = rho q(rho)  with q from (Q):
             an exponential  V = V_0 exp(-chi/M) ,  M = 5.41 M_Pl / beta ,
             plus one localized feature of amplitude 3.78x in V at chi_c = chi(21.44 rho_b0),
             of width |dchi|/M_Pl = 2.9 (beta = 3.4e-3) or 1.0e-4 (beta = 1e6).

with `V_0 = 5.41 rho_b0 = 9.790e-12 eV^4 = (3.14e-3 eV)^4` (the meV scale) and `beta` free. The
numbers (`cs_numbers.py` N4, N12):

| quantity | value |
|---|---|
| `V(chi_0)` | 9.790e-12 eV^4 (one fitted number for the whole cold sector) |
| the bump's amplitude in V | 81.09× over 21.44× in density (3.78× in q) |
| field excursion mean -> cluster | `8.70e-5 M_Pl` (beta = 1e6) |
| field excursion mean -> recombination | `2.1e-3 M_Pl` (21 e-folds; standard quintessence) |
| fitted constants | **5**: V_0 (=5.41), M (or beta), the bump's centre, width, amplitude |
| its lensing ESD | **exactly 0** (p = -rho) |
| its dynamical contribution | `-2V` (repulsive), not graded by G11a/G13a |

The ledger is the point: **five fitted constants replace the single 5.41 they are meant to
derive**, and the result still does not lens.

---

## 4. The profile, from the field equation

`cs_solve.py`. The median M3 cluster of the committed X2 catalogue (Mgas500 = 4.762e13 Msun,
R500 = 1.095 Mpc, `M_b(<3 Mpc) = 1.711e14 Msun`) gives the baryon profile `rho_b(r)` with the
record's own `gas_shape`. Inverting the minimum relation gives `V(chi)` on a log grid
(`max relative residual of V' = -beta rho/M_Pl: 6e-6`, check 2b), and the static Klein-Gordon
equation

    chi'' + (2/r) chi' = V'(chi) + beta rho_b(r)/M_Pl

is solved as the boundary-layer problem it is: the local minimum `chi_min(rho_b(r))` satisfies the
algebraic equation exactly, and the gradient correction is

    delta = (chi_min'' + 2 chi_min'/r) / m_eff^2 ,      m_eff^2 = beta^2 rho / (M_Pl^2 (q + rho q')) .

The numbers:

| quantity | value |
|---|---|
| `m_eff(r)` at 0.02 / 0.7 / 3 Mpc | 3.8e-26 / 9.4e-27 / 2.2e-27 eV |
| `m_eff R` at 0.02 / 0.7 / 3 Mpc | 120 / 1,026 / 1,026 |
| the correction `delta` | 3.7e20 eV = **1.8e-3 of the excursion** |
| `q(r)` from the profile at 0.02 / 0.7 / 3 Mpc | 5.41 / 5.41 / 13.95 |
| `q` from the local-minimum curve | the same to 1.1 % |
| `<V>` inside 3 Mpc | 2.71e-9 eV^4 |
| `<(1/3)(grad chi)^2>` | 1.67e-14 eV^4 = **6.2e-6 of V** |

So the field **tracks**: `m_eff R ~ 1e3` everywhere in the cluster, and the solution is the local
minimum to 0.18 % of its excursion. The gradient energy — the only part that lenses — is 1.6e5
times smaller than the potential energy that does not.

**The ESD this profile predicts** (the dust realization, `rho_chi = q rho_b`, excess over the
record's 5.41). The two committed harnesses carry **different baryon profiles**, and the same
`q(rho)` lands differently in each — an inconsistency of the record's own inputs that this lane
reports rather than hides:

| profile | where `rho_b = 21.441 rho_b0` | the excess |
|---|---|---|
| G13a's gas profile (median M3, cut at 3 Mpc) | **3.0 Mpc** (the cut) | outside the graded 1.42–3 Mpc band's weight |
| G11a's rule-6 charge profile (compact to `r_ta ~ 0.58 Mpc`) | **0.4–0.6 Mpc** | **inside the 0.5–1.1 band** |

For the G13a cluster profile the excess is a shell at 2.5–3 Mpc: 9.3e9 Msun inside 1 Mpc
(9.3e-5 of the total), `DeltaSigma(0.762) = -3.28 Msun/pc^2` (negative, a shell). For the B21
lens profiles the same `q(rho)` gives a shell at 0.4–0.6 Mpc with a **positive** ESD at
0.762 Mpc — 1.415 Msun/pc^2, **69 % of the 2.061 datum** (`cs_gates.py` B1). The two are not
contradictory; they are the same density-tracking rule applied to two different profile shapes,
and they show that a *local*-density rule cannot target a *cumulative* aperture anchor
consistently.

## 5. The gates

`cs_gates.py`. The committed KRR1/ISO1 harness (G11a) and the committed S1/anchor machinery
(G13a) are built read-only exactly as G11A_FIRST / MASTER_CHARGE build them; both G11a baselines
reproduce their committed chi^2 to 0 and 3e-14, and the S1 baseline reproduces CLUSTER_AUDIT's
ratios to 1e-16. Two candidates are graded:

- **(A) the best action** (potential-dominated): lensing ESD exactly 0. The gates must come back
  bit-identical.
- **(B) the dust realization** of the same q(rho): lenses in full, ESD derived from §4.

### 5.1 G11a — B1 (FBR1) and B2 (ISO1), both footings

| baseline | footing | chi^2 | G100 | G200 | G300 | G1M 0.5–1.1 | G3M 1.3–2.7 |
|---|---|---|---|---|---|---|---|
| B1_FBR1 | canonical | 319.0077 | -0.004 | -0.007 | +0.045 | **+0.142 (+6.16s)** | **-0.316 (-8.59s)** |
| B1_FBR1 | alt | 316.8996 | -0.007 | -0.008 | +0.044 | +0.139 (+6.04s) | -0.317 (-8.64s) |
| B2_ISO1 | canonical | 199.1118 | +0.000 | +0.008 | +0.045 | +0.185 (+7.47s) | +0.273 (+6.38s) |
| B2_ISO1 | alt | 195.8267 | -0.003 | +0.008 | +0.045 | +0.181 (+7.36s) | +0.272 (+6.37s) |

**Candidate A moves every group by < 1e-12 sigma** (checks C-*): the potential-dominated action
is bit-identical to the baseline. The formal PRX1 line is not met either way.

**Candidate B (the dust realization)** — the derived excess ESD is `+0.44 / +1.15 / +1.42 /
+1.30 Msun/pc^2` at 0.762 Mpc in the four stacked bins (B1 canonical), and the gates move:

| baseline | footing | chi^2 | G100 | G200 | G300 | G1M 0.5–1.1 | G3M 1.3–2.7 | pass? |
|---|---|---|---|---|---|---|---|---|
| B1_FBR1 | canonical | 319.0 → **278.9** | +1.35 → +1.38 | +1.11 → +1.32 | +1.98 → +2.45 | **+6.16 → -0.28** | -8.59 → **-10.24** | **no** (p 2.7e-34) |
| B1_FBR1 | alt | 316.9 → 276.3 | -0.11 → -0.08 | +0.35 → +0.56 | +1.67 → +2.14 | **+6.04 → -0.34** | -8.64 → -10.25 | **no** |
| B2_ISO1 | canonical | 199.1 → **101.1** | +1.33 → +1.37 | +1.10 → +1.31 | +2.03 → **+2.53** | **+7.47 → +1.29** | **+6.38 → +0.86** | **no** |
| B2_ISO1 | alt | 195.8 → 98.0 | -0.12 → -0.09 | +0.34 → +0.54 | +1.71 → +2.21 | **+7.36 → +1.22** | +6.37 → +0.93 | **no** |

This is the closest G11a's 0.5–1.1 band has come in the record: **+6.16 σ → -0.28 σ on the
deciding baseline** (MASTER_CHARGE's best was +4.48 σ). The band **closes on both baselines**
(check D0). On B2 the 1.3–2.7 band also closes (+6.38 → +0.86). **But the row still FAILS**
(check D1, the grader's own flag): on B1 the 1.3–2.7 band goes to **-10.24 σ** and `chi^2` stays
at 279/48; on B2 the third inner group goes to **+2.53 σ** and `chi^2` is 101/48. The charge that
closes 0.5–1.1 lands on 1.3–2.7 as well, where the record's model is already over the line —
CLUSTER_AUDIT's point-ceiling tension, now demonstrated with a derived ESD.

### 5.2 G13a — OUTER and MID, both calibrations

The committed S1/anchor ratios (OUTER 1.195287 / 1.207119, MID 0.765661 / 0.772193) are
reproduced exactly (to 2.2e-16). With the dust realization's excess added the ratios move by
**3.6e-5 / 5.1e-5** (OUTER) and **< 1e-15** (MID) — the excess is at 2.5–3 Mpc for the cluster gas
profiles, outside the graded bands' weight:

| calibration | band | Z (record's model) | Z (with the action) |
|---|---|---|---|
| X-COP/ZN4 | OUTER | **+4.4081 / +4.0737** | +4.4078 / +4.0733 |
| X-COP/ZN4 | MID | **+2.1705 / +2.5364** | +2.1705 / +2.5364 |
| X-COP/KLC1 | OUTER | +3.6632 / +3.3788 | +3.6629 / +3.3785 |
| raw f*0.0615 (APEC PRIMARY) | OUTER | **+1.7325 / +1.5341** | +1.7321 / +1.5335 |
| raw f*0.0615 (APEC PRIMARY) | MID | +0.4237 / +0.8659 | +0.4237 / +0.8659 |
| raw f*0.034 (APEC PRIMARY) | OUTER | **+2.0693 / +1.8520** | +2.0689 / +1.8515 |

The raw f*0.0615 OUTER cells are **under** the line at the record's 5.41 with no charge action at
all (check F1) — a **calibration** result, not a charge result, and RAW13b's own word is
NOT EVALUABLE / FRAGILE. The raw f*0.034 cell is at/over on h0672 (F2, +2.069). The X-COP/ZN4
cells stay over (F3). **G13a stays FAILS under both calibrations, and the action moves it by
< 1e-4** (F4).

### 5.3 The CMB theta*/r_s

The action's own `q(rec) = 5.4100` against the record's `5.4070`: `dq = +0.0030`, i.e.
**0.97 sigma_theta** — inside the line, and it is the record's own FITTED value (check G1). The
bump is off at recombination to machine precision, so this is the whole cost. A monotone tracker
at 4.9e4 would be 4.1e3 sigma (N3).

### 5.4 The fifth force

`beta = 1e6` with `dchi/M_Pl = 8.7e-5` against `6 beta Phi_N = 60` at the cluster: **screened**
by 6 orders. The unscreened Cassini bound `beta <= 3.4e-3` (`|gamma-1| = 2beta^2/(1+2beta^2) <=
2.3e-5`, A18) is met by screening, not by smallness. The MW's own thin shell is satisfied a
fortiori (its density is higher). **The fifth force is not the obstruction** — as MASTER_CHARGE
and VORTEX also found.

### 5.5 G7 and the 5.41 share

G7 (no dark-matter particle): every candidate is a **field**. The bumped dilaton's quantum is an
ultralight mode (`m_eff ~ H0` at the mean; `9.4e-27 eV` at 0.7 Mpc), not a particle: G7 passes by
the word and the action adds no particle. The 5.41 share is untouched and remains **FITTED**:
the potential's value at the mean is `5.41 rho_b0 = 9.79e-12 eV^4`, and the action's own bump
re-fits it by 0.4 % at the mean.

---

## 6. The symbolic search

`cs_search.py`. PySR (local, deterministic seed 11, 48 iterations, 16 populations) proposes closed
forms for `q(x)`, `x = rho/rho_b0`, against the three anchors. The Pareto front's best fits are
low-complexity polynomials: `q = 5.4100003 - ((1.4505 x - 13.236) x)` (complexity 9) fits all
three anchors to 1e-12 — and it is **not realizable**: `q -> -infinity` as `x -> infinity`, so
`dlnq/dlnx` runs far below -1 and no single-valued `V(chi)` exists. **0 of the 7 PySR proposals
both meet the anchors and are realizable**, so the fewest-constant qualifying proposal is not
found at this complexity (`cs_search.py` S1/S2). The deterministic enumeration of the grammar
gives the same table as §2.4, with the bump the only member that meets the cluster and CMB
anchors (`S3–S5`).

The search's reading is not "PySR failed"; it is that **the required curve is a spike in
ln-density (3.78× up over 1.35 decades, then flat to 0.1 % over 7.8 decades), and every
low-complexity closed form that fits it is either unrealizable or violates the CMB.** The bump
(Q) is the minimal realizable form, and it needs five constants.

---

## 7. The no-go

Over the stated grammar — a second scalar `chi` with a potential `V(chi)` and a conformal
coupling to the trace of T (chameleon / symmetron / dilaton), a vector `B_mu` with a mass and a
coupling, a Gauss-Bonnet coupling, a non-minimal derivative coupling, and the fifth-force
screen — with the cluster ESD derived from the field profile:

1. **The fifth force does not lens** (A1). A conformal scalar's effect on G11a/G13a through the
   fifth force is zero at first order (`Phi+Psi` is conformally invariant). The entire screening
   route is closed structurally, whatever the potential.
2. **Potential energy does not lens** (A2–A5). A field at its minimum has `rho+p = 0`; its
   dynamical effect is `-2V`, i.e. repulsive. So the one action that reproduces the 20.46 anchor
   contributes **exactly zero** to both gates: G11a and G13a return bit-identical baselines.
3. **The chameleon has the wrong sign** (A8–A9): `q ~ rho^(-1/(n+1))`, so it *lowers* the
   cluster share to 1.2–2.5. Its CMB share is 1e-4 to 3e-2, i.e. no cold sector at recombination.
4. **The CMB is a fixed point, not a ceiling** (§2.4): the share at z = 1100 must be 5.4070 to
   0.1 %. Every monotone family misses it by 4e3 sigma_theta or more (1e4 to 1e12 in q); only
   the dilaton passes, and its share is constant.
5. **The required bump is a designer potential** (§3): a localized feature at
   `rho = 8.7e-11 eV^4`, five fitted constants — more fitted numbers than the one it is meant to
   derive. It is the only realizable member of the grammar that meets the cluster and CMB
   anchors.
6. **The dust realization closes the band and loses the row** (§5.1). It is CMB-clean (the bump
   is off at recombination), and its derived ESD takes G11a's 0.5–1.1 band from +6.16 σ to
   -0.28 σ on the deciding baseline — the closest in the record. But the same positive ESD lands
   on 1.3–2.7 Mpc, where the record's model is already over: **G3M goes to -10.24 σ** (B1) and
   `chi^2` stays at 279/48; on B2 the third inner group goes to +2.53 σ. **G11a stays FAILS on
   both baselines.**
7. **G13a does not move** (§5.2): the excess sits at 2.5–3 Mpc for the cluster gas profiles, so
   the S1/anchor ratio moves by 5.1e-5. The X-COP cells stay over (+4.41 / +4.07, MID +2.17 /
   +2.54) and the raw f*0.0615 cells stay under (+1.73 / +1.53) — the latter a **calibration**
   result, not a charge result, and RAW13b's own word is NOT EVALUABLE / FRAGILE.
8. **The vector, the Gauss-Bonnet and the sigma^2 coupling are quantitatively dead** (§2.5):
   `q ~ n_b` (1.3e9 at recombination), `G_rec/G_cl = 3.0e18` with `xi = 4.4e176 M_Pl^-2`, and
   1.6e13× over CJ1.
9. **The thin shell has an amplitude window but no profile**: `beta = 14.4` = 4.2e3× Cassini, and
   a delta-shell lensing profile.

**Therefore the lane is a no-go, and the charge stays free.** What the lane found that is new,
and worth carrying: (i) the pressure theorem, which says a field at a potential minimum is
invisible to a lensing ESD; (ii) the CMB fixed point, which is two-sided and kills every monotone
tracker; (iii) the fact that the *dust* realization of the best action does close G11a's 0.5–1.1
band — so the remaining obstruction to G11a is not the charge amplitude at 0.76 Mpc but the
record's independent 1.3–2.7 excess (CLUSTER_AUDIT §8: -7.28 σ, chi^2 214.6/48 with no charge at
all).

---

## 8. The first kill

> **A field at its potential minimum has `p = -rho`, so `rho + p = 0`, and the lensing
> convergence is `kappa = 4 pi G Int (rho+p) dl`. The best charge action — the only member of the
> grammar that reproduces all three of the record's share anchors — therefore contributes
> **exactly zero** to G11a and G13a. Not small: zero. No choice of V(chi), beta, or the bump's
> parameters moves either gate by even 1e-12 sigma.**

The second kill is the corollary. To lens, the field must be dust; the dust realization then
supplies 69 % of the 0.762 Mpc datum, closes the 0.5–1.1 band, **and** lands on 1.3–2.7 Mpc where
the record's model is already -8.6 σ — G3M goes to -10.24 σ and `chi^2` stays at 279/48. The
charge that G11a's own 0.5–1.1 band wants is the charge that G11a's 1.3–2.7 band forbids. That is
not a statement about the field: it is CLUSTER_AUDIT's point-ceiling tension, reproduced with a
derived ESD.

## 9. What is proven, what is assumed, what is not done

**Proven exactly (sympy, asserted; `cs_action.py`, exit 0, 25 checks; mutant exit 1):** the
conformal invariance of `Phi+Psi`; the scalar stress tensor's four weights (`rho`, `p`, `rho+3p`,
`rho+p`); the minimum sign and `dq/drho`; the inverse-power `q ~ rho^(-1/(n+1))` and its exact
log-derivative; the dilaton's constant share; the rising family's `rho^(1/(p-1))`; the CJ1 bound
`m_r^2 <= 4e-6 mu^2`; the sigma^2 curvature; the thin-shell excursion and the Cassini bound.

**Verified numerically (independent paths):** `cs_numbers.py` — the three anchors, the CMB
ledger, the bump's realizability (min `dlnq/dlnrho` = -0.843), the Proca/GB/NMDC/symmetron
numbers, CJ1 (1.6e13×), the thin-shell amplitude (4,800× the datum, `beta = 14.4`), the parameter
ledger. `cs_solve.py` — the inverted `V(chi)` (residual 6e-6), `m_eff R = 1e3`, the correction
1.8e-3 of the excursion, `q(r)` matching the minimum curve to 1.1 %, the ESD. `cs_gates.py` — both G11a baselines to 0 and 3e-14, the S1 baseline to 2.2e-16, candidate A
moving nothing (< 1e-12), candidate B closing the 0.5–1.1 band on both baselines (D0) while the
row still fails (D1) and G3M gets worse (D2); 20 / 20 checks, wall 134-210 s (machine load).

**Assumed, and flagged:**

1. **The share curve (Q)** is fitted to the three anchors with a Gaussian bump; its width (1.20)
   is the smallest that keeps `V(chi)` single-valued. The 0.4 % offset at the mean is a re-fit of
   the FITTED 5.41.
2. **`beta = 1e6`** is chosen so the field tracks the cluster (`m_eff R ~ 1e3`); it requires
   screening, which the thin-shell condition delivers (`dchi/M_Pl = 8.7e-5` vs 60).
3. **The dust realization** is the record's own A2 completion (`theta' = mu`,
   `V = (1/2) mu^2 sigma^2`, `p = 0`) with a modulated amplitude; the modulation is the designer
   feature, and it is CJ1-safe because it is off at recombination.
4. **The CMB estimator** is CLUSTER_AUDIT's matter-era scaling (`r_s ~ 1/sqrt(rho_m)`), not a
   Boltzmann run; it reproduces the audit's 1889 sigma.
5. **The baryon profiles** are the record's own: the `gas_shape` at f* = 0.034 cut at 3 Mpc for
   G13a, and the rule-6 charge layout (compact to `r_ta`) for G11a. The bump's position follows
   the profile: 2.5–3 Mpc for the cluster gas (sensitive to the cut, which the record's outer
   profile sets) and 0.4–0.6 Mpc for the compact B21 lenses. This input difference is the record's
   own and is reported, not smoothed over.
6. **The lensing weight** `(rho+p)` is the standard static-source convergence; the potential
   energy's zero contribution is exact in that limit.

**Not done, and named:** no Boltzmann run; no full relativistic screening solution across the
object's surface (the boundary-layer correction is computed, not integrated); no gauged-string or
vector completion beyond the Proca estimate; no Lean formalisation; no attempt to build the
cumulative-quantity coupling that §7 says would be the only way out.

---

## 10. Reproduction

```
cd deepseek_push/AGENTS_2026_12_10/CHARGE_SYM
python3 cs_action.py            # sympy: the conformal/lensing/pressure/chameleon algebra   exit 0
MUTATE=1 python3 cs_action.py   # five false claims fail                                     exit 1
python3 cs_numbers.py           # the three anchors, the CMB ledger, the six families        exit 0
MUTATE=1 python3 cs_numbers.py  # four false claims fail                                    exit 1
python3 cs_solve.py             # V(chi) inverted, the profile, the ESD                     exit 0  (~12 s)
MUTATE=1 python3 cs_solve.py    # a kicked profile fails                                    exit 1
python3 cs_search.py            # PySR proposals + the grammar enumeration                  exit 0  (~70 s)
MUTATE=1 python3 cs_search.py   # two false claims fail                                     exit 1
python3 cs_gates.py             # the committed G11a + G13a machinery, both calibrations    exit 0  (~2-3.5 min)
MUTATE=1 python3 cs_gates.py    # two false claims fail                                     exit 1
```

Inputs read (read-only, cited inline): `rebuild_2026_10_22/F1_cluster_cores/f1_cluster_cores.py`
and `X2_cluster_outskirts/x2_cluster_outskirts.py`; `closure_2026_12_03/ISO1_g11a_isolation_selection/`;
`closure_2026_11_19/SLS1_second_law_lensing_search/sls1_nb.npz`;
`closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/`;
`rebuild_2026_10_22/ZN4_cluster_resolution/zn4_results.json`;
`closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/klc1.json`;
`closure_2026_12_09/RAW13b_g13a_slope_and_emissivity/cache_grade/APEC_PRIMARY_{0.034,0.0615}.json`;
and MASTER_CHARGE's `mc_g11a.py` / `mc_g13a.py`. No network.

kappa = 1/2 FITTED. 5.41 FITTED. Footings never pooled. **Adopts nothing. Changes no gate word.
The lane is a no-go; the charge stays free.**
