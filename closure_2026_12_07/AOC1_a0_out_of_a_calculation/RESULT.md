**AOC1: NONE. T1 DECOY / T2 TUNED / T3 DUPLICATE / T4 DUPLICATE / T5 NO EQUATION / T6 TUNED / T7 EXCLUDED / T8 EXCLUDED.**

# AOC1 RESULT: one-ingredient changes that would make a0 come out of a calculation

Order on record: RECORD_CHECK.md (aa1a17bc54); FROZEN_CRITERIA.md alone (8d0191213b), committed before any candidate
number; this commit holds the script, its outputs, PRIOR_ART.md and this file.

The lane is not blind: hand expectations are stated in the criteria. Every hand expectation held, with one correction
to the brief (C below).

Script `aoc1_candidates.py` produces `aoc1_candidates.out` / `.json` and exits 0, with KA0-KA5 all passing; the run
takes about 4 s. The `--mutate` twin halves W's normalisation and produces `aoc1_candidates_MUTATE.out` / `.json`. It
exits 1, as it should:
- KA1 and KA2 fail, with mu = (2u - 1)/(2u + 1) in place of u/(1 + u);
- KA5 also fails on the beta < 0 members, because route 2 there is the record's closed form.

No data were fetched. Three public abstract pages were read for PRIOR_ART.md. No Lean file was written, because no
in-band output needs an identity certified.

## Table

kappa_can = sqrt(8 pi/3)/h and kappa_alt = sqrt(8 pi Omega_Lambda/3)/h, where h = c H_Lambda / a0. The band is
[0.227, 0.607] on each footing. The two footings are never pooled.

| cand. | ingredient (one line) | equation | defaults | kappa canonical / alt | word | why |
|---|---|---|---|---|---|---|
| T1 | the law's function takes Y = A^2 - beta1 K_mn K^mn - beta2 K^2; no separate Lambda | 3H^2 + 2a0^2 [J(y) - 2yJ'(y)] = 8 pi G rho, y = -beta H^2/a0^2 (sympy, KA3); de Sitter root: Psi(s) = 3 h^2/2, s = sqrt(abs(beta)) h | frozen menu of 12 (beta1, beta2), beta in {+-1, +-3, +-6, +-9, 0}; continuations A-E for beta > 0, none needed for beta < 0 | 5 members have roots: beta = +-9 (A, A'): 7.121 / 5.894; beta = +-6 (A, A'): 10.68 / 8.843; beta = +1 (C): 5.042 / 4.173; all other members have no root | **DECOY** | all roots lie outside the band. Every root also FAILS H2 (s0 = 0.69 to 1.47, limit 0.01). Members A and C flip the sign of the A-term (J'(y0) < 0). C is not an attractor and is undefined at early times. |
| T2 | a0 and b follow a dark-energy field: a0(phi) = kappa sqrt(G V(phi)) | the phi equation on FRW has no source from the law's sector (sympy: d/dphi of the term at A -> 0 is 0); the structure source is <= 1.3e-5 (canonical) / 1.0e-5 (alt) of the potential term | canonical minimally coupled phi | - | **TUNED** | kappa stays a coupling constant of the action; 1/2 is needed. Same shape as k04's Z/beta^2. |
| T3 | a0 a global variable, Lambda = N a0^2 | N = <2j - u j'>, kappa_can = sqrt(8 pi/N) | k02's peculiar field plus all of Omega_m in point-mass cells (over-estimate) | N <= 1.34e-3 / 1.03e-3: kappa_can >= 137 / 156; kappa_alt >= 113 / 129 | **DUPLICATE** (`kappa_closure/k02`) | needs N = 32 pi = 100.5; short by 5e4 to 1e5. Tends to 0 in the de Sitter future (k02 G3). |
| T4 | dark energy = the average of the law's sector over structure | rho_DE = (a0^2 / 4 pi G) X | same averages, X = max(<j>, <uj' - j>, <uj'>) | X <= 1.40e-2 / 1.15e-2: kappa_can >= 30.0 / 33.1; kappa_alt >= 24.8 / 27.4 | **DUPLICATE** (k02 G2) | needs X = 16 pi = 50.3 |
| T5 | Lambda stationary for the Euclidean on-shell action, sector on the static S^4 foliation | h^2 + 4 G2(h) - h G2'(h) = 0 | sign from S_E = -S_L | no root: D > 0 on [1e-3, 1e4], with min 8.3e-6 at the h -> 0 edge | **NO EQUATION** | information only: the opposite sign gives h = 0.9157, kappa 3.161 / 2.616 (a DECOY). The static clock is not a regular solution (KDL1 C3) in either case. |
| T6 | stiffness scale b = Lambda/(8 pi G), Lambda varied globally | 2 c6 (K b L*^2/c^2) <q^6> = 1 | the q^6 branch, L* = 25 pc | K b L*^2/c^2 = 3.2e-17 / 4.7e-17, so <q^6> would have to be 5.6e15 / 3.8e15, while the branch allows <= 1/64 | **TUNED** | no solution at the record's b. Moving b, Lambda would be set by the fitted L* and the unknown <Pi^6>. |
| T7 | a0 a local field sigma, Lambda-term N sigma^2, N = 32 pi | sigma [2j(u) - u j'(u) - N] = 0 | no kinetic term | background: sigma = 0, so a0 = Lambda = 0. In structure u* = 108.94, which makes g = 1.0092 g_N everywhere | **EXCLUDED** | breaks the static law |
| T8 | Lambda = one-loop vacuum of the clock fluctuations | - | - | - | **EXCLUDED** | keeps Planck's constant |

Measured values for distances: CFG493 0.417 +- 0.095; MNRAS R1 0.450 +- 0.073; KDR4 0.580 canonical / 0.4825 alt. No
output lands in the band, so no distances are tabulated. The nearest definite output is T1 member C at 5.042
canonical / 4.173 alt, about 10 times 0.500.

## The structural finding on T1 (LEMMA, in the .out)

At fixed h the de Sitter condition is Psi(s) = 3 h^2/2, where:
- Psi(s) = s phi'(s) - phi(s);
- s = sqrt(abs(beta)) H/a0.

An in-band kappa therefore needs Psi in [34.1, 243.9].

The quasi-static check H2 needs today's shift of the law's argument to stay small: s0 = s / sqrt(Omega_Lambda) <= 0.01,
that is, s <= 0.0083. On (0, 0.0083], Psi never exceeds 3.5e-5 on any continuation.

So, in this family, an in-band kappa and an unshifted galaxy law cannot hold together, whatever beta and continuation
are chosen. The de Sitter root needs beta H^2 to be of order a0^2 or more. That same term then sits inside the law's
argument in every galaxy, if the khronon's slices carry the Hubble expansion there (the frozen default).

The beta each continuation would need for kappa_can = 1/2 is a TUNED value:
- A, A' and E: abs(beta) = 1.008e43 (s = 1.84e22).
- C: beta = 0.02877 (s = 0.982). This corrects the brief's 3/(32 pi) = 0.0298, which assumed s = 1 exactly.
- B and D: none.

## Attack on the nearest candidate

- Second route: the T1 roots were computed two ways. Route 1 is the minisuperspace constraint in H with numerical
  derivatives of J. Route 2 is analytic Psi(s), or for beta < 0 the record's closed form ln(1 + t) - t/(1 + t). The
  two agree to 1e-6 relative (KA5).
- Was the default fixed after the number? No. The menu was frozen in 8d0191213b before any root was computed.
- Which choice is arbitrary? The continuation to y < 0 has no unique answer. The only member that needs none (beta < 0)
  gives 7.12 and 10.68.
- The minisuperspace derivation was checked against the known answer: J = -Lambda/(2a0^2) returns 3H^2 - Lambda =
  8 pi G rho (KA3).

## Departures and script faults (fixed before grading; no candidate word moved)

- **D1 (KA4).** The first run coded "to 1e-3" as an absolute tolerance, and KA4 failed at h = 5.79008 against
  5.78881. The relative difference is 2.2e-4, from the record's own constants. The criteria give no tolerance type; KA4
  is now graded as relative.
- **D2 (tuned beta).** The first run found eight spurious roots for continuation A at abs(beta) from 1e32 to 1e46.
  These came from numerical derivatives at y of about 1e34, and the grid missed C's root next to its pole. Replaced by
  analytic Psi, with s capped at 1e30 (40-digit cancellation above that). This is an information line only.
- **D3.** The mutate run crashed on the mutated j's pole at u = -1/2 before writing its outputs. The calls are now
  guarded, and the twin writes its outputs and exits 1.
- **D4.** The lemma line now prints the maximum of Psi on (0, s_max], not Psi(s_max), because Psi_E is not monotone
  there.

## What this lane does not show

- It does not show that no ingredient exists. It covers eight one-ingredient changes, and T1 only on a frozen menu of
  natural coefficients and five continuations.
- H2 used the frozen default: the khronon's slices carry K_mn = H h_mn through bound structures. If the foliation
  decoupled from the Hubble flow inside bound systems (K_mn = 0), H2 would need a solved embedding; that case was not
  graded. Even then, no natural T1 member lands in the band (lowest kappa 5.04).
- T3 and T4 are bounds from a deliberately generous structure model, not a measurement of the cosmic average.
- T6 is graded only on the stiffness's q^6 branch, with an order-of-magnitude coefficient. <Pi^6> was not computed.
- T5 rests on the static-patch foliation, which is not a khronon solution for a0 > 0 (KDL1 C3).
- Prior art for T1 exists in outline (Zlosnik-Ferreira-Starkman 2007; Zhao 2007). The lemma's novelty was not checked.
- Nothing here says the data favour the framework, and nothing changes any gate word.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
