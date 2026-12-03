# JSS1 RESULT: one-ingredient extensions of form B's action for the joint, at P9

**Word: no member clears the screen. 10 of 10 members FAIL: 9 at N1 and 1 at N2. The word is the same on both
footings. Both calibration rows read as JCL1 records.**

- Criteria: `FROZEN_CRITERIA.md`, committed alone before any member was written.
- Members and derivations: `MEMBERS.md`. Checks: `jss1_screen.py`, output `jss1_screen.out` (cited below as `out:N`),
  wrong twin `jss1_screen_MUTATE.out` (5 of 5 planted errors bite).
- kappa = 1/2 and 5.41 FITTED. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.
- Rule 6 and P9 (mu_K = 1e9 per Mpc) stay ADOPTED. Cold dark energy is a gravitating field component, never a particle.
- Adopts nothing. Commits nothing. Not theory closed.
- Paths: `JCL1` = `closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md`; `FLH1`, `AEK1`,
  `CKC1`, `OUT1` = `closure_2026_11_28/<lane>/RESULT.md`; `CSD1` = `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/RESULT.md`;
  `G0B` = `closure_2026_12_03/FBR1_form_b_rows_at_p9/G0B_AT_P9.md`; `D2` = `closure_2026_12_03/FBR1_form_b_rows_at_p9/DEPARTURES.md`.

## 1. The screen, calibration rows first

| member | ingredient | equations (full sets in MEMBERS.md) | word (canonical / alt) | where it stopped and why |
|---|---|---|---|---|
| **C0** form B (calibration) | none | L_B (MEMBERS.md section 0). E_tau: nabla.J = 0 with N = n_K + Pi_ph | **FAILS AT N1 / FAILS AT N1** (as JCL1) | The law's source is the clock's conserved charge (`out:1`; JCL1:73). The flow delivers D_3 0.0095-0.0681 / 0.0086-0.0616 of it (CSD1:29-37), under the 0.10 line (CSD1:8). Independent of mu_K (G0B:12) |
| **C1** AEK1's C_u+ (calibration) | aether kinetic terms on the law's frame | C_u - (1/4K)[c1 ... - c4 a.a] (AEK1 FROZEN_CRITERIA.md:12). u: dP/dt = (c123 c^2 / 8 pi G) grad div v | **FAILS AT N1 / FAILS AT N1** (as JCL1) | The source exists from FRW (AEK1:26-27), but the frame's centre folds before its front reaches R_k in 12 of 12 cells (JCL1:30, 50-51; AEK1:34-36). The fold does not depend on mu_K (G0B:17). Past the stop, post hoc, N2 also fails: negative inertia in the keep-out key (JCL1:30, 61-62) |
| **I1a** mimetic multiplier | constraint | + sqrt(-g) lambda (Q^2 - 1). E_lambda: Q = 1. E_tau: nabla.[(2 lambda Q + n_K + Pi) u] = 0 | **FAILS AT N1 / FAILS AT N1** | Q = 1 makes A_m = -h_m^n d_n ln Q vanish identically (`out:3`, residual 2.7e-16). Then E_P gives P = 0, and the law has no source anywhere. lambda becomes a pressureless cold density, so the cold part has not gone |
| **I1b** counted-once multiplier | constraint | + sqrt(-g) lambda nabla_m J^m. E_lambda = form B's E_tau. lambda: nabla_m[(dJ^n / d(d_m tau)) d_n lambda] = 0, a wave at the dust's c_s | **FAILS AT N1 / FAILS AT N1** | Every new term is linear in lambda and vanishes for lambda = const (`out:9`). From FRW lambda stays constant (uniqueness assumed from the symbol), so the solutions are form B's and the delivery is 1-7 % (CSD1:16-18). Repeating conservation brings no charge in |
| **I2a** law on a second clock with no charge | second clock | P.A[sigma] in place of P.A[tau]. E_sigma: nabla.(Pi u_sigma) = 0. E_tau: nabla.(n_K u_tau) = 0 | **FAILS AT N1 / FAILS AT N1** | sigma's conserved charge is the phantom itself (`out:10`). It is zero on FRW and advected, so it stays zero, and the law never switches on. This is FLH1's L4 wall on a scalar clock (FLH1:61-67). A primordial charge would be a second carrier (JCL1:39) |
| **I2b** law on a second clock with its own cold share | second clock | I2a + 2 mu_sigma^2 (Q_sigma - 1)^2 / 4K, X_tau + X_sigma = 5.41. E_sigma: nabla.[(n_sigma + Pi) u_sigma] = 0 | **FAILS AT N1 / FAILS AT N1** | This is form B's H1 moved to sigma (`out:11`). sigma's cold flow delivers at most D_3 X_sigma / 5.41 <= 0.069 / 0.062 (CSD1:40). It is also a second carrier, H11 (JCL1:39) |
| **I2c** exchange from the falling clock to the standing clock | second clock | I2b - sqrt(-g) V(tau - sigma). E_tau: nabla.(n_K u_tau) = -V'. E_sigma: nabla.[(n_sigma + Pi) u_sigma] = +V' | **FAILS AT N1 / FAILS AT N1** | The total charge is conserved and the exchange is local (`out:12`). sigma stands inside galaxies, so the only import into R_3 is the cold flow. Conversion relabels charge without adding to it: at most 1-7 % (S-seed), 2-12 % (S-cos) (CSD1:16-18) |
| **I3a** charge-conserving junction brane at Sigma_3 | junction | S_Sigma = Int sqrt(-h)[-sigma_0 + chi (n.J_K outside - n.J_ph inside)]. Israel [K_ab - h_ab K] = -8 pi G S_ab. n.J continuous | **FAILS AT N1 / FAILS AT N1** | Counted once, the charge inside Sigma_3 is the flux that crossed it: the flow's D_3 <= 0.069 / 0.062 (CSD1:40). R_3 is not a functional of a single-valued clock (CKC1:15), so it enters as a rule |
| **I3b** charge-creating junction | junction | S_Sigma = Int sqrt(-h)[-sigma_0 + s tau]. E_tau: nabla.J = s delta_Sigma | **FAILS AT N1 / FAILS AT N1** (stated estimate) | The created charge goes as s R_3^2 t and the demand as sqrt(M_b a0) R_3, so their ratio goes as M_b^(-1/6) to M_b^(-1/4). Over log M_b 8-11.5 the best single s leaves +-0.29 to +-0.44 dex against CSD1's 0.10 (`out:19-20`). It is also door H2, closed (JCL1:31) |
| **I4a** Poisson-kernel source, law taken off the clock (QUMOND-type) | non-local kernel | Phi_N = -G Int (rho_b + rho_K) / \|x - x'\|; Laplacian Phi = div[nu(\|grad Phi_N\| / a0) grad Phi_N]. E_tau: nabla.(n_K u) = 0 | **FAILS AT N2 / FAILS AT N2** (N1 met) | N1 is met: the law is sourced by matter through the kernel, not by a charge (`out:13`). N2 fails: k_J = mu_K (`out:2`), so the cold part is pressureless above 1,296 AU at P9 (`out:14`; D2:21-28). Nothing converts or excludes it: SPARC-shape s_k 0.780-1.704 / 0.708-1.539 against 0.345 / 0.215 in 12 of 12 cells (FLH1:81), and 0.66-1.11 post hoc in a free law (FLH1:82). A pressure keep-out would need mu 7.67-8.55 / 7.77-8.65 dex below P9 (`out:15-16`) |
| **I4b** retarded conversion kernel, charge conserved | non-local kernel | d_t rho_K + div(rho_K v) = -Gamma; d_t Pi = Int G_ret Gamma, Int G_ret = 1 (effective equations; no local action) | **FAILS AT N1 / FAILS AT N1** | The phantom inside R_3 is at most the cold charge that arrived: D_3 <= 0.069 / 0.062 (CSD1:40) |
| **I4c** retarded kernel with a constant gain | non-local kernel | as I4b with Int G_ret = g_c > 1, constant | **FAILS AT N1 / FAILS AT N1** | The gain needed is 1 / D_3: 14.7-105.3 / 16.2-116.3, a spread of 0.86 dex. The best g_c (39.3 / 43.4) leaves +-0.43 dex against 0.10 (`out:17-18`). It is also door H2 (JCL1:31) |

**Calibration.** The frozen rule asks for two things. Form B's own action must FAIL at N1 or N2: it FAILS AT N1, as JCL1
result 1 records. AEK1's member must FAIL where JCL1 records: it FAILS AT N1 on the fold (JCL1:30, 50-51), and past the
stop it would also fail the keep-out (JCL1:61-62). Both rows read as required, so the members' words are used.

**Steps not reached.** No member reached N3 (the switch price), N4 (energy flux) or the structural gates G1, G3, G4,
G5, G6 and G9. They are not graded here. Nothing is called a pass by default.

## 2. What the screen adds to JCL1 (derivations, not results about data)

1. **The LOCK identity at P9.** For the dust's own clock, A_m = -h_m^n d_n ln(1 + K n_K / mu_K^2) exactly (`out:3, 5`).
   - On one clock, "law on, cold part absent" is impossible at any stiffness. The law is on exactly where the cold
     density has a gradient.
   - At small mu the density needed is negligible. At P9 a standing clock's hydrostatic cold density is (mu r)^2 ln 2
     times the law's own density: 6.9e11 at 1 kpc, 6.9e13 at 10 kpc, 6.9e15 at 100 kpc (`out:6-8`). That is a scale,
     not a solution, because the configuration is Jeans-unstable (D2).
   - This is JCL1's result 2 ("one length", JCL1:75) written as an identity, and the reason G0B finds the galaxy side
     failing at P9 (G0B:13).
2. **Conversion does not help N1.** A Lagrange multiplier (I1b), an exchange between clocks (I2c), a junction (I3a) and
   a memory kernel (I4b) all relabel charge without adding to it. The charge inside R_3 is therefore bounded by the cold
   flow's delivery, at most 0.069 / 0.062 of the law's (CSD1:40).
3. **Creation with one constant does not help N1 either.** A source s (I3b) or a gain g_c (I4c) that is a constant of
   the action misses the law's demand by +-0.29 to +-0.44 dex across masses, against CSD1's 0.10 line. Matching every
   mass needs s or g_c to depend on the system, and that is rule 6 rewritten as a rule.
4. **Taking the law off the clock meets N1 only by losing N2.** I2a gets no source at all (zero charge stays zero).
   I4a gets one through the Poisson kernel, but nothing in it removes the cold part, which at P9 is pressureless on
   every galactic scale. This is JCL1's "dropping H1" branch (JCL1:89-90).

## 3. Boundary (what this does not cover)

- **Member sense.** Ten members, at most three per axis. A term not written here is outside the screen, as in JCL1:95.
- **Reductions.**
  - The checks are FLH1-style reduced 1D Newtonian Lagrangians.
  - The clock identity is checked numerically in 1+1 dimensions with a general diagonal metric; it is the standard
    khronon identity and is not re-derived in 3+1.
  - I4a is written in weak-field form, with no covariant completion. I4b and I4c are effective equations with no
    action.
- **Stated estimate.** I3b's numbers are scalings with an assumed turnaround law, not a solution. Its surface energy
  (-s tau, unbounded) is not computed.
- **Assumed.** I1b assumes well-posedness of the lambda equation from its principal symbol.
- **N1's line.** N1 uses CSD1's S-seed delivery table and its |log10 D| <= 0.10 tolerance as the record's line for
  "delivered". CSD1 was computed at the record's stiffness of that date. Nothing in it depends on mu_K except through
  the cold flow, which is dust-like on those scales at P9.
- **Calibration.** C1 reads AEK1's frozen run. Its post hoc held-core window (6 / 5 of 12 cells) is not re-graded.
- **Not computed.** N3, N4 and the structural gates for any member, since none reached them.

## 4. In plain words

The joint asks one ingredient to do two jobs. It must get the law its charge, and it must clear the cold part out of
galaxies.

- Every member that keeps the law fed by the clock's conserved charge stops at the first job. The charge has to arrive
  with the cold infall, which brings 1 to 7 % of what the law needs inside R_3.
  - Constraints, an exchange between two clocks, a junction at R_3 and a delayed conversion all move charge from one
    label to another. None brings more in.
  - Making charge with a fixed constant misses by a factor of about 2 to 3 across galaxy masses.
- The members that free the law from the charge either get no source at all (a second clock with no charge) or get
  one and then fail the second job (the Poisson-kernel law). At P9 the cold part is pressureless above about 1,300 AU,
  and nothing in that action keeps it out of galaxies.
- The screen also writes JCL1's "one length" as an exact identity of the clock: the law's acceleration is the gradient
  of the logarithm of (1 + K n_K / mu_K^2). On the dust's own clock, a region with the law on but no cold part cannot
  exist at any stiffness. At P9 the cold density it implies is 1e12 to 1e16 times the law's.
- Nothing clears the screen, so there is no candidate. Rule 6 stays a rule, NOT DERIVED, and the joint stays NOT
  CONSTRUCTIBLE in the member sense, now for ten one-ingredient extensions as well.

## 5. Files (this folder only)

`FROZEN_CRITERIA.md` (committed before this lane ran), `MEMBERS.md`, `RESULT.md`, `jss1_screen.py`,
`jss1_screen.out`, `jss1_screen.json`, `jss1_screen_MUTATE.out`, `jss1_screen_MUTATE.json`, `run_commands.txt`.

kappa = 1/2 FITTED. Footings never pooled. Adopts nothing. Nothing committed.
