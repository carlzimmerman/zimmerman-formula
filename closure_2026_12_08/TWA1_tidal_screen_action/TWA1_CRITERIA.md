# TWA1 frozen criteria: a relativistic action for TWR1's tidal screen

2026-12-08. Written and committed alone, before any script, derivation or number of this lane.

**Carl's words for this push:** "keep going ultrathink" and "i want all gates passed" (2026-12-08).

**Carl's decision 12-08b** fixes only the core:
- the law nu(y) = 1/2 + sqrt(1/4 + 1/y);
- a0 = kappa c sqrt(G rho_DE), on two footings: canonical 9.3603e-11 and alt 1.1312e-10 m/s^2, never pooled.

The action and the screen are free.

**Standing terms:**
- This lane proposes nothing for adoption and changes no gate word.
- kappa = 1/2 and 5.41 are FITTED.
- Cold dark energy is a gravitating field component, never a particle. No particle is used here.
- Light compute only: symbolic work (sympy) and a few closed-form numbers.

## 1. The question

TWR1 (`closure_2026_12_08/TWR1_tidal_window_reopened/`, criteria origin b5ad7091ae, running) tests a STATIC weak-field
screen, CQ1's construction:
- the QUMOND field F = (nu - 1) g_N is zeroed wherever the Newtonian tide is at least T*;
- per pair, r_s = (2 G M_tot / (T* - T_host))^(1/3).

Its log (interim; TWR1's RESULT.md is cited when it lands, and the log is never quoted as final) shows the window
T* in [2.244e-26, 5.451e-25] s^-2 canonical and [2.982e-26, 4.784e-25] alt. The lower ends are frozen from cq1.json
(UGC 4483). The pooled DR4 gamma enters Arm A's band near the window's lower end. Its variant V2 (phantom density zeroed
instead of F) gives no boost (gamma about 0.99-1.06), so the field-level zeroing matters.

**Is there a relativistic action whose static weak-field limit is the law with that screen, and which passes G0a, G4,
G5, G8, G9 and G14?**

## 2. The graveyard: what each failed, and the rule it leaves

| lane | what failed | rule a new candidate must meet |
|---|---|---|
| CAN1 (origin 239e2482e5) | S(z) J with z = L*^2 \|Da\| at L* = 25 pc screens only ~81 AU: Cassini 3.5-3.9x the line. z = L* \|Da\|/\|a\| is unstable where rho0 < 0 (bounded rate, amplified by 1/sqrt(S0)), and c_T fails locally (1.5e-14) | the threshold must sit in TWR1's window, not at c^2/L*^2. The ratio key \|Da\|/\|a\| is not used. CAN1's 4b used S0 only, so the S' and S'' terms of the second variation are new here and must be graded |
| CAN2 (2bb803f895) | \|P\|-ratio key is 0/0 where P = 0 (voids): full stiffness, rho0 < 0 unbounded | no ratio key; the key must be analytic and vanish on FRW |
| SBC1 (7e682e1f37) | an even screen G(Pi) is nonzero on Pi < 0: soft-side Hadamard | the screen must be one-sided: S = 1 exactly on the law side |
| FQ1 (544b7ea7ef), NLW1 (008670fb2b) | f(Q): the FRW part of Q adds to the static part (law lost); Deffayet-Woodard: retarded box^-1 carries cosmic X_c into galaxies | the key and its derivatives must vanish on every homogeneous FRW; no nonlocal operator |
| RGR1 (13da374a6a), X14's C1/C2, FPP2 (186c529563), O6C1 (ad8ea895e3) | Horava (div a)^2 regulator: rho0 < 0 unstable, ISL l <= 38.6 um; FPP2's cells closed; O6a = QUMOND, no new physics | a regulator must respect l <= 38.6 um; a QUMOND sector is allowed only if it carries the screen (O6a has none) |
| HHG1 (c90957c1d0) | form B's grad-div stiffness gamma_L F(Pi) tracks the potential: hedgehog P = GM/L*^2, Mars 1.2e4x | the screen must remove the law's SOURCE term inside; it must not stiffen div P. C1-C3 delete gamma_L F(Pi) |

Summary file: `closure_2026_12_08/CLX2_closure_decision_batch/DECISION_BATCH.md`, section 3.

## 3. The common screen (frozen)

**The step:**
- s(u) = f(1-u) / (f(1-u) + f(u)), with f(t) = exp(-1/t) for t > 0 and f(t) = 0 otherwise.
- So s = 1 for u <= 0, s = 0 for u >= 1, and s is C^infinity and monotone.
- S(K) = s((K - T*) / (eps T*)).
- S = 1 exactly for K <= T*: one-sided, flat at K = 0, so S(0) = 1 and every derivative of S vanishes there.
- Numbers use eps = 0.1. Structural words must hold for every eps in (0, 1].

**The key's normalisation.** K = c^2 sqrt((2/3) X_mn X^mn), where X is the trace-free tidal tensor named by each
candidate. For a point mass in the weak field K = 2 G M / r^3, which is TWR1's per-pair tide.

## 4. The candidates

C1-C3 keep form B's action (RTS1, `closure_2026_12_05/RTS1_relativistic_theory_specification/`) with two changes:
- the stiffness term gamma_L F(Pi) is deleted, so L* plays no role;
- the law block is multiplied by S:

    S_C = ∫ sqrt(-g) { [R - 2 Lambda + 2 mu_K^2 (Q-1)^2]/(4K) + S(K_key) [P^m A_m - W(K|P|)] + lambda n^m P_m } + S_matter

| id | key | X_mn | why it is not a graveyard member |
|---|---|---|---|
| **C1** Weyl | K_C = c^2 sqrt(C_abcd C^abcd / 12) | (the Weyl invariant; = (2/3) E.E x 8 in a static vacuum) | vanishes on FRW (unlike Q in FQ1); local (unlike NLW1); threshold in TWR1's window (unlike CAN1); multiplies the source, not div P (unlike HHG1); one-sided (unlike SBC1) |
| **C2** khronon-frame electric Weyl | K_E = c^2 sqrt((2/3) E_mn E^mn) | E_mn = C_manb n^a n^b | as C1, and frame-attached like form B |
| **C3** the clock's own tide | K_A = c^2 sqrt((2/3) T_mn T^mn) | T_mn = (D_(m A_n))^TF, A_m the slices' acceleration | CAN1 family A's operator, but with the threshold in TWR1's window (CAN1: c^2/L*^2 ~ 1.4e-19 s^-2), the trace-free norm, and S' and S'' graded (CAN1's 4b had S0 only) |

C4 and C5 put the screen on a QUMOND sector, so that the key reads the Newtonian tide, as TWR1's does:
- **C4, bimetric (Milgrom's BIMOND):**

      L = beta sqrt(-g) R + alpha sqrt(-g^) R^ - 2 (g g^)^(1/4) f a0^2 [Upsilon + S(K_*) M_ph(Upsilon)] + L_matter[g]

  - Upsilon is built from the difference connection Gamma - Gamma^;
  - M_ph is the phantom part of Milgrom's M;
  - K_* is the key on the trace-free gradient of the difference connection, which is the tide of Phi* = Phi - Phi^.
  - Not a graveyard member: no khronon, a two-metric class FPP2 did not grade.
- **C5, khronon-QUMOND:**

      S_C5 = ∫ sqrt(-g) { [R - 2 Lambda + 2 mu_K^2 (Q-1)^2]/(4K) + (1/2K) [ |A - Dchi|^2 + S(K_chi) W_Q(|Dchi|) ] } + S_matter

  - chi is a scalar carrying only the projected derivative D, so it has no time derivative in the khronon frame,
    like P in form B.
  - W_Q(g) = a0^2 Q(g^2/a0^2) - g^2, with Q'(z) = nu(sqrt z).
  - X_mn = (D_m D_n chi)^TF.
  - The NR limit is meant to be QUMOND exactly, with chi = Phi_N and the screen on F.
  - Not a graveyard member: O6a / O6C1 is QUMOND with no screen, and FPP2 closed the per-body version. This carries
    the screen and keeps form B's clock dust (mu_K) for rules 2-3.

**MUTATE candidate (must fail K1):** C3 with the key replaced by the Kretschmann key
K_R = c^2 sqrt(R_abcd R^abcd / 12), which is nonzero on FRW.

## 5. Controls (all must pass, or the lane reads NOT EVALUABLE)

- **K0 (screen off gives the law).** With S = 1, each candidate's static weak-field limit (sympy) is AQUAL with
  mu = x/(1+x) (C1-C3), or QUMOND with nu (C4, C5).
  - Its spherical Gauss law, solved numerically at y = 10^-4 ... 10^4 (81 points), equals
    g = a0 y nu(y) with UDP1's `nu` (`closure_2026_11_19/UDP1_udg_population_host_field/udp1.py`, only the `def nu`
    block exec'd from source with MUT = False).
  - Line: rel <= 1e-12, both footings.
- **K1 (off on FRW).** On flat FRW with an arbitrary a(t) and the khronon equal to cosmic time, each candidate's key
  is identically 0 (sympy).
  - S'(0) = S''(0) = 0 for the frozen s, so the screen term and its first two field derivatives vanish there.
  - The MUTATE key must give a nonzero K on FRW, so K1 FAILS for it.
- **KN (normalisation).** sympy: in the static weak field of a point mass, each key equals 2 G M / r^3 at first order.
  C1 also gives exactly 2 G M / r^3 on exact Schwarzschild.

## 6. Rows, per candidate (and per footing where a number enters)

**G0a (the law's action reduces to the law with the screen):**
- **(i) static.** In the static weak field (sympy): Newton exactly where S = 0, and the law exactly where S = 1.
  - That holds for the monopole through Gauss's law, and for C4 / C5 for the full field.
  - The S' terms of the variation must be a double divergence d_i d_j M_ij with M supported in the shell, so they add
    no net charge outside it.
  - Words: **HOLDS** / **FAILS**. Printed beside: whether the key is the physical tide (C1-C3) or the Newtonian tide
    (C4, C5). For the physical tide, the remap factor R(y) = nu + (2/3) y nu'(y) at the screen's edge, by which
    TWR1's T* must be re-read.
- **(ii) radiation.** At linear order in a TT gravitational wave on a static background, the key's change (sympy).
  - Then the key from measured Galactic sources at kpc distances, as an orientation-rms value K_rad:
    - HM Cnc: P_orb 321.5 s, 0.55 + 0.27 Msun, d 5 kpc;
    - ZTF J1539+5027: P_orb 414.8 s, 0.61 + 0.21 Msun, d 2.34 kpc.
    - Both are literature values, not refetched. h0 = 4 (G M_c)^(5/3) (pi f)^(2/3) / (c^4 d).
    - For C1, a single plane wave has C^2 = 0, so C1 uses the two-wave cross term.
  - Information: the LVK-rate astrophysical background at 25 Hz with Omega_GW = 1e-9.
  - Words, against TWR1's window's lower end T*_low (2.244e-26 / 2.982e-26):
    - **PASSES** if K_rad < 0.1 T*_low on both footings;
    - **FAILS** if K_rad >= T*_low on either;
    - **NOT DECIDED** between.
- **G0a word:** PASSES iff (i) HOLDS and (ii) PASSES.

**G4 (c_T):**
- **(a) FRW.** The key's contribution to the TT quadratic action on FRW vanishes (sympy), so c_T = c exactly.
- **(b) near a star.** On a background with a constant acceleration and a constant tide at the shell (sympy), find
  the order of the TT operator the screen adds.
  - A fourth-order (d^2 h)^2 term reads **FAILS LOCALLY**: the operator is not GR's, and an extra pole appears.
  - Otherwise the local |c_T - 1| at the shell's maximum of |S'|, |S''| (eps = 0.1), against the line 7e-16
    (GW170817's upper side, as the record uses it). The path-averaged value is printed beside.
  - Words: **PASSES** / **FAILS LOCALLY**.

**G5 (lensing slip).** In the static weak field at O(GM) (sympy):
- **PHI = PSI HOLDS** iff the key's and the block's dependence on the spatial metric enters the ij equations only at
  O(Phi^2), inside the shell as well as outside;
- otherwise **SLIP IN THE SHELL**, with the term printed.

**G8 (health).** Four sub-rows; G8 PASSES iff all four pass:
- **G8a, time derivatives / Ostrogradsky.** In unitary gauge, does the key carry d_t of the metric?
  - If the second variation where S' != 0 contains (d_t^2 h)^2 with a nonzero coefficient: **OSTROGRADSKY GHOST**.
  - Otherwise **NO EXTRA DOF** (3, as DOF1).
- **G8b, ghost.** The sign of every kinetic coefficient:
  - C4: the TT kinetic matrix of (h, h^);
  - C5: the decoupling-limit khronon coefficient alpha_eff(k) after chi is eliminated;
  - C3: CAN1's term-energy reading.
  - Words: **NO GHOST** / **GHOST** (a band of k where a kinetic coefficient is negative).
- **G8c, gradient stability and ellipticity in the transition shell.** The S'' term of the second variation gives
  each candidate a fourth-order spatial coefficient.
  - C3: the Poisson factor 1 + alpha_eff k^2 in CAN1's certified dispersion relation (`can1_info_4b.out`, copied
    verbatim, cited), with alpha_eff derived from the action here.
  - C5: chi's stiffness w(k).
  - **UNBOUNDED** iff, for some direction, the coefficient is negative arbitrarily close to zero inside every shell.
    The pole of omega^2 then reaches k -> infinity (WKB valid), and omega^2 -> -infinity for either sign of rho0.
  - Otherwise **BOUNDED** (CAN1's rho0 < 0 class is carried and printed beside) or **STABLE**.
- **G8d, well-posedness.**
  - Static: whether the static system is elliptic (Douglis-Nirenberg determinant of the principal symbols).
  - Dynamic: carried as form B's G8c (instantaneous constraints by one global time) where no extra DOF appears.
  - Words: **ELLIPTIC** / **NOT ELLIPTIC**.

**The S'' lemma (printed with G8, not a word).** For any C^2 monotone step with S = 1 on [0, T1] and S = 0 on
[T2, infinity), S'' takes both signs on (T1, T2). Checked on the frozen s by sympy and stated as a Lean theorem on the
sign pattern of finite differences.

**The regulator escape (information only).** A constant Horava term alpha_H (D.a)^2 large enough to dominate the
S'' term would need sqrt(alpha_H) of order (a0 / c^2) sqrt(J) c^2 / (eps T*). Compare that with RGR1's ISL bound
38.6 um.

**G9 (alpha1, alpha2).**
- Is S = 0 exactly at every planet's orbit (key at 50 AU against T*(1 + eps))?
- Does the screened action reduce to GR plus form B's own mu_K sector?
  - C1-C3: the law block is multiplied by S = 0.
  - C5: |A - Dchi|^2 vanishes identically on chi = -ln N, checked symbolically.
- Words: **PASSES (CARRIED)**, meaning no new preferred-frame term and form B's G9 status carried, or **NEW TERM**,
  with alpha1 printed.

**G14 (FRW and its linear perturbations).**
- Background identical to form B's (K1).
- At linear order the key is O(4 pi G rho_m delta) << T*, so S is identically 1 and every derivative vanishes.
- Words:
  - **UNCHANGED**: the quadratic action on FRW is form B's;
  - **CARRIED**: it differs from form B's but agrees on every single plane wave, as QUMOND and AQUAL do; printed with
    the note;
  - **CHANGED**.

**C4 only.** G4, G5, G9 and G14 may read **NOT GRADED**, declared now. Milgrom's class fixes neither the twin FRW nor
the twin matter, so those rows have no defined input.

## 7. Words

**Per candidate:** PASSES EVERY ROW, or ROWS FAIL with the failing rows named.

**The lane:**
- **ACTION FOUND:** some candidate passes K0, K1, KN and every row (G0a, G4, G5, G8, G9, G14) on both footings.
- **ACTION FOUND, ROWS FAIL:** some candidate passes K0, K1, KN and G0a (the static limit is the law with the screen,
  radiation included), but fails another row. Name the best candidate (fewest failing rows; ties printed) and its
  failing rows.
- **NO ACTION IN THE CLASSES TRIED:** no candidate passes K0, K1, KN and G0a together. Say why.
- **NOT EVALUABLE:** a control fails, or the MUTATE candidate passes K1.
- If every candidate fails G8 for one shared reason, the lead states it beside the word. It is not a word.

## 8. By-hand expectation (written now, before any derivation; not blind)

| row | C1 | C2 | C3 | C4 | C5 |
|---|---|---|---|---|---|
| K0 / K1 / KN | pass | pass | pass | pass | pass |
| G0a(i) | holds (physical tide, remap) | holds (remap) | holds (remap) | holds | holds (TWR1's key exactly) |
| G0a(ii) | fails or not decided (two-wave cross term) | fails (E.E > 0 for one wave) | passes (TT-blind at linear order) | passes (likely) | passes |
| G4 | fails locally (4th order) | fails locally | passes (\|c_T - 1\| ~ 1e-19) | not graded | passes |
| G5 | slip in the shell | slip in the shell | holds | not graded | holds |
| G8 | Ostrogradsky | Ostrogradsky | unbounded (S'' pole) | ghost (alpha = -beta twin) | ghost band (alpha_eff < 0 for some k) |
| G9 | passes (carried) | passes | passes | not graded | passes |
| G14 | unchanged | unchanged | unchanged | not graded | carried |

Expected lane word: **ACTION FOUND, ROWS FAIL** (best C3 and C5, each failing G8 only). Shared reason: the S'' lemma.

## 9. Files, Lean, commits

- **Derivations:** `twa1_d*.py`, one file per step (keys, FRW, static limit, TT, radiation numbers, Ostrogradsky,
  C3 lemma and pole, C5, C4, MUTATE). Each writes a `.out`. `twa1_grade.py` reads them, writes `twa1.json` and prints
  the words.
  - `--mutate` swaps C3's key for the Kretschmann key and must exit 1 with K1 FAILS.
- **Lean:**
  - `TWA1.lean`: the per-row words from the printed numbers and signs, as integer instances, plus the lemma's sign
    pattern on the frozen step. Must exit 0.
  - `TWA1_MUTATE.lean`: one word flipped. Must exit 1.
- **Commits:** this file alone first, with an explicit path. The result is written as RESULT.md and leads with the
  word.
- **Departures** after this commit go to DEPARTURES.md, dated, each saying whether it came before or after any
  number.
