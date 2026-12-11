# SOB1 addendum A9: frozen criteria (gluing between boxes, the step-3 limit, the 3-D bound without harmonics)

Carl's decision (2026-12-11). This file is committed alone, before any A9 Lean.
- Information only: it adopts nothing, changes no gate word, and edits no DRV1 / ELV1 / ELV2 file.
- kappa = 1/2, X = 5.41 and L* stay FITTED.

## Pre-analysis, from the record, before any A9 Lean

- **Gluing has a foundation in SOB1 already.**
  - `H1c_mem` (H1c.lean): a pair (w, H), vanishing outside Q, in L^2, with int w d_i psi = - int H_i psi over R^d
    for every C^1 psi, is (U b, Grad b) for one b in V = H^1_0(Q). This is the cutoff target.
  - `U_weak` (H1c.lean): (U a, Grad a) satisfies the weak-derivative relation against every test function in Q.
    This is the restriction source.
  - `weak_extract` (Direct.lean) on l^2; Mathlib's sequential Banach-Alaoglu
    (`WeakDual.isSeqCompact_of_isBounded_of_isClosed`) for separable spaces; `rellich` per box.
  - Boxes are Q = prod (0, L_i). An exhaustion of R^3 needs translated boxes: box m carries the data shifted by c_m.
- **The 3-D bound without harmonics: expected to go through, in flux form, with no Hardy step.**
  - Write the source as a flux F (div F = rho) and R = F - kappa gB(grad Phi_0). The renormalised EL is
    int <kappa (gB(g + grad u) - gB(g)), grad z> = int <R, grad z>.
  - A7's modulus gives kappa <gB(g+b) - gB(g), b> >= w |b|^2 with w = (kappa/2) min(|g|/(8 a0), 1/2).
    Cauchy-Schwarz with weight w gives int (modulus) <= int |R|^2 / w, the same for every box.
  - Numerical check (Plummer sphere, G = a0 = M = 1, R0 = 1; script outside the repository):
    - with the monopole matched, k^2 = G M a0: int |R|^2/w over |x| < X is 2.58477, 2.58556, 2.58557, 2.58557,
      2.58557 for X = 1e2 ... 1e6 (finite; R ~ r^-3, w ~ 1/r);
    - with k 10% off: 2.03, 3.44, 4.91, 6.38, 7.86 (log-divergent).
    - So the uniform bound needs the matched monopole and nothing else.
- **Why the flat Hardy inequality does not replace the gauge.**
  - The energy controls int |grad u|^2 / r far out, not int |grad u|^2.
  - The weighted Hardy constant for weight |x|^a in R^3 is ((3 - 2 + a)/2)^2, which is 0 at a = -1.
  - Radial profiles with weighted energy 1 and value sqrt(log L) at r = 1 exist.
  - So the potential is bounded only modulo constants on each box. The step-3 limit needs a Poincare-Wirtinger
    inequality on a box (u minus its mean, no boundary condition). It is neither in SOB1 nor in Mathlib.
  - Expected named Prop: `PoincareWirtinger` (Evans, PDE 2nd ed., Section 5.8.1, Theorem 1; UNREAD).
- **Step 3 (limit).** The plan is local Minty with a cutoff psi:
  - int psi <chi_m, G_m> = int <R, grad(psi u~_m)> - int u~_m <chi_m, grad psi>, from the box EL tested with
    psi u~_m (G4);
  - u~_m -> u~ strongly on supp psi (Rellich plus the PW bound);
  - the weak limits are global, so no diagonal is needed;
  - strong convergence is taken along a further subsequence per box.
- **Decay (A6 class): stays open.** It is named exactly as `DeepMONDDecay`.

## Words

- `GLUING PROVED` (G1-G4) / `3-D BOUND PROVED` (B1-B4), then `S2b EXISTENCE (weak, local) MODULO <named Prop>`
  (L1-L2 with exactly one named Prop);
- `OPEN (which step)`;
- `REFUTED` (a target shown false).

The lead expects: GLUING PROVED / 3-D BOUND PROVED, then S2b EXISTENCE (weak, local) MODULO PoincareWirtinger if
L2 closes; otherwise OPEN (step 3, which part).

## Targets (Lean module `SOB1/Glue.lean`, namespace `SOB1.GL`)

- **B1 `bound3_pointwise`**: with w = (kappa/2) min(|a|/(8 a0), 1/2) > 0,
  <R, b> <= |R|^2/(2w) + (kappa/2) <gB(a+b) - gB(a), b>.
- **B2 `bound3`**: on any measure space, if
  - int kappa <gB(a+b) - gB(a), b> = int <R, b>,
  - w > 0 a.e.,
  - and |R|^2/w is integrable (plus the needed integrability),
  then int kappa <gB(a+b) - gB(a), b> <= int |R|^2 / w. No box size enters.
- **B3 `local_L2`**: |b|^2 <= (4/kappa) (kappa/2) min((|a|+|b|)/(8 a0), 1/2) |b|^2 + 16 a0^2, pointwise.
- **B4 `flux_L2`**: |kappa (gB(a+b) - gB(a))|^2 <= kappa * kappa <gB(a+b) - gB(a), b>, pointwise (co-coercivity).
- **B5 `hardy_critical`**: for L > 1 the profile v(r) = log(L/r)/sqrt(log L) has int_1^L v'(r)^2 r dr = 1 and
  v(1) = sqrt(log L).
- **G1 `IsH1`, `H1sub`, `H1sub_closed`**: the weak-derivative pair predicate on an open set Omega (no boundary
  condition), and the closed subspace of L^2(Omega) x L^2(Omega; R^d) it defines.
- **G2 `IsH1.mono`**: restriction to Omega' subset Omega.
- **G3 `box_isH1`**: for a in V(B) and a shift c, the shifted (U a, Grad a) is IsH1 on the shifted open box.
  With G2, this is the restriction from H^1_0(Q_n) to H^1(Q_m).
- **G4 `cutoff_mem`**: IsH1 on Omega, psi C^1 with compact support in Omega, Omega inside the shifted box B:
  (psi u, psi G + u grad psi), shifted, is (U z, Grad z) a.e. for one z in V(B).
- **L1 `minty_local`**: localised Minty for a pointwise-monotone, continuous Nemytskii field, weighted by psi >= 0.
  Weak convergence of G_m and T G_m, plus convergence of int psi <T G_m, G_m> to int psi <chi, G>, give chi = T G
  a.e. on {psi > 0}.
- **L2 `exists_weak_local`**: from box solutions on the translated exhaustion, the uniform bound (B2) with
  int |R|^2/w finite, and the named Prop, there exist G in L^2_loc and, on every box, a potential u with IsH1
  such that int <kappa (gB(g+G) - gB(g)), grad phi> = int <R, grad phi> for every C^1 phi with compact support.
- Named Props (statements only, never axioms):
  - `PoincareWirtinger`: Evans Section 5.8.1, Theorem 1, UNREAD;
  - `DeepMONDDecay`: the A6 class for the weak local solution, research-level, no locator.

## Hygiene and MUTATE

- Lean: zero sorry, standard axioms only. ChainCert is never imported.
- Build: `LEAN_NUM_THREADS=2 lake build SOB1`, peak RSS <= 6 GB. The lakefile is re-read and not edited.
- MUTATE twins (controls must exit 0):
  - **M-bound**: B2 without w > 0 a.e. (proof expected to fail);
  - **M-local**: 16 a0^2 -> a0^2 in B3 (false at a = 0, |b| = 2 a0);
  - **M-cut**: G4 without tsupport psi in Omega (proof expected to fail);
  - **M-minty**: L1 without monotonicity (proof expected to fail);
  - **M-hardy**: B5 with value 1 -> 1/2 (false).
- The DRV1 patch goes in `SOB1_SPINE_PATCH.md` (section A9) and is not applied.
