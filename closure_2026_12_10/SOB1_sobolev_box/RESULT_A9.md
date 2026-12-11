# SOB1 addendum A9 result: gluing between boxes, the step-3 limit, the 3-D bound without harmonics

Carl's decision (2026-12-11). Criteria `FROZEN_CRITERIA_A9.md` were committed alone, before any A9 Lean, as
978c54f234.
- Information only: this adopts nothing, changes no gate word, and edits no DRV1 / ELV1 / ELV2 file.
- kappa = 1/2, X = 5.41 and L* stay FITTED.

## Verdict: GLUING PROVED / 3-D BOUND PROVED, then S2b EXISTENCE (weak, local) MODULO PoincareWirtinger

In plain words:
- The box solutions of A8 glue into one weak solution of the renormalised field equation on all of R^d.
  - On every cube there is a potential whose weak gradient is the limit field G.
  - The equation holds against every C^1 test function with compact support.
- The bound that makes this work holds in any dimension. It needs no spherical harmonics and no Hardy step.
  - The renormalised energy of every box solution is at most int |R|^2 / w.
  - The same number serves every box.
- One classical inequality is used and is not proved here: Poincare-Wirtinger on a cube (u minus its mean is
  bounded by its gradient). It is the named Prop `PoincareWirtinger` (Evans, PDE 2nd ed., Section 5.8.1,
  Theorem 1; UNREAD). It is a hypothesis of the theorem, never an axiom.
- The decay step for A6's uniqueness class stays OPEN. It is named exactly as `DeepMONDDecay` (stated, assumed
  nowhere, research-level, no locator).

| step | word |
|---|---|
| G1-G4 gluing infrastructure (H^1(Omega) with no boundary condition, closed subspace, restriction, shifted box embedding, cutoff into H^1_0) | **PROVED** |
| B1-B5 3-D bound (pointwise, integrated, local L^2, flux L^2, critical radial profile) | **PROVED** |
| L1 localised Minty | **PROVED** |
| L2 weak local existence | **PROVED MODULO `PoincareWirtinger`** |
| A6 decay class for this solution | **OPEN** (`DeepMONDDecay`) |

## The main theorem (`SOB1/Glue2.lean`, `SOB1.GL.exists_weak_local`)

Data (`SOB1.GL.Data n`):
- a coefficient K (form B, kappa = 2c/a0^2);
- a continuous background g (grad Phi_0);
- a source flux R, in L^2 on every cube.

Hypotheses:
- `PoincareWirtinger n`;
- int |R|^2 / w < infinity, with w = (kappa/2) min(|g|/(8 a0), 1/2);
- w > 0 a.e.

Conclusion:
- there is G, in L^2 on every cube Om k (the open sup-norm ball of radius k + 1);
- on every cube there is u with `IsH1 (Om k) u G`;
- for every C^1 phi with compact support, <kappa (gB(g + G) - gB(g)), grad phi> is integrable, and
  int <kappa (gB(g + G) - gB(g)), grad phi> = int <R, grad phi>.

Non-vacuity (`SOB1.GL.witness`):
- a Data with a non-zero source (R = bump times a unit vector, g a non-zero constant) meets every hypothesis
  except the named Prop.

## How the proof runs (Lean)

1. **Boxes** (`box_flux`, `Data.a`, `Data.phys_EL`).
   - Box k is (0, 2(k+1))^d, shifted by (k+1, ..., k+1), so it covers cube k.
   - SOB1's minimiser solves the flux-form box equation for every compactly supported weak test pair on the cube.
2. **Bound** (`Data.energy_le`, from B2).
   - The renormalised energy of box k is at most int |R|^2 / w, the same for every k.
   - Pointwise: |G_k|^2 <= (4/kappa) energy density + 16 a0^2 (B3), and |T G_k|^2 <= kappa energy density (B4).
3. **One global weak extraction** (`Data.exists_lim`).
   - weight varpi = prod (1 + x_j^2)^-1 (continuous, in (0, 1], integrable);
   - sqrt(varpi) G_k is bounded in L^2(R^d), and so is T G_k;
   - weak sequential compactness in a Hilbert space (`weak_extract_H`, Banach-Alaoglu on a separable closed span);
   - this gives one subsequence, the limit G (in L^2 on every ball) and the weak limit chi of the fluxes.
4. **Rellich per cube** (`exists_strong`, uses `PoincareWirtinger`).
   - On cube k+2, u_k minus its mean is bounded by the gradient bound.
   - A cutoff (1 on cube k+1) puts it into box k+2's H^1_0 (G4), with a bound uniform in k.
   - `rellich` gives a strongly convergent subsequence. Its limit u is in L^2 on cube k+1.
5. **Limit identities** (`Lim.limit_EL`, `Lim.isH1_lim`).
   - int <chi, H> = int <R, H> for every compactly supported weak pair (w, H);
   - `IsH1 (Om (k+1)) u G`.
6. **Minty on each cube** (`Data.minty_weighted`, `Lim.minty_cube`).
   - With psi the cutoff, int psi <T G_k, G_k> -> int psi <chi, G>.
   - This comes from the box equation tested with (psi u_k, psi G_k + u_k grad psi), the strong-times-bounded
     limit `sc_pair`, and the limit identity tested with (psi u, psi G + u grad psi).
   - Weighted Minty then gives T G = chi a.e. on cube k, hence a.e. on R^d.
7. **Assembly** (`exists_weak_local`): every test function has support in some cube.

## Why the 3-D bound needs no harmonics

- A7's modulus gives kappa <gB(g+b) - gB(g), b> >= w |b|^2.
- With the energy identity, weighted Cauchy-Schwarz gives energy <= int |R|^2 / w (B1, B2).
- Plummer check (criteria): finite (2.58557) with the monopole matched; log-divergent with it 10% off. So the
  matched monopole is the only source condition.
- `hardy_critical` (B5) shows why a gauge is still needed:
  - the weight-1/r energy does not bound the potential;
  - log(L/r)/sqrt(log L) has energy 1 and value sqrt(log L);
  - the flat Hardy inequality cannot replace Poincare-Wirtinger here.

## Checks

- Lean: zero sorry. 26/26 cited declarations use only [propext, Classical.choice, Quot.sound]
  (`sob1_a9_axioms.out`). ChainCert is not imported.
- `LEAN_NUM_THREADS=2 lake build SOB1` exits 0 after removing the Glue, Glue2 and SOB1 build products, peak RSS
  3.31 GB (`sob1_a9_build.out`). lakefile.toml was re-read and not edited.
- MUTATE (`sob1_a9_mutate.out`):
  - M-bound, M-local, M-cut, M-minty and M-hardy are all AS PREDICTED (controls exit 0, mutants exit 1);
  - M-pw, beside the frozen list, is AS PREDICTED: `exists_weak_local` without `PoincareWirtinger` does not
    compile, so the Prop is used.

## Limits

- `PoincareWirtinger` is a hypothesis. Its locator is UNREAD.
- The Lean data start from the flux-form source R. The link to the scalar density, R = F - kappa gB(grad Phi_0)
  with div F = rho, is by hand (D41).
- The solution is weak and local: G is in L^2_loc, and u is defined per cube up to a constant.
  - C^1 regularity (A3's Lieberman Prop) is not re-derived for this G.
  - The decay class A6 needs is `DeepMONDDecay`, OPEN.
- A proof in Lean is not evidence about nature.
