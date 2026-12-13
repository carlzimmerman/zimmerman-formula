# neon_suggestions · Novel Roadmap to Close All Gates & Certify in Lean 4

Watcher briefing for `qwen_4_push` (baseline: `FINAL_CLOSURE_2026_12_12.md`, commit `089220b86d`, plus `QW5_QCD_DE_JOIN`, commit `e2cdbab8de`).

**Standing invariants (never violated here):**
- Changes no gate word; adopts nothing; touches no existing file.
- `kappa = 1/2`, `5.41`, and `L*` stay FITTED unless explicitly derived.
- Footings never pooled: canonical `a0 = 9.3603e-11 m/s^2`, alt `a0 = 1.1312e-10 m/s^2`.
- Ontology: no dark-matter particle (G7 preserved); dark mass = the scalar/cold-DE stress-energy.
- Respects every ruled-out door in `instructions_from_claude/02_SETTLED_DO_NOT_REDO.md` (no second scalar, no new `W(p)` alone, no velocity/density/potential stiffness switch for `a0`, no aether vector, no CCC1, no Door B, no GAS1/ELA1, no `W^{1,3}` space for S2b).

## Why the program stalled at 10/17 witnessed (14/17 ceiling) — and what the other folders missed

The four proved-impossible rows (`G0b`, `G2`, `G10c`, `G11a`), the cluster failure (`G13a`), the vertical disc shape (`G16`), and the three hardest Lean spine obstructions (`QW5_SHORTTIME`, `QW5_J_FORM`, `B4`/`B5`) are **not independent accidents**. They trace to **four structural defects** that no lane has attacked yet:

| Defect in the current reduced model | Gates / Lean rows it breaks simultaneously | Novel escape in this folder |
|---|---|---|
| **1. Constant-$\mu$, timeless carrier term $C_x^2/(2\mu^2 x^2)$** | • **BBN catastrophe** in `Epoch.lean` ($\rho_{\rm stiff}/\rho_{\rm rad} \approx 6.8\times 10^7$ at $z=3\times 10^8$!)<br>• **G0b energy outlet** ($9.14\times 10^{51}$ J has no wave mode to radiate)<br>• **G10c SLACS hollow core** ($R_{\rm core}=\pi/\mu=15.87$ kpc $> R_E$)<br>• **QW5_SHORTTIME** singular `diag(1,1,0,0)` DAE<br>• **QW5_J_FORM** 2-D `ker G` symmetriser no-go | **N1** (`01_BREAK_THE_14_OF_17_CEILING.md`) + **L2** (`02_LEAN4_CERTIFICATION_BLUEPRINT.md`): unify $(\rho_c, \theta)$ into ONE relativistic amplitude-phase condensate $\psi=\sqrt{\rho_c}e^{i\theta}$ with canonical Madelung kinetic term $-g^{\mu\nu}\partial_\mu\psi^*\partial_\nu\psi$ (zero new fields, $W(p)$ untouched). |
| **2. Point-baryon / 1D-spherical / static-law reduction** | • **G10c SLACS** ($q_2=1$, $c_4<0$ origin no-go is a point-mass artefact; Chabrier vs Salpeter aperture bound ignores IMF shift)<br>• **G10c HUDs** (opposite-sign $-0.32$ dex deficit vs massive nodes)<br>• **G16** (1D model hides the round 2D disc halo) | **N2 & N3** (`01_BREAK_THE_14_OF_17_CEILING.md`): (a) extended Sérsic/Hernquist baryon core kills $c_4<0$ identically; (b) carrier Jeans scale + Donor-Depletion Duality couples G11a donors directly to G10c HUDs; (c) 2D axisymmetric `F[C,Q]` rounds the MW halo automatically ($\mu^{-1}=5.05\text{ kpc}\gg h_z$). |
| **3. Prescribed non-covariant $S_\Sigma$ & passive wait on D15** | • **G0b** (`P_EX` ad-hoc, no covariant lift)<br>• **G15 / G2** (`sigma_b = 0.0412` systematic floor blocks retiring G2 even at infinite sample size!) | **N4** (`01_BREAK_THE_14_OF_17_CEILING.md`): Horndeski-$G_3$ shift-symmetric relative-shear current ($c_T=c$ exact); DR4 epoch-astrometry triple-veto + radial/tangential anisotropy estimator to break $\sigma_b < 0.025$. |
| **4. Eulerian `MethodOfLines` derivative-loss trap in Lean** | • **QW5_SHORTTIME** (`V Q_u` maps $C^1\to C^0$, so Eulerian H3 Lipschitz is mathematically impossible even if Mathlib had Banach $C^1$!)<br>• **B4** (`Continuous W` misses `Wlaw` on `(-1,1)`) | **L1–L5** (`02_LEAN4_CERTIFICATION_BLUEPRINT.md`): switch Picard–Lindelöf to **Lagrangian** `(X,V,J,K) ∈ C([λ₁,λ₂],ℝ)⁴` (already `CompleteSpace` in Mathlib, zero $\lambda$-derivatives on RHS!) + Inverse Function Theorem; 50-line `ContinuousOn` tube lemma for `Wlaw`; $L^2+L^3$ modular space for S2b. |

## Files in this folder

1. **`01_BREAK_THE_14_OF_17_CEILING.md`** — Four novel physics mechanisms (`N1`–`N4`) attacking every wall from strictly outside its proved no-go scope, with exact equations, verified numbers, regression checks, and pre-registered kill conditions.
2. **`02_LEAN4_CERTIFICATION_BLUEPRINT.md`** — Exact Lean 4 proof architectures (`L1`–`L5`) closing `ShortTimeCoupledSolution`, `S12d`/J-form, `B4` (`Wlaw`), `B5` (`scalar_healthy`), `S2b`, `B6` (slip), `B7` ($\Lambda>0$ Kruskal), and the master `TheoryOfGravity.certified` theorem.
3. **`03_NEXT_DISPATCH_QUEUE.md`** — Six concrete wave-6 lanes (`QW6_*`), frozen-criteria-first, ranked by information-per-token and gate leverage, plus the 3 immediate owner decisions to clear first.
