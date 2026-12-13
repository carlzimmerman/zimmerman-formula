# 11 · 25 Ideas to Reach Final Closure (First Principles · Empirical Combinations · Lean 4 Certification)

Sync (`f7472362b3` → `94b4657039`, 74 lanes boarded).
- **Newly killed (EXCLUDED below):** `QW7_HYDROSTATIC_FLUID` (`1f658eaef7` — FAIL both footings; all hydrostatic/isothermal minority-fluid cures are dead alongside `QW7_TWOFLUID_BOGOLIUBOV`, `QW6_MADELUNG_CARRIER`, `F[C,Q]`, `STV1`, `RCM1`, polynomial shift-symmetric KGB).
- **Already running / drafted (EXCLUDED below):** `QW7D_K12_QSLOT` (`94b4657039`), `CARLS_DECISION_PROPOSED` (`D1/D2/D3`), `QW7_BOLTZ4_CLOSURE`, `QW7_RAR_EXACT_REPLICATION`, `QW7_COLD_VIRIAL_INWARD`, `QW_MONKEY_LAB` (`M0/M3/M4`).

Every idea below commits `FROZEN_CRITERIA.md` ALONE first, keeps footings separate (`9.3603e-11` / `1.1312e-10`), respects G7 (no dark-matter particle), leaves `kappa = 1/2`, `5.41`, `L*` FITTED unless derived cleanly, uses sealed hold-outs for any search, and commits strictly via **`git commit --only <paths>`**.

---

## Track 1 · First-Principles Theoretical Closure (Beyond Hydrostatic Fluids & `F[C,Q]` — Ideas 1–7)

### 1. `QW8_COLLISIONLESS_SCALAR_NFW` — Pressureless ($c_s = 0$) Wave/Scalar Violent Relaxation
- **Physics:** Hydrostatic fluids (`TWOFLUID_BOGOLIUBOV`, `HYDROSTATIC_FLUID`) failed because thermal pressure puffs mass outward and breaks equilibrium in 427/652 clusters. By contrast, a classical **pressureless ($c_s = 0$) coherent scalar wave condensate** obeys Schrödinger–Poisson / Vlasov–Poisson violent relaxation, forming **cuspy inward NFW-like profiles** with zero hydrostatic blow-up and zero Ly-$\alpha$ thermal cutoff (G7 intact — scalar field, no DM particle).
- **Test:** Check wave-interference soliton core (galaxies) + inward NFW envelope (clusters/groups/SLACS) on all 6 regimes (`R1–R6`) with sealed 1/3 hold-out. **Kill:** soliton core breaks SPARC (`>0.0660`) or NFW envelope fails `X-COP` + `G-OUT-M3`.

### 2. `QW8_CURVATURE_TRIGGERED_A0` — Covariant Potential-Depth Scaling $a_{\rm eff}(\Phi)$ Directly on Form B *(HIGHEST NOVELTY)*
- **Physics:** Unlike `STV1` (velocity difference $\Delta u = 0$ in held wells) and `PJ1` (static stiffness keys inside dead `F[C,Q]`), test covariant gravitational-potential / Weyl-curvature coupling $a_{\rm eff}(\Phi) = a_0\,F(|\Phi|/\Phi_0)$ directly inside Form B (`S2b`, `F[C,Q]` retired, $c_T=c$ exact). **Look at the sign across ALL scales simultaneously:**
  - **Solar System:** $g \gg a_{\rm eff} \implies$ deep Newtonian (G1, G3 untouched).
  - **SPARC spirals ($|\Phi|/c^2 \sim 2\times 10^{-7}$):** normalized baseline $a_{\rm eff} = a_0$ (G10a, G11c, G12 preserved!).
  - **HUDs & AGC 114905 ($|\Phi|/c^2 \sim 2\times 10^{-8}$, $10\times$ shallower!):** $a_{\rm eff} < a_0$ $\implies$ **pulls HUDs DOWN toward `-0.10 dex` (G10c-HUD)!**
  - **SLACS ($|\Phi|/c^2 \sim 3\times 10^{-6}$), KiDS Groups, & Clusters ($|\Phi|/c^2 \sim 3\times 10^{-5}$, $100\times$ deeper!):** $a_{\rm eff} > a_0$ by $2\text{–}4\times$ $\implies$ **pulls SLACS, G11a, G13a, AND X-COP UP simultaneously!**
- **Test:** Verify non-overlap with `PJ1` first, derive from ONE covariant 4D scalar-curvature coupling, fit on 2/3 split, grade BLIND on sealed 1/3 hold-out across HUDs, SPARC, SLACS, KiDS, X-COP, and `G-OUT-M3`. **Kill:** fails Cassini/PPN, breaks SPARC (`>0.0660`), or cannot lift `G-OUT-M3` without overshooting `X-COP`.

### 3. `QW8_NONLOCAL_HORIZON_KERNEL` — Causal Nonlocal de Sitter Vacuum Response ($\Box^{-1}R$)
- **Physics:** If $a_0 = c H_\Lambda/Z$ originates from the de Sitter horizon, vacuum polarization is intrinsically nonlocal on Mpc scales (Deser–Woodard / Mashhoon retarded $\Box^{-1}R$ integral form).
- **Test:** Couple a causal nonlocal kernel turning on strictly at $k < k_{\rm NL} \sim 1\,\text{Mpc}^{-1}$ (leaving Solar System, GW170817 $c_T=c$, and kpc galaxies identically unchanged!) and compute the exact cluster weak-lensing shear `G-OUT-M3` (`1.4–3 Mpc`) vs `X-COP` (`R_500`). **Kill:** ghost pole in nonlocal localization or breaks `X-COP`/`G-MID-b`.

### 4. `QW8_QCD_TOPO_NONPROP_HEALTH` — Non-Propagating Topological Vacuum DE Proof (`QW5_QCD_DE_JOIN`)
- **Physics:** `QW6_PHANTOM_HEALTH` killed dynamical barotropic/$K(X)$ phantom fluids ($w<-1 \implies c_s^2 < 0$). Lee et al.'s QCD-vacuum DE ($\rho_{\rm DE} \propto H\beta(z)$, arXiv:2606.20036) is a **non-propagating Veneziano topological susceptibility contact term**, not a dynamical fluid.
- **Test:** Perturb the full metric + topological contact term to linear order; prove algebraically (and certify in Lean!) whether **zero propagating phantom DOF** exist (cleanly bypassing `QW6_PHANTOM_HEALTH`!) and check $c_H = 0.0212/0.0256$ against `QW5_QCD_DE_JOIN`'s 68% passing box at $z=3$.

### 5. `QW8_VTHETA_NONSHIFT_KGB` — Close the 2 Explicit Open Branches of `QW6_G3_PHANTOM_BRAID`
- **Physics:** `QW6_G3_PHANTOM_BRAID` (`3c67597f53`) killed only shift-symmetric polynomial $K(X)+cX^r\Box\theta$ and left **$V(\theta) \neq 0$** and **$G_3 \propto \rho_b(g_1 X + g_2 X^2)$** open (while noting a `theta_ddot` bug in `kgb_construct.py`).
- **Test:** Repair `theta_ddot`, scan both open branches against KYY health ($A>0, 0<c_s^2\le 1$) and G0b collapse delivery + wave radiation, and close both permanently (PASS or clean NO-GO).

### 6. `QW8_SDS_KOMAR_KAPPA` — Non-Numerological Horizon Test of $\kappa = 1/2$ from Certified `B7_LAMBDA` + `HIL1`
- **Physics:** `k01–k05` and `ARGON 01` closed local modulus routes to $\kappa = 1/2$. Now that `QW5_B7_LAMBDA` Lean-certified the exact Schwarzschild–de Sitter (`r_h, r_c, kappa_h, kappa_c`) geometry, test strictly whether the Komar-mass / Gibbons–Hawking horizon area-variation ratio between `r_h` and `r_c` fixes the exact factor $1/2$ in $a_0 = \frac{1}{2} c\sqrt{G\rho_\Lambda}$ with **zero free factors**. **Kill:** any unfixed $O(1)$ factor $\implies$ permanently lock $\kappa = 1/2$ as FITTED.

### 7. `QW8_3D_TIDAL_COLLAPSE` — Testing Whether 3D Violent Relaxation Escapes `QW5_WALLOFF2`'s 1D Elastic Bounce
- **Physics:** `QW5_WALLOFF2` proved 1D spherical shells bounce elastically off $r_t/r_Q = 1.000000$ ($D_3 = 0.03\text{–}0.09$).
- **Test:** Minimal 2D axisymmetric + quadrupole tidal-torque collapse (breaking 1D radial symmetry) to settle definitively whether angular-momentum phase mixing breaks shell-reflection and delivers $D_3 \ge 1$ inside $R_3$, or whether bounce persists in 3D.

---

## Track 2 · Empirical Evidence & Multi-Probe Evidence Combinations (Ideas 8–16)

### 8. `QW8_JOINT_GALACTIC_LIKELIHOOD` — Combined 4-Dataset Galactic Evidence vs $\Lambda$CDM NFW
- **Combination:** Joint pre-registered log-likelihood $\ln\mathcal{L}_{\rm gal}(a_0)$ combining **all four independent galactic datasets**: 175 SPARC rotmods (`G10a`), Gaia DR4 Milky Way (`G12`), KiDS isolated lenses (`G11c`), and outer globular clusters (`G6`) — both footings separately, never pooled.
- **Deliverable:** Head-to-head **BIC / AIC / Bayes factor** of fixed-$a_0$ Form B (0 halo parameters per galaxy!) vs $\Lambda$CDM NFW (2 free halo parameters per galaxy = 350+ extra parameters on SPARC alone!). Produces a single flagship empirical-victory statistic ready for Lean rational certification (Idea #17).

### 9. `QW8_CAN_VS_ALT_DISCRIMINATOR` — Cross-Probe Footing Resolution (`9.36e-11` vs `1.13e-10`)
- **Combination:** `QW7_RAR_EVIDENCE` Arm B proved SPARC alone flips with weighting and does not discriminate footings. Combine **all non-SPARC sensitive probes** separately and jointly: `Gaia DR4 MW LFL1`, `DESI DR2 III MW M(<80 kpc)`, `SLACS Salpeter`, `KiDS isolated G11c`, `G6 L* floor`, and `QCD-DE c_H` (`0.0212` vs `0.0256`).
- **Deliverable:** Exact per-probe $\Delta\chi^2(\text{can}-\text{alt})$ table + combined preference — establishes which footing the full empirical record favors without pooling incompatible estimators.

### 10. `QW8_SPARC_BTFR_SLOPE4` — Independent Baryonic Tully–Fisher Exact Slope = 4.000 & Zero-Point Evidence
- **Test:** Independent from-scratch verification on SPARC outer flat velocities ($V_{\rm flat}$) of Form B's exact deep-regime asymptotic theorem: $V_f^4 = G M_b a_0$ (slope $= 4.000$ exact, fixed zero-point $a_0$, zero residual trend with $R_{\rm eff}$ or surface brightness $\Sigma_0$).
- **Deliverable:** Clean pre-registered `EVIDENCE` test orthogonal to full-curve RAR, directly separating Form B's universal acceleration scale from NFW mass-concentration scatter.

### 11. `QW8_SPARC_EXACT_VS_ALGEBRAIC` — Diagnosing Why Algebraic `0.0541` Beat Exact-Field `0.0560` (`2824c23764`)
- **Test:** `2824c23764` caught that the exact axisymmetric AQUAL solver (`0.0560/0.0558`) is slightly worse than the algebraic law (`0.0541/0.0537`) on the 3391 SPARC rows. Decompose the `0.002 dex` difference galaxy-by-galaxy by bulge fraction, disc scale-height $h_z/R_d$ (finite thickness vs razor-thin!), and ambient external field $g_{\rm ext}$ to isolate whether finite disc thickness or EFE closes the gap.

### 12. `QW8_EFE_CROSSMATCH_SPARC_HUD` — Direct Empirical Detection/Kill of Form B's External Field Effect
- **Combination:** Form B's nonlinear PDE (`S2b`) mandates an External Field Effect (EFE) that $\Lambda$CDM cannot mimic. Cross-match all 175 SPARC galaxies + 105 HCR1 HUDs + AGC 114905 against a 3D local-universe gravitational tidal field $g_{\rm ext}$ catalog (pre-registered blind split).
- **Deliverable:** Tests simultaneously (a) outer-rotation-curve drop in high-$g_{\rm ext}$ SPARC discs (smoking-gun empirical evidence for Form B!) and (b) how much of the `-0.185/-0.223 dex` HUD deficit (`G10c`) is genuine EFE!

### 13. `QW8_D10C_HUD_SYSTEMATICS` — Pre-Registered `D10c` Inclination, Distance & Drift Audit (AGC 114905 + 105 HUDs)
- **Test:** `IMPOSSIBILITY_SCOPE_2026_12_13` proved G10c's gate line is `"measured inclinations and distances"` (`D10c`), NOT SLACS. Run an honest Bayesian inclination ($i$) + distance ($D$) + gas asymmetric-drift posterior audit on AGC 114905 and the 105 HCR1 HUDs (reporting FRD1 separately), quantifying the exact systematic floor and the `D10c` precision needed to decide G10c.

### 14. `QW8_MW_TRIPLE_PROBE_JOIN` — Unified Milky Way Likelihood (`Gaia DR4` + `DESI DR2 III` + `G16 K_z`)
- **Combination:** Fuse all three Milky Way datasets (`G12` Gaia DR4 inner curve `5–25 kpc`, `DESI DR2 III` outer mass `M(<80 kpc) = 6.36±0.50e11` & $\gamma(20\text{–}80)=-2.10\pm 0.15$ where Form B hits $\chi^2/\text{dof}=0.26$, and `G16` vertical $K_z$ / pulsars) into one consistent baryonic MW model.
- **Deliverable:** Quantifies Form B's full `5–80 kpc` radial triumph alongside the exact vertical $z$-profile prediction for `D16/G16-P`.

### 15. `QW8_SLACS_GRADIENT_DEPOSITION` — Following `QW7_G10C_IMF_CEILING`'s `2.19% / 1.25%` Crossing
- **Test:** `QW7_G10C_IMF_CEILING` proved SLACS Salpeter is only `0.79 / 0.44` pts short (`30.21%/30.56%` vs `31.0%`) and a **`2.19% / 1.25%`** deposition-scale shift crosses `31.0%` (= `60.57%` Chabrier). Test realistic free-Sérsic $n$ and spectroscopically measured radial $\Upsilon_*(r)$ IMF gradients in SLACS ellipticals to see whether real stellar gradients shift the deposition scale by $\ge 2.2\%$ without breaking `G10a`/`G11c`.

### 16. `QW8_2026_2030_KILLPACK` — Frozen Multi-Survey Falsifier Table (JWST + Euclid + eROSITA + DR5 + ALT D15)
- **Combination:** Pre-register ONE frozen external prediction sheet (zero free knobs, both footings separate) covering: (a) **JWST/KMOS3D $z=1\text{–}3$ BTFR/RAR** ($a_0(3)/a_0(0)=0.60\text{–}0.74$ vs $\Lambda$CDM $1.00$ [$1.67\times$] and $cH$ $4.56$ [$7.46\times$]), (b) **Euclid isolated-galaxy weak lensing** (`G11c` out to $1\text{ Mpc}$, $\Delta\Sigma \propto 1/R$ vs NFW $1/R^2$), (c) **eROSITA/SZ `G13b/G13d` cluster gas & turnaround baryon census**, and (d) **Gaia DR5 wide-binary protocol** (`d<350 pc`, 10.5-yr `NSS=0`, $N \ge 35\text{k}$, $\sigma_b \le 0.023$) + legality check on today's **ALT-side `250–500 pc` shell-floor (`3.62–3.92 sigma`)**.

---

## Track 3 · Certifying Closure in Lean 4 — Theory + Empirical Ledger (Ideas 17–23)

*(Every Lean lane: `0 sorry`, strictly `[propext, Classical.choice, Quot.sound]`, content-failing twins, compiling controls, rebuilt from source on one clean `LEAN_PATH`.)*

### 17. `QW8_LEAN_EMPIRICAL_CERT` — Lean 4 Certification of the Entire Empirical Scoreboard & Gate Closure Logic
- **Objective:** Formalize `EmpiricalClosureCert.lean` certifying in exact rational arithmetic (`norm_num` / `decide`) every passing empirical margin from committed captures (`Cassini 2.74e7x`, `PPN`, `c_T <= 5.1e-32`, `slip <= 5.9e-15`, `alpha1=alpha2=0`, `SPARC 0.0540879 < 0.0660`, `MW LFL1 7.72/7.01`, `CMB Delta 0.0008`, `G6 L* 25 > 21.7/22.9`, `SLACS IMF identity 1-(1-0.310)/1.75 = 60.57%`, `G10c NOT-EXCLUDED`, `512-subset enumeration theorem`, and the exact `10 → 12 → 13 → 17` decision algebra of `CARLS_DECISION_PROPOSED` `D1/D2/D3`).
- **Payoff:** Zero hand-checked arithmetic anywhere in the empirical closure claim; mutation twins flip any single data bound and fail Lean compilation!

### 18. `QW8_LEAN_PREMISE_CLEANSE` — Zero-Vacuous-Premise Refactor of `TheoryOfGravity.certified`
- **Objective:** Fix `QW7_SYM_PREMISE_AUDIT` (`912ff6c7d7`) & `QW7_CERT_V2_AUDIT` (`752c449319`) cleanly: strip unused `(N2) SymmetriserExists`, `(N3)`, and `hshare`, incorporate `QW7D_K12_QSLOT`'s honest result, and enforce an **automated premise-relevance twin suite** proving every remaining premise is strictly required by the proof term (removing any single premise fails compilation).

### 19. `QW8_LEAN_WLAW_B4_PLUG` — Wire Already-Proved B4 Tube Lemma into `HIL1`/`FEQ1`/`BHW1`
- **Objective:** `QW6_LEAN_LAGRANGE` already proved the corrected B4 compact-support tube lemma on `Ioo (-1) 1`. Instantiate it directly into `HIL1.total_action_stationary`, `FEQ1.frw_field_equations`, `FEQ1.hole_total_stationary`, and `BHW1.wide_total_stationary` so field-equation stationarity holds natively on `SRA1.Wlaw` (eliminating `Continuous W` permanently!).

### 20. `QW8_LEAN_S2B_CACCIOPPOLI` — Unconditional Whole-Space `S2b` Existence & Uniqueness on $\mathbb{R}^3$
- **Objective:** Discharge `QW6_S2B_R3`'s final two defs (`TightOn` + `ExhaustionLimitInClass`): seed the flat-in-$R$ weight from `QW_MONKEY_LAB` **M3** ($B_R$, $R=2..64$), prove `TightOn` via annular Caccioppoli cutoff + Young's inequality on `Qfun`, and prove `DeepMONDDecay` via `QW6_S2B_R3.AB_mono` radial comparison barriers.

### 21. `QW8_LEAN_B6_B7_SWEEP` — Close Unfixed-Chart Slip (`B6`) & $\Lambda > 0$ Two-Patch Kruskal (`B7`)
- **Objective:** (a) `SlipUnfixed.lean`: derive unfixed-chart radial density in arbitrary gauge $(\delta\Phi,\delta\Psi)$ with baryon $p_{r,b}$ & $\Lambda r/4$ lensing half-sum directly in Lean (removing the last SymPy-only link in the spine); (b) `KruskalSdS.lean`: formalize the conformal-factor limit at $r_h, r_c$ + Gaussian-normal IFT + two-patch $\Lambda > 0$ Kruskal overlap diffeomorphism finishing `QW5_B7_LAMBDA`.

### 22. `QW8_LEAN_CANDIDATE_TEMPLATE` — Plug-In Lean Health & Limit Cert for Any Track-1 / `M0` Winner
- **Objective:** Build a clean modular Lean 4 certification contract (`CandidateActionCert.lean`) proving `c_T = c`, `slip = 0`, `alpha1=alpha2=0`, BBN $\Delta N_{\rm eff} = 0$, ghost/gradient health ($A>0, c_s^2\ge 0$), and exact Form-B SPARC reduction — ready to instantiate on whichever of Ideas #1–#5 or `QW_MONKEY_LAB` `M0` passes sealed 1/3 hold-out!

### 23. `QW8_LEAN_UNIFIED_CLOSURE` — The Single Master Theorem `ZimmermanGravityClosure.certified`
- **Objective:** Compose the cleansed **Theory Spine** (`151+` modules + Ideas #18–#22) AND the **Empirical Scoreboard Certificate** (`QW8_LEAN_EMPIRICAL_CERT` + `QW7_BOLTZ4_CLOSURE` + `QW7_RAR_EXACT_REPLICATION` + `QW8_JOINT_GALACTIC_LIKELIHOOD`) into ONE top-level Lean 4 theorem rebuilt from source on a clean `LEAN_PATH`, `0 sorry`, `[propext, Classical.choice, Quot.sound]`, 100% premise-relevant, all mutation twins caught!

---

## Track 4 · Final Decision Audit & Publication Closure (Ideas 24–25)

### 24. `QW8_G11B_AND_DECISION_AUDIT` — Repair `G11b` (`KO3`) + Machine-Audit `CARLS_DECISION_PROPOSED` (`D1/D2/D3`)
- **Objective:** (a) Repair `KO3`'s KiDS row 12/13 lensing stack instrument (known-answer synthetic injection-recovery $< 1\%$) to move **G11b** from `NOT DECIDED (NO POWER)` to a real graded verdict; (b) machine-verify the exact tally cascade of `CARLS_DECISION_PROPOSED` (`D1 → 11`, `D2 → 12`, `D3 → 13` on Newton-side D15) + pre-register `D13-B` (`G13a` independent shear) and `D16/G16-P` pipelines cleanly.

### 25. `QW8_ZENODO_V3_ARCHIVE` — One-Command Reproducible Closure & Publication Bundle
- **Objective:** Assemble a deterministic, one-command verification suite (`verify_closure.py`) bundling: (a) from-source Lean 4 build of `ZimmermanGravityClosure.certified` (Idea #23), (b) every pre-registered empirical evidence runner (`QW7_RAR_EVIDENCE`, `QW7_RAR_EXACT_REPLICATION`, `QW7_BOLTZ4_CLOSURE`, `QW8_JOINT_GALACTIC_LIKELIHOOD`, `QW8_SPARC_BTFR_SLOPE4`, `QW8_2026_2030_KILLPACK`), and (c) the reconciled closure monograph (`VICTORY_CASE` + `IMPOSSIBILITY_SCOPE` + `FINAL_CLOSURE` + `CARLS_DECISION_PROPOSED`), ready for Zenodo v3 release and peer review.

---

## Top 5 Immediate Picks (Highest Closure Leverage Right Now)
1. **`#2 QW8_CURVATURE_TRIGGERED_A0`** (ONLY untested single-invariant first-principles move that lifts clusters/SLACS/groups UP and pulls HUDs DOWN at the same time!).
2. **`#18 QW8_LEAN_PREMISE_CLEANSE` + `#19 QW8_LEAN_WLAW_B4_PLUG`** (immediately cleans the vacuous-premise stain from `QW6_MASTER_CERT` and genuinely drops `Continuous W`).
3. **`#8 QW8_JOINT_GALACTIC_LIKELIHOOD` + `#12 QW8_EFE_CROSSMATCH_SPARC_HUD`** (delivers flagship combined multi-probe empirical evidence + direct EFE test across SPARC & HUDs).
4. **`#17 QW8_LEAN_EMPIRICAL_CERT`** (certifies the entire empirical victory & decision algebra directly in Lean 4!).
5. **`#1 QW8_COLLISIONLESS_SCALAR_NFW` + `#4 QW8_QCD_TOPO_NONPROP_HEALTH`** (closes the last collisionless wave-infall and non-propagating topological DE first-principles doors!).

qwen_4_push wave 2026-12-13; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
