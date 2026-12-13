# 04 · 20 Non-Overlapping Lanes for `qwen4` (Post-13/17 Ceiling Update)

**Status sync (`3598aa54e3` → `10d271ee79`, 2026-12-12 17:34):**
- **Just landed:** `QW5_G8_SHAPE` (**NO-GO**, 0/672 pass — G2 has no pass route, D15 retirement only); `QW5_CLUSTER_U_DYN` (**NO-GO**, `alpha_req 0.75/0.60 > alpha_hold 0.15/0.30`, `f_need 1.84/2.03 > 1`, item I5 dead); `QW5_QCD_DE_JOIN` (**PARTIAL**, supplies $\rho_{\rm DE}(z)$ to $z=2$, misses $z=3$ by 0.0912 dex, $c_H = 0.021167/0.025580$); `FINAL_CHECK` (`S2B_MULTID` 150 thms + `B7_LAMBDA` 82 thms + `S2b.FormB` clean).
- **New ceiling:** **13/17** (13 PASS / 2 FAIL [`G10c`, `G13a`] / 1 ND [`G16`] / 1 RETIRED [`G2`]).
- **Already running (12 lanes — EXCLUDED from the 20 below to avoid duplication):** `QW5_LENS_Q2`, `QW5_WALLOFF2`, `QW5_TAU_DEFECT`, `QW5_STRONG_AUDIT`, `QW6_LAW_REGRADE`, `QW6_LEAN_LAGRANGE`, `QW6_G16_AXI2D`, `QW6_S2B_R3`, `QW6_PHANTOM_HEALTH`, `QW6_GATE_SCOPE`, `QW6_DR4_COMPANION`, `QW6_D15_PROTOCOL`.

Every lane below commits `FROZEN_CRITERIA.md` ALONE first, keeps footings separate (`9.3603e-11` / `1.1312e-10`), leaves `kappa=1/2`, `5.41`, `L*` FITTED, changes no gate word, and carries twins + controls + machine checker.

---

## Track A · Break the 13/17 Ceiling — Core Physics (Lanes 1–6)

### 1. `QW6_EPOCH_BBN_AUDIT` (Cosmology / `Epoch.lean` / G14)
- **Objective:** Audit `astra_63_push/gravity/Epoch.lean`'s exact stiff-fluid term $(KD/\mu)^2 a^{-6}$ at constant $\mu = 198/\text{Mpc}$ on both footings ($\Omega_{\rm stiff,0} \approx 6.81\times 10^{-14} \implies \rho_{\rm stiff}/\rho_{\rm rad} \approx 6.8\times 10^7$ at $z_{\rm BBN}=3\times 10^8$!) and derive the exact minimum evolution exponent $p_{\min}$ in $\mu_{\rm phys}(a) = \mu_0 a^{-p}$ compatible with BBN ($|\Delta N_{\rm eff}| < 0.1$) and CMB equality.
- **Kill / Done:** Confirm or refute the BBN blow-up to $10^{-12}$ precision; print exact $p_{\min}$ per footing.

### 2. `QW6_MADELUNG_CARRIER` (G10c + G13a + G0b outlet + G10a control)
- **Objective:** Test N1: unify $(\rho_c,\theta)$ into one complex condensate $\psi = \sqrt{\rho_c}e^{i\theta}$ with canonical amplitude-weighted stiffness $\mu_{\rm eff}^2(\rho_c) \propto \rho_c$ + relativistic $\partial_t\rho_c$ inertia, keeping $W(p)$ and $a_0$ **identical** (explicitly checked against `OSP2` / `sol61_push` first). Compute equilibrium + Jeans core $R_{\rm core}(\rho_c) \propto \rho_c^{-1/4}$ across SPARC (control), SLACS, HUDs/AGC 114905, and X-COP/G13a.
- **Kill:** SPARC rms $> 0.0660$ dex, any ghost/gradient instability in $|p|<1$, or HUD shift $< +0.15$ dex toward $-0.10$.

### 3. `QW6_SLACS_SERSIC_IMF` (G10c — SLACS half)
- **Objective:** Escape `QW5_MEMBER_VS_LENS`'s point-baryon $q_2=1$ / $c_4<0$ no-go by solving `F[C,Q]` (both constant-$\mu$ and N1 $\mu_{\rm eff}(\rho_c)$) on realistic extended **Sérsic/Hernquist** SLACS baryon profiles ($M_b(u)\sim \beta_3 u^3 \implies c_4 = 0$ identically!) with adiabatic contraction from $z_{\rm form}\sim 2\text{–}4$, graded against both Salpeter ($31.0\%$) and the IMF-shifted Chabrier identity ($1 - (1-0.310)/1.75 = 60.57\%$).
- **Kill:** Extended-baryon Salpeter $f_{\rm DM}(<R_E)$ stays $< 20\%$ on both footings, or adiabatic contraction breaks G10a/G11c.

### 4. `QW6_HUD_ENV_JEANS` (G10c — HUD / AGC 114905 half)
- **Objective:** Attack G10c's untouched $-0.322/-0.359$ dex HUD deficit by testing two distinct physical predictors on the 105 HCR1 HUDs + AGC 114905 (+ FRIDA 8-object control): (a) internal Jeans-barrier suppression via $v_{\rm esc}$ / central $\Sigma_0$ (hits isolated AGC 114905), and (b) Donor-Depletion Duality via distance to nearest $M_b > 10^{10.5}M_\odot$ group within 3 Mpc.
- **Kill:** Zero correlation with both $v_{\rm esc}/\Sigma_0$ and group proximity, or upper 95% endpoint stays below $-0.10$ dex.

### 5. `QW6_CLUSTER_FILAMENT_WHIM` (G13a — Post-`CLUSTER_U_DYN` Escape)
- **Objective:** `QW5_CLUSTER_U_DYN` killed all spherical, single-halo, fixed-$5.41 M_b$ U-shape routes (`f_need = 1.84/2.03 > 1`, `alpha_req > alpha_hold`). Test the three **non-spherical / open-budget** escapes for G13a (`G-OUT-M3` 1.42–3 Mpc): (a) prolate triaxiality + line-of-sight cosmic filament polarization (boosts projected outer shear without inflating spherical `X-COP` at $R_{500}$!), (b) outer-cluster WHIM + intracluster light (ICL) missing-baryon budget beyond $R_{500}$, and (c) N1 low-density outskirt $\mu_{\rm eff}(\rho_c)$ (note `CLUSTER_U_DYN` found held clusters want $\mu \sim 0.8/\text{Mpc}$, naturally approached at low outskirt $\rho_c$!).
- **Kill:** Jointly evaluate `G-OUT-M3` + all four binding keys (`X-COP`, `G-MID-b`, `G-OUT-all`, `G-MID-T1`); FAIL if no physically realistic triaxiality/WHIM/N1 profile puts `|Z| <= 2` while holding all 4 keys.

### 6. `QW6_BRAID_OUTLET` (G0b — Covariant Shift-Symmetric Lift + Energy Outlet)
- **Objective:** Implement N4's covariant shift-symmetric Horndeski-$G_3$ collapse-shear current $S_{\rm braid} = \int\sqrt{-g}\,\beta_{\rm tr}\rho_b(\Theta_{\rm clock}-\Theta_b)w^\mu\nabla_\mu\theta$ coupled to N1's hyperbolic carrier wave equation. Run 1D spherical collapse from turnaround; measure (a) charge delivered at $R_3$ vs `Q_req = 3.5583/4.4898 M_b`, (b) fraction of the $9.14\times 10^{51} / 1.27\times 10^{52}$ J binding energy radiated out by carrier waves, and (c) static regression zeros (G0a, G1, G3, G4, G5, G9).
- **Kill:** Shell-crossing terminates collapse before $Q_{\rm deliv} \ge Q_{\rm req}$, or $< 80\%$ of released energy radiates out (halo $\sigma_v$ disrupted).

---

## Track B · Donor Web, CMB Solver & Observational Tests (Lanes 7–11)

### 7. `QW6_DONOR_MAXFLOW` (G11a + Donor Web)
- **Objective:** Build the joint 3D cosmic-web **Max-Flow / Min-Cut** spatial allocation specified in `instructions_from_astra/05_GATE_CORRECTIONS.md`, respecting `Overlap.lean` (`0.6624` at $z=0.3$, `0.2718` at $z=0$), on a clustered 3D mock halo+void catalog at $z=0.3$ and $z=0$. Reproject actual donor withdrawals and recipients through the KiDS W1 lensing stack.
- **Kill:** Min-cut returns a deficient cut (unfundable) at realistic halo clustering, or reprojected W1 CENTRAL `chi^2 p < 0.01`.

### 8. `QW6_BOLTZ3_RECONCILE` (G14 — Delivered First-Principles CMB $C_\ell$)
- **Objective:** Fix `QW5_TC_SWITCH`'s diagnosed record-level factor-3 equation mismatch (`R9` in `QW5_RECORD_FIXES`) between the tight-coupling $l=0/l=1$ equations and the full Boltzmann hierarchy, upgrade $k$-quadrature beyond first order, and re-measure `C1`, `L3`, `K3`, `K-ISW` against CAMB.
- **Kill / Pass:** PASS if `C1 < 0.1`, `L3 corr > 0.98`, `K3 < 1e-3`, `K-ISW corr > 0.95` — upgrading **G14** from a content fit to a delivered Boltzmann solver.

### 9. `QW6_QCD_DE_Z_FORECAST` (High-$z$ $a_0(z)$ + Mid-$z$ Peak Back-Check)
- **Objective:** Build on `QW5_QCD_DE_JOIN` (`PARTIAL`, $c_H = 0.021167/0.025580$, non-monotone $+5.9\%$ peak at $z=0.5$, $a_0(3)/a_0(0)=0.597/0.627$ vs rival $4.56$): (a) compute a pre-registered JWST/KMOS3D/VLT high-$z$ BTFR/RAR ($z=1\text{–}3$) kill test separating Zimmerman ($0.60\text{–}0.74$) from $\Lambda$CDM ($1.00$) and $cH(z)$ ($4.56$); (b) check whether the $+2.9\%$ $a_0(z)$ peak at $z\approx 0.3\text{–}0.5$ shifts KiDS (`G11a`), SLACS (`G10c`), or clusters (`G13a`) by a non-negligible amount.
- **Done:** Frozen high-$z$ forecast table + exact $z\approx 0.3\text{–}0.5$ shift audit on both footings.

### 10. `QW6_G13BCD_DATA_AUDIT` (G13b, G13c, G13d — Data-Only Cluster Rows)
- **Objective:** Pre-register the exact external-data pipelines (before unblinding) for (a) hydrostatic-free WL+SZ masses for X-COP at $R_{500}$ (`G13b`, and check whether `CLUSTER_U_DYN`'s alternative gas-scale alt window `[0.511, 0.576]` survives!), (b) Bullet subcluster stripped-gas mass (`G13c`), and (c) group baryon census to turnaround (`G13d`, eROSITA/SZ+optical).
- **Done:** Frozen estimator + sensitivity floor for all three rows, plus exact `G13b` $\leftrightarrow$ `G13a` coupling check.

### 11. `QW6_G11B_INSTRUMENT_REPAIR` (G11b — KiDS Rows 12 & 13)
- **Objective:** Repair `KO3`'s broken KiDS row 12/13 lensing stack instrument; prove known-answer injection-recovery to $< 1\%$ accuracy on synthetic mocks before touching real row 12/13 data, then freeze the re-grade criteria.
- **Kill:** Injection-recovery bias $> 1\%$ or early-type 4.9 $s_{\rm tot}$ systematic unresolved.

---

## Track C · Lean 4 Gravity Certification Spine (Lanes 12–18)

*(Zero `sorry`, zero custom axioms, `#print axioms` strictly `[propext, Classical.choice, Quot.sound]`, content-failing twins + compiling controls on every lane.)*

### 12. `QW6_LEAN_WLAW_DOMAIN` (Spine B4 — Stationarity on `SRA1.Wlaw`)
- **Objective:** If not already closed inside `QW6_LEAN_LAGRANGE`, replace `Continuous W` with `ContinuousOn W (Set.Ioo (-1) 1)` + the compact-support tube lemma (`IsCompact.exists_isMinOn` on $1-|p(x)|$) across `FEQ1.frw_field_equations`, `HIL1.total_action_stationary`, `FEQ1.hole_total_stationary`, and `BHW1.wide_total_stationary`, instantiating directly on `SRA1.Wlaw`.
- **Done:** All 4 stationarity theorems compile directly on `SRA1.Wlaw` with zero `Continuous W` hypothesis.

### 13. `QW6_LEAN_B5_JREG` (Spine B5 `DRV1.scalar_healthy` + `QW5_J_FORM` Regularization)
- **Objective:** Formalize N1's 1-parameter regularized carrier curve $(\alpha(\delta), \varepsilon(\delta))$ in Lean: prove (a) $(\alpha(\delta), \varepsilon(\delta)) \in H = \{0<\alpha<2 \land (\varepsilon>0 \lor \varepsilon<-2/3)\}$ (closing **B5**!), (b) $\ker G_\delta = \{0\}$ and $H_\delta G_\delta = -I_4$ (escaping `QW5JF.no_definite_symmetriser_functional`!), and (c) run 60-digit precision check at `QW5_J_FORM`'s exact collapse corner (`s-hat* = 0.059993205664449906`) to see whether $\delta_u > 0$ stabilizes the interface mode ($\mathrm{Re}\,\hat s < 0$).
- **Kill:** Unstable $\mathrm{Re}\,\hat s > 0$ interface root persists for all $\delta_u > 0$ in $H$.

### 14. `QW6_LEAN_HORNDESKI_CT` (G4 $c_T = c$ + Shift-Symmetry Dipole + Static Zeros)
- **Objective:** Prove in Lean 4 that the completed covariant action $S_{\rm EH} + S_{G_2+G_3} + S_{\rm N1}$ has (a) tensor speed $c_T^2 = \mathcal{G}_T/\mathcal{F}_T = 1$ identically on arbitrary FRW/spherical backgrounds (G4), (b) exact $\theta \to \theta + c$ Noether dipole balance $\int \Sigma\,dV = 0$, and (c) exact vanishing of $S_{\rm braid}$ on all static/circular configurations (G0a, G1, G3, G5, G9).
- **Done:** All three theorems certified with standard axioms + mutation twin breaking $G_4 = \text{const}$ caught.

### 15. `QW6_LEAN_SLIP_B6` (Spine B6 — Unfixed-Chart Slip & Lensing Half-Sum)
- **Objective:** Replace SymPy-only unfixed-chart density with a Lean 4 proof from `HIL1`/`BHS1` in arbitrary radial gauge $ds^2 = -e^{2\Phi}dt^2 + e^{2\Psi}dr^2 + r^2 d\Omega^2$; lift static $A$-variation to compactly supported $(\delta\Phi,\delta\Psi)$; include baryon radial pressure $p_{r,b}$ and $\Lambda$; certify $\Psi_1 - \Phi_1 = 0$ and the lensing half-sum $\Phi' + \Lambda r/4$.
- **Done:** B6 closed end-to-end in Lean with zero SymPy-only gaps.

### 16. `QW6_LEAN_KRUSKAL_B7` (Spine B7 — S18 $\Lambda > 0$ Two-Patch Kruskal Atlas)
- **Objective:** Close the remaining open items of `QW5_B7_LAMBDA`: formalize in Lean (a) the exact conformal-factor limit at $r_h$ and $r_c$, (b) the Gaussian-normal / IFT coordinate step, and (c) the two-patch Kruskal–Szekeres atlas $(U_h,V_h)$ and $(U_c,V_c)$ with analytic overlap diffeomorphism on $(r_h, r_c)$ proving smooth clock extension across BOTH bifurcation spheres.
- **Done:** S18 / B7 closed unconditionally in Lean.

### 17. `QW6_LEAN_S14B_DECAY` (Spine B3 / S14b — Trace Residuals, Decay & Finite Speed)
- **Objective:** Close the remaining open items of `QW5_S14B_TRACE` (R1–R4: $W$-level inner-face Neumann trace, mixed-norm packaging) and `QW5_ELV1_FINISH` (galaxy local energy decay via `bulkG` Morawetz certificate + finite propagation speed via light-cone energy flux monotonicity $\frac{d}{dt}E(B_{R-ct}) \le 0$).
- **Done:** S14b closed end-to-end on $\mathbb{R}^3$ in Lean.

### 18. `QW6_LEAN_EPOCH_DONOR` (Lean Certs for Cosmology BBN & Cosmic-Web Max-Flow)
- **Objective:** Two compact Lean 4 certificates backing Lanes 1, 2, and 7: (a) `EpochMadelung.lean` extending `astra_63_push/gravity/Epoch.lean` to prove constant-$\mu$ BBN violation and N1 $a^{-3}$ dust-scaling survival; (b) `DonorWeb.lean` generalizing `Astra63.Overlap` from 2-host pairs to finite bipartite Max-Flow/Min-Cut feasibility certificates verifiable in $O(E)$ from Lane 7's output.
- **Done:** Both Lean modules compile cleanly with standard axioms and passing/failing twin certificates.

---

## Track D · Contingency & Master Closure Assembly (Lanes 19–20)

### 19. `QW6_G2_AMBIENT_RHOC` (Contingency ONLY if D15 Fires `SCREENED_EXCLUDED`)
- **Objective:** Do NOT run unless `QW6_DR4_COMPANION` / `QW6_D15_PROTOCOL` indicate nature rejects Newtonian wide binaries. Test the sole unclosed two-variable escape from `QW5_G8_SHAPE`'s `O2` no-go and `Class C_M`'s `0.0144` gap: ambient carrier-density screening $L_{\rm eff}(\rho_c)$ (MW disc $\rho_c$ at $R_\odot=8$ kpc is $\sim 120\times$ higher than outer GCs at $R_{\rm GC}\approx 87$ kpc!) + galactic background polarization anisotropy, with sharp inner-GC ($R_{\rm GC} < 5$ kpc) falsifier.
- **Kill:** Breaks G1/G3/G6/G8/SFR1, or fails to beat inner-GC velocity dispersion limits.

### 20. `QW6_LEAN_MASTER_CERT` + `QW6_PACKAGE_V2` (Final Lean Spine & Re-Evaluated Gate Ceiling)
- **Objective:** Capstone lane once Tracks A–C report:
  1. Assemble `MasterGravityCert.lean` composing `QW6_LEAN_LAGRANGE`, `QW6_S2B_R3`, `QW6_PHANTOM_HEALTH`, and Lanes 12–18 into ONE top-level theorem `TheoryOfGravity.certified` (`ActionStationaryOnWlaw ∧ GhostAndGradientHealthy ∧ StaticGalaxyWellPosed ∧ MovingContinuationUnconditional ∧ CosmologyAndBHRegular`), audited with `#print axioms` strictly standard, 0 `sorry`, and mutation twins.
  2. Re-run the exhaustive `QW5_PACKAGE` combination engine (`QW6_PACKAGE_V2`) incorporating every passing Wave-6 mechanism (`QW6_LAW_REGRADE`, `QW6_G16_AXI2D`, `QW6_MADELUNG_CARRIER`, `QW6_SLACS_SERSIC_IMF`, `QW6_HUD_ENV_JEANS`, `QW6_CLUSTER_FILAMENT_WHIM`, `QW6_BRAID_OUTLET`, `QW6_DONOR_MAXFLOW`, `QW6_BOLTZ3_RECONCILE`, `QW6_DR4_COMPANION`) to compute the new witnessed & reachable gate ceiling.
- **Done:** Certified master Lean build + machine-checked new gate tally (honest PASS/FAIL/NO-GO per row, both footings separate).
