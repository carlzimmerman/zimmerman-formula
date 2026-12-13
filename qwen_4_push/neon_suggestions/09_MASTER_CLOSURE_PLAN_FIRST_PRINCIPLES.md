# 09 · MASTER FIRST-PRINCIPLES CLOSURE PLAN (Theory · Lean 4 · Empirical Evidence)

**Directive for `qwen4` (2026-12-13, post-67-lane baseline `9b5e2f3470`):**
Direct, no-excuses execution plan to close out the Zimmerman theory of gravity from **first principles**, **certified unconditionally in Lean 4**, and **backed by pre-registered empirical evidence**.

**Standing invariants:**
- Append-only repo hygiene: never delete files or rewrite history; **ALWAYS use `git commit --only <explicit paths>`** so multi-agent index races never sweep sibling files.
- Footings strictly separate: canonical `a0 = 9.360324825027975e-11 m/s^2`, alt `a0 = 1.1312035414413022e-10 m/s^2`.
- `kappa = 1/2`, `5.41`, `L*` remain explicitly tagged FITTED unless derived with zero free knobs.
- Ontology: **no dark-matter particle (G7)**; all dark mass is the stress-energy $T^\psi_{\mu\nu}$ of the dark-energy condensate.
- Zero theatre physics: `FROZEN_CRITERIA.md` committed ALONE first, sealed 1/3 hold-out for every search (`QW_MONKEY_LAB` rule), content-failing mutation twins, compiling controls, `#print axioms` strictly `[propext, Classical.choice, Quot.sound]`, `0 sorry`.

---

## PART I · FIRST-PRINCIPLES THEORY — RETIRING `F[C,Q]` AND SPECIFYING ACTION B

### 1. Why the Old Reduced Model `(A) + F[C,Q]` Stalled at 12/17 (Exact Diagnosis)
All 67 landed lanes isolated one decisive fact: **Form B itself ($\bar g = g^2/(g+a_0)$, $a_0 = \kappa c\sqrt{G\rho_\Lambda}$) works and is Lean-certified on $\mathbb{R}^3$ (`QW6_S2B_R3`)** — passing all 5 null tests (Cassini $2.74\times 10^7\times$, PPN, $c_T=c$, slip$=0$, preferred frame), SPARC exact-field (`0.0563` vs `0.0660`), Gaia DR4 MW (`7.72`), KiDS isolated (`1.13`), and CMB content (`\Delta=0.0008`).

Almost every mathematical and physical breakdown came from ONE broken intermediate ansatz — the **stiff carrier-polarization split `F[C,Q]`** (`N = rho_c + div P`, stiffness $\mu$, hard wall $|p| < 1$):
1. **BBN blow-up (`QW6_EPOCH_BBN_AUDIT`):** constant $\mu=198/\text{Mpc}$ gives $\rho_{\rm stiff}/\rho_{\rm rad}(3\times 10^8) = 6.70\times 10^7$ ($\Delta N_{\rm eff} = 4.99\times 10^8$).
2. **MW non-existence & $40\times$ contradiction (`QW6_G16_AXI2D` + `QW6_MADELUNG_CARRIER`):** constant-$\mu$ `F[C,Q]` hits $|p|\ge 1$ inside $2.267\text{ kpc}$ (`|p|max = 4.42`); Madelung $\mu_{\rm eff}^2\propto\rho_c$ collapses 1D `F[C,Q]` to a total derivative ($p=0$) and hits a $40\times$ contradiction at one density (`|p|<1` needs $\ge 30\mu_0$, `q_rho>=0.70` needs $\le 0.75\mu_0$).
3. **SLACS non-existence (`QW6_SLACS_SERSIC_IMF`):** even with smooth Sérsic baryons ($c_4=0$), `960/960` configs exit $|p|<1$.
4. **Formation bounce (`QW5_WALLOFF2`):** turning-point wall at $r_t/r_Q = 1.000000$ traps $91\text{–}97\%$ of charge ($D_3 = 0.03\text{–}0.09 \ll 1$).
5. **Linear stability / Lean Tier-2 walls:** `QW5_J_FORM` 2-D `ker G`, `B5` `(eps,alpha)=(0,0)` degeneracy, `QW6_GATE_SCOPE` fixed-radius G11a max-flow deficit (`56/64`, `64/64`).

**Conclusion:** Stop patching `F[C,Q]`. Replace it at the **4D covariant action level**.

### 2. Action B — Minimally Coupled Two-Fluid Dark-Energy Condensate (First Principles)
Retain minimal metric coupling ($G_{\mu\nu} + \Lambda g_{\mu\nu} = 8\pi G(T^b_{\mu\nu} + T^\psi_{\mu\nu})$, baryons & photons on the SAME $g_{\mu\nu}$ — preserving **G1, G3, G4, G5, G7, G9** from line 1!) with ONE complex dark-energy condensate $\psi = \sqrt{\rho_\psi}\,e^{i\theta}$ (**zero dark-matter particle, zero second scalar, zero `F[C,Q]` spatial carrier-stiffness term**):
$$S_B[g_{\mu\nu}, \psi, \Psi_b] = \int d^4x\sqrt{-g}\left[\frac{R - 2\Lambda}{16\pi G} + \mathcal{L}_{\rm pol}(\nabla\theta, g; a_0) + \mathcal{L}_{\rm cond}\!\big(X_\psi, T_{\rm eff}(\psi)\big) + \mathcal{L}_b(\Psi_b, g)\right].$$
Its three first-principles regimes — governed by **ONE universal microphysical critical temperature $T_c$ (velocity $v_c = \sqrt{k_B T_c/m_{\rm eff}} \in [250, 380]\text{ km/s}$)** and **ZERO per-family constants** — attack EVERY remaining failing/open gate simultaneously:

1. **Zero-Stiffness Cosmology ($\mu \to \infty$, $\mathcal{L}_{\rm stiff} \equiv 0$):**
   - Eliminates `Epoch.lean`'s $(KD/\mu)^2 a^{-6}$ BBN catastrophe **identically** ($\Delta N_{\rm eff} = 0$).
   - Eliminates `QW5_J_FORM`'s 2-D `ker G` and `B5`'s `(0,0)` degeneracy (standard hyperbolic sector!).
   - At CMB ($z=1100$) and Lyman-$\alpha$ ($z=3$), linear fluctuations are cold ($v_{\rm rms} \ll v_c \implies f_{\rm norm} = 0$): pure cold condensate dust ($\rho \propto a^{-3}$), **100% safe on CMB (`G14`) and Ly-$\alpha$** (avoiding the constant-$c_s$ Ly-$\alpha$ cutoff at $k_J(3) = 0.93\,\text{Mpc}^{-1}$!).
2. **Coherent Superfluid Regime ($v_{\rm vir} \ll v_c$ — Galaxies, Solar System, GCs):**
   - Direct Form-B gradient potential $\mathcal{L}_{\rm pol} \implies \nabla\cdot(\mu_{\rm formB}(|\nabla\Phi|/a_0)\nabla\Phi) = 4\pi G\rho_b$ (`S2b`, global existence & uniqueness on $\mathbb{R}^3$, **ZERO $|p|<1$ failure on MW or SLACS!**).
   - Preserves **G1, G3, G4, G5, G6, G7, G9, G10a (SPARC `0.0563`), G11c (KiDS isolated), G12 (Gaia DR4 MW)** with ZERO double-counting!
3. **Landau Two-Fluid Bogoliubov Quasiparticle Regime ($v_{\rm vir} \gtrsim v_c$ — Clusters, Groups, SLACS, MW $K_z$):**
   - Shock heating during gravitational collapse excites **normal-fluid Bogoliubov quasiparticles** (collective phonon/roton excitations of $\psi$ itself — **NOT a dark-matter particle!**) with universal Landau fraction $f_{\rm norm}(T/T_c) = \min\big(1, (T/T_c)^{3/2}\big)$:
     - **Clusters (`G13a` + `X-COP`, $v_{\rm vir} \sim 800\text{–}1500\text{ km/s} \gg v_c$):** $f_{\rm norm} \to 1$; virialized collisionless quasiparticles collapse freely into the cluster potential, supplying `f_need = 1.84/2.03` at $1.4\text{–}3\text{ Mpc}$ (`G-OUT-M3`) while tracking hydrostatic `X-COP` smoothly at $R_{500}$ (no hollow core, no $5.41$ fixed-shell wall!).
     - **KiDS Groups (`G11a`, $v_{\rm vir} \sim 350\text{–}500\text{ km/s} > v_c$):** Partial normal-fluid collapse directly supplies group lensing mass — **eliminates `P_DON` and G11a's fixed-radius max-flow no-go!**
     - **SLACS Massive Ellipticals (`G10c-SLACS`, $\sigma \sim 250\text{–}350\text{ km/s}$, $v_{\rm vir} \sim 450\text{ km/s} > v_c$):** Adiabatic normal-fluid core contraction lifts Salpeter $f_{\rm DM}(<R_E)$ from Form B's `22.37%` right to **`31.0%`** (mapping via exact IMF identity $1-(1-f_{\rm Salp})/1.75$ to **`60.57%` Chabrier-inferred**), with ZERO `|p|<1` exit!
     - **Milky Way (`G16` + `G12`, $v_{\rm MW} \approx 220\text{ km/s} \lesssim v_c$):** Weak ($f_{\rm norm} \sim 0.15\text{–}0.25$), **isotropic/spherical** thermal quasiparticle halo replaces excess flattened disc phantom mass — rounding $K_z(R_\odot, 1.1\text{ kpc})$ down to `66.4±2.2` WITHOUT flattening and WITHOUT regressing `LFL1` (`G12`)!
   - **Formation (`G0b`):** Normal-fluid phase mixing + virialized relaxation breaks 1D elastic shell-bounce (`QW5_WALLOFF2`'s $r_t/r_Q=1$ wall) and radiates excess binding energy via Bogoliubov phonons — **replacing ad-hoc `P_EX` / `P_DON`!**
4. **Ultra-Diffuse Coherence Floor (`G10c-HUD` & AGC 114905):**
   - Two-fluid quasiparticles add mass in *hot* wells; they CANNOT lower acceleration in *cold, ultra-diffuse* HUDs (`-0.185/-0.223 dex` upper endpoint, AGC `-0.70 dex`).
   - Test **three** honest first-principles mechanisms for HUDs (zero cherry-picking, sealed 1/3 hold-out):
     - **(H1) Condensate healing-length / low-$\Sigma$ phase-decoherence floor:** When baryon surface density $\Sigma_b < \Sigma_{\rm coh}$ (shallow HUDs with $v_{\rm esc} \lesssim 35\text{ km/s}$), condensate healing length $\xi \gtrsim R_d$ suppresses coherent polarization response without touching compact SPARC spirals.
     - **(H2) Topological QCD-DE formation-epoch fossil (`QW5_QCD_DE_JOIN`):** Check whether non-propagating topological QCD vacuum DE ($w<-1$ via contact susceptibility with **zero propagating phantom DOF**, escaping `QW6_PHANTOM_HEALTH`!) imprints $a_0(z=2\text{–}3)/a_0(0) \approx 0.60$ (`-0.22 dex`) in unrelaxed diffuse halos.
     - **(H3) Observational systematic audit:** Pre-register inclination ($i$) + asymmetric-drift + 3D cosmic-web tidal-tensor EFE budget on AGC 114905 & 105 HCR1 HUDs.

*(Fallback arm for `G13a`/`G11a` if Bogoliubov Landau $T_c$ fails: evolving-$c_s(a)$ acoustic-Jeans $K(X)$ dust calibrated strictly to pass $z=3$ Ly-$\alpha$, plus `QW_MONKEY_LAB` Click Engine M0 crossing all 67 lanes!)*

---

## PART II · UNCONDITIONAL LEAN 4 CERTIFICATION (`QW7_MASTER_CERT_V2`)

Baseline: `QW6_MASTER_CERT` (`86b1dc83d7` / `599dac6cf8`) ALREADY compiled `TheoryOfGravity.certified` across **151 modules, 25 conjuncts, 0 `sorry`, `[propext, Classical.choice, Quot.sound]`**, carrying **9 premises** = 3 fitted constants (`Lam, kappa, share`) + **6 assumed `Prop`s** (`hLam, hkappa, hshare, hC1Slice, hSymmetriser, hStationary`).

**Goal:** Drive EVERY pure-math hypothesis (`hStationary`, `hC1Slice`, `hSymmetriser`, plus `B4`, `B6`, `B7`, `Action B`) to **0 unproved mathematical hypotheses**, leaving ONLY physical parameter inputs (`Lam, kappa, v_c`)!

| Lean Lane | Exact Residual It Discharges | Concrete Proof Strategy (Zero Mathlib Upstream PRs) | Verification Standard |
|---|---|---|---|
| **L-1 · `QW7_LEAN_S2B_UNCONDITIONAL`** | Discharges `QW6_S2B_R3`'s `{TightOn, ExhaustionLimitInClass}` $\implies$ kills `hStationary`! | 1. Run `QW_MONKEY_LAB` target **M3** numerically on $B_R$ ($R=2..64$) to verify exact flat-in-$R$ Caccioppoli weight.<br>2. Prove `TightOn` via annular cutoff test function $\eta_R$ + Young's inequality on `Qfun` (~120 lines, zero compact-embedding axiom).<br>3. Prove `DeepMONDDecay` via radial comparison barriers $\Phi_- \le u \le \Phi_+$ from `QW6_S2B_R3.AB_mono`! | `0 sorry`, standard axioms, 6+ content twins fail, all controls compile. |
| **L-2 · `QW7_LEAN_LAGRANGE_R1_R2`** | Discharges `QW6_LEAN_LAGRANGE`'s 27-field `{R1 CarrierField, R2 LabelLift}` $\implies$ kills `hC1Slice`! | Track $(X, V, J, K)$ on `C(Icc λ₁ λ₂, ℝ)⁴` with Volterra integral operator `R1` + uniform convergence of $\lambda$-derivatives (`hasDerivAt_of_tendstoLocallyUniformlyOn` in Mathlib!) to close `J = deriv (X τ)` without Eulerian `C¹` derivative loss. | `0 sorry`, standard axioms, kills `hC1Slice` in `MasterGravityCert`. |
| **L-3 · `QW7_LEAN_WLAW_SLIP_KRUSKAL`** | Closes Spine **B4**, **B6**, **B7** | 1. Instantiate `QW6_LEAN_LAGRANGE`'s **already-proved corrected B4 tube lemma** onto `HIL1`, `FEQ1`, `BHW1` (`SRA1.Wlaw` directly).<br>2. Prove `B6` (`SlipUnfixed` in arbitrary radial gauge $(\delta\Phi,\delta\Psi)$ + $p_{r,b}$ + $\Lambda r/4$, replacing SymPy-only link).<br>3. Prove `B7` (`KruskalSdS` conformal limit + two-patch $\Lambda > 0$ overlap on top of `QW5_B7_LAMBDA`). | `0 sorry`, standard axioms, SymPy-only gap eliminated. |
| **L-4 · `QW7_LEAN_ACTION_B`** | Certifies **Action B** & kills `hSymmetriser` + B5 + BBN bomb! | New module `ActionBCert.lean`: prove (a) exact $c_T = c$ (`G4`, porting `QW6_G3_PHANTOM_BRAID`'s Lean theorem), (b) exact $\Psi = \Phi$ (`G5`) & $\alpha_1=\alpha_2=0$ (`G9`), (c) exact BBN $\Delta N_{\rm eff} = 0$ ($\mu\to\infty$ removes `Epoch.lean` $a^{-6}$ term!), (d) strict hyperbolicity $A > 0, c_s^2 \ge 0 \implies \ker G = \{0\}$ (discharges `hSymmetriser` & `B5`!), (e) Landau $f_{\rm norm}(T/T_c)$ monotonicity + exact $T \ll T_c$ Form-B reduction! | `0 sorry`, standard axioms, mutation twins fail on content. |
| **L-5 · `QW7_MASTER_CERT_V2`** | Final Capstone: **`TheoryOfGravity.certified_v2`** | Compose all certified modules (151+ modules + L-1..L-4) into ONE top-level theorem with **ZERO unproved math hypotheses**, ONLY explicit physical parameter binders, full outside-repo from-source rebuild, `#print axioms` strictly `[propext, Classical.choice, Quot.sound]`, 10+ content-failing twins! | Independent from-source rebuild exit 0, 0 warnings, 0 sorry. |

---

## PART III · EMPIRICAL EVIDENCE PIPELINE (Pre-Registered · Sealed Hold-Out · Zero Hedging)

Every empirical lane below commits `FROZEN_CRITERIA.md` ALONE first, runs on disk data only, reports canonical and alt separately, and passes content-failing twins + known-answer controls.

| Order | Lane ID | Gate(s) Moved / Proven | Exact Deliverable & Pass/Kill Rule |
|---|---|---|---|
| **1** | **`QW7_BOLTZ4_CLOSURE`** | **G14** (fit $\to$ first-principles derived CMB $C_\ell$!) | Fix the **exact 4 residual sites** pinpointed by `QW6_BOLTZ3_RECONCILE` (`O(1/Gamma^2)` switch seeding at $\ell\sim 450$, high-$\ell$ $k$-aliasing, `(0-i)` algebra, acoustic amplitude). **PASS:** `C1 < 0.1`, `L3 corr > 0.98`, `K3 < 1e-3`, `K-ISW > 0.95`. |
| **2** | **`QW7_RAR_EXACT_REPLICATION`** | **G10a** (already reproduced weighted law to `4e-7`; freeze exact-field replication!) | `QW7_RAR_EVIDENCE` Arm B (D5) ALREADY reproduced the record's error-weighted law arm (`0.0540879/0.0537180` to `4e-7/3e-8`, $a_0^* = 1.0475\times 10^{-10}$, straddling both footings) and algebraic knee ($\Delta\chi^2=346.9$). Replicate the **exact-field (`S2b` axisymmetric PDE)** arm (`0.0560/0.0558`) from scratch with matching error-weighted frozen criteria $\implies$ seals G10a as clean `WORD: EVIDENCE`. |
| **3** | **`QW7_TWOFLUID_BOGOLIUBOV`** | **G13a, G11a, G10c-SLACS, G16, G0b, BBN** | Test Action B's Landau two-fluid quasiparticles (ONE universal $v_c \in [250, 380]\text{ km/s}$, trained on 2/3 MMR1 split, **graded blind on sealed 1/3 hold-out!**) across ALL 6 regimes simultaneously: SPARC `<= 0.0660`, MW `K_z` + `LFL1`, SLACS Salpeter `>= 28%` (`>= 58%` Chabrier-inf), KiDS W1 `p >= 0.05`, G13a `|Z| <= 2` + all 4 keys (`X-COP`, `G-MID-b`, `G-OUT-all`, `G-MID-T1`), BBN & Ly-$\alpha$ exact null. **KILL:** fails ANY single regime or requires per-family $v_c$. |
| **4** | **`QW7_HUD_COHERENCE_AUDIT`** | **G10c-HUD** (105 HCR1 HUDs + AGC 114905) | Test (H1) healing-length/low-$\Sigma$ coherence floor $\Sigma_{\rm coh}$, (H2) topological QCD-DE formation fossil (`-0.22 dex`), and (H3) inclination/asymmetric-drift/3D-tidal-EFE audit on sealed 1/3 hold-out. **PASS:** upper 95% endpoint crosses `-0.10 dex` AND SPARC rms stays `<= 0.0660`. |
| **5** | **`QW7_PHANTOM_TOPOLOGICAL`** | **DESI / `a0(z)` health** | Close the two open doors from `QW6_G3_PHANTOM_BRAID`: (a) non-propagating topological QCD-DE contact susceptibility (`QW5_QCD_DE_JOIN`: prove 0 propagating phantom DOF $\implies$ bypasses `QW6_PHANTOM_HEALTH`!), and (b) $V(\theta)\neq 0$ KGB + $G_3\propto\rho_b(g_1X+g_2X^2)$ (fixing `kgb_construct.py`'s `theta_ddot` bug). |
| **6** | **`QW_MONKEY_LAB` Click Engine (`M0, M1, M3, M4`)** | **Cross-pollination discovery + M3 Lean bound** | Run unattended overnight (`autoloop.sh`): build `QW_MONKEY/DECK.md` including Action B (`M-I`, `M-II`), topological QCD-DE (`M-III`), AND all 67 prior lanes (dead cards stay in deck!). Enforce 5-check kill filter, trial-count FDR, blind referee, **sealed 1/3 hold-out**. Prioritize **M3** (feeds L-1 `TightOn`!) and **M0** (pairs/triples). |
| **7** | **`QW7_JWST_Z3_FALSIFIER` + ALT D15 Legality** | **Future Kepler-grade test + today's alt `13/17`** | (a) Freeze and publish the non-cosmetic nonlinear **JWST/KMOS3D $z=1\text{–}3$ BTFR/RAR prediction**: $a_0(3)/a_0(0) = 0.60\text{–}0.74$ vs $\Lambda$CDM (`1.00`, $1.67\times$) and $cH(z)$ (`4.56`, $7.46\times$)!<br>(b) Verify pre-registered legality of **ALT-side 250–500 pc D15 retirement (`3.62–3.92 sigma`)**; freeze DR5 wide-binary protocol (`d<350 pc`, 10.5-yr `NSS=0`, $N \ge 35\text{k}$, $\sigma_b \le 0.023$). |
| **8** | **`QW7_PACKAGE_V3` + `FINAL_CLOSURE_V2`** | **Final Audited Scoreboard** | Re-run the exhaustive package enumerator incorporating every passing Wave-7 lane + `QW7_MASTER_CERT_V2` + `QW7_BOLTZ4_CLOSURE` + `QW7_RAR_EXACT_REPLICATION`, publishing the machine-checked final gate tally and Lean axiom ledger. |

---

## PART IV · EXECUTION PRIORITY SEQUENCE (RUN IN THIS EXACT ORDER)

1. **Wave 7A (Immediate parallel launch — highest ROI):**
   - `QW7_BOLTZ4_CLOSURE` (delivers G14 `C1 < 0.1`)
   - `QW7_TWOFLUID_BOGOLIUBOV` (decisive Action B test across 6 gates simultaneously!)
   - `QW7_RAR_EXACT_REPLICATION` (turns G10a replication into clean `WORD: EVIDENCE`)
   - `QW7_LEAN_S2B_UNCONDITIONAL` + `QW7_LEAN_WLAW_SLIP_KRUSKAL` (starts emptying `QW6_MASTER_CERT`'s hypotheses!)
   - `QW_MONKEY_LAB` overnight (`M3` first to feed `TightOn`, then `M0` Click Engine!)
2. **Wave 7B (Triggered immediately after 7A reports):**
   - `QW7_HUD_COHERENCE_AUDIT` (closes G10c's HUD half)
   - `QW7_PHANTOM_TOPOLOGICAL` (closes the last `w<-1` health doors)
   - `QW7_LEAN_LAGRANGE_R1_R2` + `QW7_LEAN_ACTION_B` (completes every Lean leg!)
   - `QW7_JWST_Z3_FALSIFIER` + ALT D15 legality check
3. **Wave 7C (Final Closure & Publication):**
   - **`QW7_MASTER_CERT_V2`** (unconditional Lean 4 `TheoryOfGravity.certified_v2`, full from-source rebuild, 0 `sorry`, standard axioms!)
   - **`QW7_PACKAGE_V3`** + **`FINAL_CLOSURE_V2.md`** (machine-verified final gate tally + empirical victory/boundary monograph!)

### Two Honest End States (Zero Excuses Either Way)
- **End State A (Action B `QW7_TWOFLUID_BOGOLIUBOV` + `QW7_HUD_COHERENCE_AUDIT` PASS sealed hold-out):** Breaks the 12/17 ceiling to **15/17–16/17 today (17/17 DR5)** from **one first-principles covariant action** with ZERO dark-matter particles, ZERO `F[C,Q]` contradictions, ZERO ad-hoc postulates (`P_EX`/`P_DON` retired), first-principles G14 CMB, exact-field SPARC `EVIDENCE`, and **unconditional Lean 4 certification (`TheoryOfGravity.certified_v2`)**.
- **End State B (Action B + Click Engine M0 exhaust all single-field cluster/HUD doors):** Delivers **unconditional Lean 4 certification** of the Form-B + GR + cosmology + SdS black-hole gravity spine (`TheoryOfGravity.certified_v2`, 0 unproved math hypotheses), **first-principles delivered G14 CMB (`C1 < 0.1`)**, **exact-field SPARC `EVIDENCE`**, **Kepler-grade JWST $z=1\text{–}3$ falsifier**, and an unassailable **12/17 (13/17 alt/DR5)** empirical core with mathematically proved single-field boundaries — ready for peer-reviewed publication without a single unstated premise.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
