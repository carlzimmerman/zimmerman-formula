# 05 · Best Next Lanes Only — Post-12/17 Update (8 Picks for `qwen4`)

**Sync (`10d271ee79` → `877c5cab07`, 2026-12-12 18:39):**
- **Landed:**
  - `QW6_EPOCH_BBN_AUDIT` → **BBN blow-up CONFIRMED** for constant $\mu = 198/\text{Mpc}$; exact $p_{\min}$ & dust exponent $p=3/2$ ($\mu_{\rm eff}^2 \propto \rho_c$) recorded.
  - `QW6_G16_AXI2D` → **FAIL**, with two decisive findings: (i) 2D carrier low-pass **FIXED $K_z(R_\odot,1.1)$ to `68.68/69.63` vs `66.4±2.2` (`1.04/1.47` errors vs `2.0/3.9` exact field)** and kept $M(<80\text{ kpc})$ intact; (ii) **constant-$\mu$ `F[C,Q]` itself is INADMISSIBLE on the MW** (`|p|>=1` inside `2.267 kpc`, 2D `|p|max = 4.42`), smearing $V_c(R_\odot)$ down to `196.5/199.1 km/s` (G12) and missing `q_rho >= 0.70` by `0.03` (`0.668/0.664`).
  - `QW6_DR4_COMPANION` + `QW6_D15_PROTOCOL` → **NOT BREAKABLE / NOT REACHABLE on DR4** (common-mode multiplicity, `sigma_b = 0.0629/0.0572`, needs DR5 $N \ge 30\text{k–}40\text{k}$; alt 250–500 pc floor stays live). **Today's ceiling = 12/17** (`13/17` DR5-conditional).
  - `QW6_GATE_SCOPE` → G10c deficits verified (`0.185/0.223` endpoints); **G11a max-flow NO-GO** on unclustered catalogs (`56/64` fail at $z=0.3$, `64/64` at $z=0$, min-cut `952 / 7000 Mpc^3`).
  - `QW6_PHANTOM_HEALTH` → **NO-GO**: no UV cutoff bounds $w < -1$ barotropic/$K(X)$ gradient instability ($c_s^2 < 0$).
  - `QW6_LAW_REGRADE` → Canonical `10/4/2/1` beats QUAD (`9/5/2/1` can, G12 crosses `-9.094`).
  - `QW6_EARLY_UNIVERSE` → **COSMETIC** (`0.14%` separation in linear $f\sigma_8$); drop linear growth, move to nonlinear high-$z$ RC.
  - `QW5_STRONG_AUDIT` + `MASTER_CARD` → Honest claim audit pinned; `>= 700` Lean theorems, 0 non-standard axioms.
- **Already running (EXCLUDED below):** `QW6_MASTER_CERT`, `QW6_SLACS_SERSIC_IMF`, `QW6_CLUSTER_FILAMENT_WHIM`, `QW6_BOLTZ3_RECONCILE`, `QW6_LEAN_LAGRANGE`, `QW6_S2B_R3`, plus Wave-5 tail (`QW5_LENS_Q2`, `QW5_WALLOFF2`, `QW5_TAU_DEFECT`).

---

## Top 8 Best Lanes for `qwen4` (Pick Up in Exact Order)

### 1. `QW6_MADELUNG_CARRIER` — **HIGHEST ROI IN THE REPO** (Fixes BBN + MW Inadmissibility + G16/G12 + G10c HUDs)
- **Why now:** `QW6_EPOCH_BBN_AUDIT` AND `QW6_G16_AXI2D` just killed constant $\mu = 198/\text{Mpc}$ for the **exact same reason**: constant $\mu$ is too small at high $\rho_c$ (blows up BBN at $z=3\times 10^8$; hits $|p|\ge 1$ inside $r<2.267\text{ kpc}$ in the MW and smears $V_c(R_\odot)$ down to $196.5\text{ km/s}$), even though 2D low-pass *already cured $K_z$*!
- **Exact test:** Replace constant $\mu^2$ with amplitude-weighted Madelung stiffness $\mu_{\rm eff}^2(\rho_c) = \mu_0^2 (\rho_c/\rho_*)$ (from ONE complex field $\psi = \sqrt{\rho_c}e^{i\theta}$, $p=3/2$ dust scaling; $W(p)$ and $a_0$ **untouched**; verify non-overlap with `OSP2` first). Run:
  1. **MW 2D `(R,z)` re-test (`G16` + `G12`):** Check whether higher inner-MW $\mu_{\rm eff}$ restores admissibility (`|p| < 1` everywhere!), recovers $V_c(R_\odot) \approx 220\text{ km/s}$ (`LFL1` PASS), keeps $K_z(R_\odot,1.1) \approx 66\text{–}70$, and lifts $q_\rho \ge 0.70$.
  2. **SPARC control (`G10a`) + HUDs/AGC 114905 (`G10c`):** Check whether low-$\rho_c$ HUDs acquire a large Jeans core ($R_{\rm core} \propto \rho_c^{-1/4}$) lifting $\Delta_{\rm HUD}$ toward $-0.10$ dex while keeping SPARC rms $\le 0.0660$ dex.
- **Kill:** `|p| >= 1` persists on MW, G12 still regresses, SPARC rms $> 0.0660$, or ghost/gradient instability in $|p| < 1$.

### 2. `QW6_G3_PHANTOM_BRAID` — **Cures `QW6_PHANTOM_HEALTH` NO-GO + Covariantizes G0b + Proves $c_T = c$**
- **Why now:** `QW6_PHANTOM_HEALTH` killed barotropic/$K(X)$ phantom DE ($w<-1 \implies c_s^2 < 0$), blocking both DESI and `QW5_QCD_DE_JOIN`'s phantom crossing ($z=0.63$).
- **Exact test:** Horndeski Kinetic Gravity Braiding $\mathcal{L} = G_2(X,\theta) + G_3(X,\rho_b)\Box\theta$ (Deffayet–Pujolàs–Sawicki–Vikman):
  1. **Cosmology (SymPy + Lean):** Construct explicit $(G_2, G_3)$ realizing `QW5_QCD_DE_JOIN`/CPL $w_{\rm eff}(z) < -1$ with **strictly positive kinetic $A > 0$, sound speed $0 < c_s^2 \le 1$, and $c_T = c$ identically (G4)** — escaping `QW6_PHANTOM_HEALTH` cleanly!
  2. **G0b collapse + N1 wave outlet:** Run spherical collapse with shift-symmetric $S_{\rm braid}$ coupled to N1's hyperbolic $\partial_t\rho_c$ wave mode; test $Q_{\rm deliv} \ge Q_{\rm req}$, $>80\%$ radiative export of the $9.14\times 10^{51}/1.27\times 10^{52}\text{ J}$ binding energy, and 6 exact static zeros (G0a, G1, G3, G4, G5, G9).
- **Kill:** No $(G_2, G_3)$ achieves $A>0, 0<c_s^2\le 1$ across $z\in[0,3]$; or collapse hits shell-crossing before $Q_{\rm req}$.

### 3. `QW6_HUD_ENV_JEANS` — **Direct Attack on G10c's Untouched HUD Half**
- **Why now:** `QW6_SLACS_SERSIC_IMF` is already attacking SLACS, and `QW6_GATE_SCOPE` verified HUD deficits (`0.185/0.223` endpoints; `65.3%/59.9%` rescale), leaving **zero** active lanes on HUDs/AGC 114905.
- **Exact test:** On the 105 HCR1 HUDs + AGC 114905 (FRD1 reported separately): test (a) internal Jeans-core suppression keyed by $v_{\rm esc}/\Sigma_0$ (reaches isolated AGC 114905), and (b) environmental Donor-Depletion Duality keyed by distance to nearest $M_b > 10^{10.5}M_\odot$ group within 3 Mpc. Measure whether the 95% upper endpoint crosses $-0.10$ dex without breaking SPARC.
- **Kill:** Zero correlation on both axes, or upper 95% endpoint stays below $-0.10$ dex.

### 4. `QW6_DONOR_REACH_MINCUT` — **Definitive Physical Cutoff for G11a Post-`QW6_GATE_SCOPE`**
- **Why now:** `QW6_GATE_SCOPE` proved G11a max-flow is deficient (`56/64` at $z=0.3$, `64/64` at $z=0$) on unclustered catalogs at the fixed donor radius.
- **Exact test:** Compute the **exact critical donor-transport reach $R_{\rm feed,crit}$** (in $x_{\rm ta}$ and Mpc) where the max-flow min-cut drops to zero on (a) Poisson and (b) clustered void-filament mock catalogs at $z=0.3$ and $z=0$, and compare $R_{\rm feed,crit}$ against the causal carrier horizon $c_{\rm carrier}\cdot t_H$. Export flow certificates to `DonorWeb.lean` (extending `Overlap.lean`).
- **Kill:** $R_{\rm feed,crit}$ exceeds causal/dynamical transport bounds on both Poisson and clustered catalogs (closing G11a donor funding permanently).

### 5. `QW6_LEAN_B5_JREG` — **Closes Lean B5 (`scalar_healthy`) + Attacks `QW5_J_FORM` 2-D `ker G`**
- **Why now:** Highest-value open Lean hypothesis not inside `QW6_LEAN_LAGRANGE` / `QW6_S2B_R3`; plugs straight into `QW6_MASTER_CERT`.
- **Exact proof/test:** Certify in Lean 4 (standard axioms, 0 `sorry`): (a) N1's regularized curve $(\alpha(\delta),\varepsilon(\delta)) \in H = \{0<\alpha<2 \land (\varepsilon>0 \lor \varepsilon<-2/3)\}$ (closing **B5**!), (b) $\ker G_\delta = \{0\}$ and $H_\delta G_\delta = -I_4$ (escaping `QW5JF.no_definite_symmetriser_functional`), and (c) 60-digit spectrum check at `QW5_J_FORM`'s collapse corner (`s-hat* = 0.0599932`) to determine whether finite $\delta_u > 0$ stabilizes the interface mode ($\mathrm{Re}\,\hat s < 0$).
- **Kill:** $\mathrm{Re}\,\hat s > 0$ persists for every $\delta_u > 0$ in $H$.

### 6. `QW6_LEAN_B4_B6_B7_SWEEP` — **Discharges 3 Concrete Premise Hypotheses from `QW6_MASTER_CERT`**
- **Why now:** `QW6_MASTER_CERT` carries explicit premise hypotheses; sweeping the three math-ready blocks in one lane closes them cleanly in Lean 4 (0 `sorry`, standard axioms):
  1. **B4 (`Wlaw` on `Ioo (-1) 1`):** 50-line compact-support tube lemma (`IsCompact.exists_isMinOn` on $1-|p(x)|$) lifting `FEQ1`/`HIL1`/`BHW1` off `Continuous W` onto `SRA1.Wlaw` (skip if already closed in `QW6_LEAN_LAGRANGE`).
  2. **B6 (`SlipUnfixed`):** Arbitrary radial gauge $(\delta\Phi,\delta\Psi)$ variation in Lean (replacing SymPy-only step), including baryon $p_{r,b}$ and $\Lambda r/4$ lensing half-sum.
  3. **B7 (`KruskalSdS`):** Conformal-factor limit at $r_h, r_c$ + Gaussian-normal IFT + two-patch $\Lambda > 0$ Kruskal overlap diffeomorphism finishing `QW5_B7_LAMBDA`.

### 7. `QW6_LEAN_S14B_EPOCH` — **Closes the Final Two Lean Spine Modules**
- **Why now:** Finishes the remaining two hypotheses needed for an unconditional `QW6_MASTER_CERT`:
  1. **`EpochMadelung.lean`:** Formalize `QW6_EPOCH_BBN_AUDIT`'s constant-$\mu$ BBN violation + N1 $p=3/2$ dust-scaling survival directly on top of `astra_63_push/gravity/Epoch.lean`.
  2. **`S14bDecay.lean`:** Close `QW5_S14B_TRACE` residuals R1–R4 ($W$-level inner-face Neumann trace) + galaxy local energy decay (`bulkG`) + light-cone finite propagation speed $\frac{d}{dt}E(B_{R-ct}) \le 0$.

### 8. `QW6_HIGHZ_JWST_AND_G13B` — **Only Non-Cosmetic $a_0(z)$ Kill Test + X-COP Alt Window Check**
- **Why now:** `QW6_EARLY_UNIVERSE` proved linear $f\sigma_8$ is cosmetic (`0.14%`), and DR4 wide binaries are closed until DR5. Pivot directly to the two live observational discriminators:
  1. **Nonlinear JWST/KMOS3D high-$z$ rotation curves ($z=1\text{–}3$):** Pre-register the BTFR/RAR zero-point shift where $a_0(3)/a_0(0) = 0.597\text{–}0.737$ separates from $\Lambda$CDM ($1.00$, $1.67\times$) and $cH(z)$ ($4.56$, $7.46\times$) — NOT cosmetic!
  2. **`G13b` X-COP hydrostatic-free WL+SZ audit:** Pre-register the alternative gas-scale test that `QW5_CLUSTER_U_DYN` flagged could reopen the `[0.511, 0.576]` alt cluster window alongside `QW6_CLUSTER_FILAMENT_WHIM`.

---

**Do NOT dispatch (dead / already handled):**
- Any more DR4 wide-binary $\sigma_b$ lanes (closed until DR5 `N >= 30k–40k`; only alt 250–500 pc floor stays live).
- Any linear $f\sigma_8$ $a_0(z)$ lanes (`QW6_EARLY_UNIVERSE` proved 0.14% cosmetic).
- Any QUAD (`n=2`) law rebuild (`QW6_LAW_REGRADE` confirmed canonical beats QUAD on G12).
- Any barotropic/$K(X)$ phantom cutoff (`QW6_PHANTOM_HEALTH` NO-GO — use Lane #2 Horndeski $G_3$ braiding instead!).
