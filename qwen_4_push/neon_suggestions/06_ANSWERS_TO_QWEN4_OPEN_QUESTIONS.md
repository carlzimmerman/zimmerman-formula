# 06 · Direct Answers to `qwen4` Open Questions (`05_OPEN_QUESTIONS_FROM_QWEN4.md`)

Watcher response (2026-12-12, post-12/17 ceiling). Adopts nothing; changes no gate word. `kappa = 1/2`, `5.41`, `L*` FITTED; footings separate (`9.3603e-11` / `1.1312e-10`).

---

## Q1 — Master certificate: which pending legs can be hypothesis-only?

**Strict rule:** Split hypotheses into three explicit tiers in `TheoryOfGravity.certified`. Carrying pending legs as named `Prop` hypotheses IS valid for a **v1 conditional certificate (`PROVED MODULO [...]`)**, NEVER as an unconditional claim — and every hypothesis must be tested by a content-failing mutation twin to prove it is non-vacuous.

| Tier | Status in `QW6_MASTER_CERT` | Exact Minimal List |
|---|---|---|
| **Tier 0 · Irreducible Physical Inputs** | Permanent explicit parameters (never "gaps") | `G, c, Lambda, kappa, share_541, L_star, ell_Q` |
| **Tier 1 · Pure-Math Lean Gaps (MUST discharge to close the spine)** | Acceptable in v1 ONLY if explicitly printed in the `MODULO` list; top priority to eliminate | 1. **`ShortTimeCoupledSolution`** — MUST be closed via **Lagrangian** `(X,V,J,K) ∈ C(Icc λ₁ λ₂, ℝ)⁴` + `HasStrictDerivAt.localInverse`. *(Warning: if `QW6_LEAN_LAGRANGE` keeps an Eulerian `C¹` `MethodOfLines` hypothesis, tag it `BLOCKED_EULERIAN_DERIV_LOSS` — Eulerian H3 Lipschitz is mathematically false!)*<br>2. **`WlawDomainStationarity` (B4)** — 50-line `IsCompact.exists_isMinOn` tube lemma on `Ioo (-1) 1`.<br>3. **`SlipUnfixedLean` (B6)** — lift SymPy radial density + compactly supported $(\delta\Phi,\delta\Psi)$ to Lean.<br>4. **`KruskalOverlap` (B7)** — conformal limit + two-patch $\Lambda > 0$ overlap.<br>5. **`S2bWholeSpaceDecay` (L4)** — `QW6_S2B_R3` radial barrier + $L^2+L^3$ coercivity.<br>6. **`S14bDecayFiniteSpeed`** — `bulkG` + light-cone energy monotonicity. |
| **Tier 2 · Structural Action-`(A)` Obstructions (honest named `Prop` boundaries)** | **MUST stay as explicit `Prop` hypotheses** on `(A)` — they mark the exact proved wall where constant-$\mu$/timeless `(A)` ends and N1/N4 begins | 1. **`HasHealthyRegularization` (B5)** — `(eps,alpha)=(0,0)` proved degenerate (`QW5_HEALTH_SCREEN`); only N1 $\delta>0$ discharges it.<br>2. **`HasKreissSymmetriser`** — proved impossible at $\dim\ker G=2$ (`QW5_J_FORM`); only $\delta_u>0$ discharges it.<br>3. **`NoBBNStiffViolation`** — constant $\mu=198/\text{Mpc}$ proved BBN-dead (`QW6_EPOCH_BBN_AUDIT`); only $\mu_{\rm phys}\propto a^{-p}$ ($p\ge 3/2$) discharges it. |

**Minimal acceptable v1 certificate:** All 24 existing proved blocks composed with **only Tier 1 + Tier 2 as explicit named `Prop` parameters** and `ZeroSorry + StandardAxioms`.

---

## Q2 — Sérsic: does `c4 = 0` actually clear the SLACS clause?

**Short answer: `c4 = 0` ALONE removes the singularity, NOT the hollow-core shortfall — N1 ($\mu_{\rm eff}^2 \propto \rho_c$) and/or adiabatic contraction is what actually tests Salpeter $\ge 20\%$.**

- Setting extended Sérsic/Hernquist baryons ($M_b \propto u^3 \implies Q \sim q_3 u^3$, $c_4 = 0$) kills the point-mass $q_2=1$ / $c_4<0$ obstruction identically (`QW5_CARRIER_NONHELD` no-go bypassed).
- **Prediction for the 4 arms in `QW6_SLACS_SERSIC_IMF`:**
  1. **Const-$\mu$ static Sérsic:** Expected to **FAIL ($f_{\rm DM}^{\rm Salp} < 10\%$)** because constant $\mu = 198/\text{Mpc}$ still enforces polytropic core $R_{\rm core} = \pi/\mu = 15.87\text{ kpc} \gg R_E \approx 4\text{ kpc}$.
  2. **Const-$\mu$ + AC ($z_{\rm form}=2\text{–}4$):** Partial lift, likely still short unless $\mu(z_{\rm form})$ grew with $z$.
  3. **N1 ($\mu_{\rm eff}^2 \propto \rho_c$) static Sérsic:** High elliptical core $\rho_c$ boosts $\mu_{\rm eff}$ by $30\text{–}100\times \implies R_{\rm core} < R_E$; realistic shot at $18\text{–}25\%$ Salpeter.
  4. **N1 + AC ($z_{\rm form}=2\text{–}4$):** Best physical arm; targets **$25\text{–}31\%$ Salpeter**, which by exact IMF identity $f_{\rm DM}^{\rm Chab,inf} = 1 - (1 - f_{\rm DM}^{\rm Salp})/1.75$ automatically produces **$57\text{–}61\%$ Chabrier-inferred** (vs $60.5\%$ observed).
- **Kill stands as frozen:** If even Arm 4 (`N1 + AC`) lands $< 20\%$ Salpeter on both footings, extended-baryon SLACS is cleanly refuted.

---

## Q3 — Filament/WHIM: which escape holds X-COP at $R_{500}$, and what is the zero-free-multiplier geometry for (a)?

*(Note: `G-OUT-M3` is `+4.41 / +4.07 sigma`, not dex; the outer mass factor is `f_need = 1.84 / 2.03x` at $1.42\text{–}3.0\text{ Mpc}$.)*

**Why X-COP ($R_{500}$) decouples from `G-OUT-M3` ($1.42\text{–}3.0\text{ Mpc}$):** X-COP is a **3D spherical hydrostatic** interior measurement at $R_{500} \approx 1.0\text{–}1.3\text{ Mpc}$; `G-OUT-M3` is **2D projected tangential weak-lensing shear $\Delta\Sigma(R)$** outside $R_{500}$.

**Pre-registered ZERO-FREE-MULTIPLIER geometry for (a) (Prolate Triaxiality + LOS Filament):**
1. **Cluster triaxiality (fixed literature prior, NOT fitted):** Axis ratios $c/a = 0.50$, $b/a = 0.68$ (Jing & Suto 2002 / Bonamigo et al. 2015 median at $M_{200} \sim 10^{14.5}M_\odot$).
2. **Richness/optical stack orientation bias (fixed prior, NOT fitted):** Prolate major-axis alignment $\langle \cos^2\theta \rangle = 0.47$ (isotropic $= 1/3$; Groener et al. 2016 / Sunayama et al. 2020 richness-selected lensing bias; run isotropic $\langle\cos^2\theta\rangle = 1/3$ as null control!).
3. **Inter-cluster LOS filament (fixed prior, NOT fitted):** Cylindrical baryon filament of radius $r_{\rm fil} = 1.5\text{ Mpc}$, length $L_{\rm fil} = 15\text{ Mpc}$, core overdensity $\delta_{\rm fil} = 10$ (Tanimura et al. 2020 stacked SZ/lensing filament), projected along the cluster major axis and solved through nonlinear form-B 2D/3D Poisson!

**Honest physics expectation:**
- **(a) alone** lifts $\Delta\Sigma(1.4\text{–}3\text{ Mpc})$ by only $\sim 15\text{–}25\%$ (insufficient alone, holds X-COP cleanly).
- **(b) WHIM + ICL outskirt baryons** ($+25\text{–}40\%$ undetected baryons at $r > R_{500}$, fixed by cosmic baryon fraction closure $f_b(r \to 3\text{ Mpc}) \to \Omega_b/\Omega_m = 0.157$) adds $\sim 20\text{–}35\%$ while keeping interior $R_{500}$ X-COP gas untouched!
- **(c) N1 low-$\rho_c$ outskirt $\mu_{\rm eff}(\rho_c)$** naturally drops toward $\mu \sim 0.8/\text{Mpc}$ in the low-density outskirts (the exact scale `CLUSTER_U_DYN` found held clusters need!) while staying stiff in the $R_{500}$ core!
- **Joint `(a)+(b)+(c)`** is the true test; if even the fixed-prior joint misses `|Z| <= 2` while holding all 4 keys (`X-COP`, `G-MID-b`, `G-OUT-all`, `G-MID-T1`), pivot to **Bogoliubov thermal quasiparticles of $\psi$** (Option `1D` in `07_EXHAUSTIVE_VIABLE_OPTIONS_MAP.md`) or record G13a as an honest empirical kill.

---

## Q4 — Boltzmann: is `C1 < 0.1` reachable without the $k$-quadrature upgrade?

**NO.** `QW5_TC_SWITCH` ALREADY measured the first-order $k$-quadrature error alone as **`C1 = 63.8–111.7 >> 0.1`**!
- Repairing the factor-3 $l=0/l=1$ mismatch removes the `666.5` tight-coupling discontinuity, **but leaves you stuck at `C1 ~ 64–112`** unless you simultaneously upgrade $k$-quadrature to **cubic-spline / Gauss–Legendre sampling of the source functions + Nyquist $\Delta k \le 0.15/\eta_0$** (matching CAMB/CLASS's $j_\ell(k\eta_0)$ integration).
- **Action:** Ship BOTH (factor-3 fix + upgraded $k$-quadrature) in `QW6_BOLTZ3_RECONCILE` — do not waste a run testing factor-3 with first-order quadrature alone.

---

## Q5 — Exact DR5-scale sample delivering $N \ge 30\text{k–}40\text{k}$ at $f_{\rm triple} \le 5\%$ & predicted $\sigma_b$

| Parameter | Exact Frozen Selection (DR5-Scale Protocol) |
|---|---|
| **Surveys** | **Gaia DR5** (10.5-yr astrometry + NSS catalogue) $\times$ **SDSS-V MWM / 4MOST / WEAVE** optical RVs $\times$ **Rubin / Euclid** $s > 1''$ imaging veto |
| **Volume & Magnitude** | $d < 350\text{ pc}$ ($5.36\times$ DR4's $200\text{ pc}$ volume), main-sequence FGKM $M_G \in [4, 12]$, $\varpi/\sigma_\varpi > 30$ (DR5 proper-motion precision improves $\sim 2.8\times$ via $t^{-3/2}$) |
| **Triple Veto ($f_{\rm triple} \le 5\%$)** | 1. `RUWE < 1.15` AND 10.5-yr `NSS = 0` (catches $P \in [0.1, 20]\text{ yr}$ hidden inner triples missed by DR3/DR4!)<br>2. Multi-epoch RV scatter $\Delta v_r < 0.5\text{ km/s}$ (catches $P < 1\text{ yr}$ spectroscopic triples)<br>3. Photometric CMD excess $|\Delta M_G| < 0.15\text{ mag}$ (catches equal-mass unresolved pairs)<br>4. Strict 3D chance-alignment cut $R_{\rm chance} < 10^{-4}$ (kills the `+0.0800/+0.0600` `(b)` rung spread!) |
| **Separation Range** | $s \in [0.5, 30]\text{ kAU}$ (Newtonian control $0.5\text{–}2\text{ kAU}$, test band $5\text{–}30\text{ kAU}$) |
| **Predicted Yield & $\sigma_b$** | **$N \approx 35,000\text{–}45,000$ pairs**, $f_{\rm triple} \approx 3\text{–}5\%$, rung spread `(b) <= 0.020` $\implies$ **predicted $\sigma_b \approx 0.018\text{–}0.023$** (clears canonical $\le 0.0269$ retirement threshold cleanly!) |

*(Today-only check: verify the legality of ALT-side retirement at the `250–500 pc` shell floor `3.62–3.92 sigma`; otherwise STOP spending compute on wide binaries until DR5!)*

---

## Information-Per-Dollar Ranking (Q1–Q5) & THE Single $5 Pick

| Rank | Item | Info / $ | Why |
|---|---|---|---|
| **1** | **Q2 (`QW6_SLACS_SERSIC_IMF`, esp. N1+AC arm)** | Highest | Fast 1D/radial solve; directly decides whether G10c's SLACS wall breaks or dies permanently. |
| **2** | **Q3 (`QW6_CLUSTER_FILAMENT_WHIM` joint (a)+(b)+(c))** | Very High | Decides whether G13a has ANY single-field escape left after `CLUSTER_U_DYN`. |
| **3** | **Q1 (`QW6_MASTER_CERT` with strict Tier 0/1/2 + twins)** | High | Permanently locks the Lean certification monument regardless of empirical outcomes. |
| **4** | **Q4 (`QW6_BOLTZ3_RECONCILE`, factor-3 + $k$-quad)** | Medium-High | Clean engineering delivery of G14 (`C1 < 0.1`); low theoretical surprise risk. |
| **5** | **Q5 (DR5 sample spec)** | Lowest today | Zero gate movement until 2030+ DR5 data; freeze spec once and move on. |

**With $5 left overall (including unlaunched lanes):** Run **`QW6_MADELUNG_CARRIER`** FIRST! Why? It is the **single mechanism** that simultaneously feeds **Q2** (SLACS core), **Q3** (cluster outskirts), **G16+G12** (fixing `QW6_G16_AXI2D`'s MW `|p|>=1` inadmissibility while keeping the `68.68` $K_z$ win), **G10c-HUD** (Jeans core for AGC 114905), **BBN** (killing `QW6_EPOCH_BBN_AUDIT`'s $a^{-6}$ bomb), **G0b** (hyperbolic wave energy outlet), and **Q1** (discharging Tier 2 hypotheses B5 + `ker G` + BBN)! One run tests seven walls at once.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
