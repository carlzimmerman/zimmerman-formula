# New quantitative results from this folder (30 December 2026)

All numbers below were produced by the scripts in `scripts/` on the record's own committed
data and caches. `python3 -B scripts/run_all_smoke.py` → `runs/smoke_summary.json` (9/9 exit 0).
**Information only; adopts nothing; moves no gate word; κ = ½, 5.41 FITTED; footings never pooled.**

---

## R1 (NEW) — EVP1's real bottleneck is p7 vs p6, not p7 vs the gas-rich dwarfs
Script: `scripts/door04_evp1_frontier.py`; output: `runs/door04_evp1_frontier_smoke.json`.
From the 20,000 saved random rule sets in `_external_data/evp1/search_{canonical,alt}.npz`:

| min max(p7, p_k) over 20,000 sets | canonical | alt |
|---|---:|---:|
| **p7 vs p6** (light 0.3–1 Mpc, our lone galaxies) | **1.547** | **1.486** |
| p7 vs p2 (gas-rich vs star-rich discs) | 1.207 | 1.121 |
| p7 vs p4 (AGC 114905) | 1.179 | 1.221 |
| p7 vs p3 (gas-rich UDGs) | 1.132 | 1.128 |
| p7 vs p1, p5, p8, p19 | ≤1.028 | ≤1.027 |

- All 8 unmet 8-subsets of parts 1–8+19 contain p7; 313 (canonical) / 369 (alt) sets meet
  every part except p7.
- Minimax worst ratio over all 9 parts: 1.5503 canonical / 1.5193 alt (independently
  reproduces the 30 Dec audit's minimax ranking error, 1.550 / 1.519).
- Regrading the two audit-flagged saved parameter sets reproduces the audit's canonical
  numbers exactly: p7 = **9.6517** and **9.4958**, with every other computed row passing
  (`p1=0.816/0.820, p2=0.176/0.138, p3=0.005/0.024, p4=0.979/0.968, p5=0.487/0.380,
  p6=0.469/0.475, p8=0.738/0.912, p19=0.214/0.215, p1b=1.000`); alt counterparts
  p7 = **8.8233** and **8.5111**.

**Interpretation (new):** p6 is the supply edge predicted by FTC2 §7 and measured as
0.37 ± 0.10 beyond 300 kpc by WLS1; p7 is the printed stack where ENV2 finds 81–85 of 100
"isolated" lenses have a neighbour ≥ 0.1 M\* within 3 Mpc and 500 km/s. EVP1 says "no
forecast here, for any theory, has neighbours in it". The sharpest incompatibility is
therefore a missing **environmental pair term in the lens response**, not a new supply law
for gas-rich dwarfs. This reframes the 2–11 December G11a campaign (Door D05).

## R2 (NEW) — The static equilibrium is an obstacle problem whose edge and shell mass are exact
Script: `scripts/door02_obstacle_edge.py`; output: `runs/door02_obstacle_smoke.json`.
With the exact FTC2 static law (`g_N = g²/(a0+g)`, `D = g_c/a0 = g/(a0+g)`, threshold
`D0 = 0.0741 H(z)/H0`, eps = 0) the coincidence set `{D ≥ D0}` has outer boundary
`g_N(r_edge) = a0 D0²/(1−D0)` and `g_c(r_edge) = a0 D0`.

| M_b | canonical r_edge | alt r_edge | FTC2 §7 recorded |
|---|---:|---:|---|
| 1e10 M_sun | 50.09 kpc | 45.57 kpc | 48 / 44 kpc |
| 1e11 M_sun | 158.41 kpc | 144.10 kpc | 155 / 141 kpc |

Agreement to 2–3% from a 3-line reduction. The free boundary carries a surface shell with
**exact** mass fraction `M_shell/M_b = (1−D0)/D0 = 12.4878`, independent of `a0` and `M_b`,
hence a thin convergence ring at `r_edge ∝ √M_b` with a `1/√(R²−r_edge²)` projected
singularity. That is a positive, neighbour-independent falsifier (Door D11).

## R3 (NEW) — A lenticular coincidence set resolves the MW disc-geometry bound at h ≈ R_d
Script: `scripts/door05_quadrature_disc.py`; output: `runs/door05_quadrature_disc_smoke.json`.
Toy exponential baryon disc (`M_b = 6e10`, `R_d = 3 kpc`, Sun at `R0 = 8.2 kpc`,
`Σ_b(R0) = 0.0690 M_sun/pc²`); cold component with Gaussian vertical scale `h`. Requiring
the cold midplane density `Σ/(√2π h)` to fall from MWF1's disc-hugging 0.060/0.069 to the
measured round-halo ~0.01 M_sun/pc³ gives **h\* = 2.819 kpc (h\*/R_d = 0.940)**, while the
radial pull changes only by 0.917 relative to the razor-thin limit. Prediction: the MW
coincidence set must be thick/lenticular, h ≈ R_d, not a razor-thin disc (Door D07).

## R4 (NEW) — HFA1 + even clock: exact prices reproduced
Script: `scripts/door03_hfa1_even_clock.py`; output: `runs/door03_hfa1_even_clock_smoke.json`.
`s − Q(s) − s²/(a0+s) = 0`, `Q/(s Q') = 1 + s/a0`, `d²f/dη² < 0` on the law branch at
`x = 0.1, 1, 10` on both footings, derivative-term ratio `4.09e13` (canonical a0, g=a0,
10 kpc; HFA1's 1.2e−10 → 2.5e13) and `2.32e13` (alt, g=0.1a0, 30 kpc; HFA1 2.1e13).
The untried synthesis is adding the even clock's algebraic constraint (Door D04).

## R5 (NEW) — w_b/v_law at the group threshold and a dimensional no-go for K
Script: `scripts/door07_kinetic_numbers.py`; output: `runs/door07_kinetic_numbers_smoke.json`.
At `M_break = 7.5e11 M_sun` (FTC2 §7: calm begins to break at 7e11–8e11):
`v_law = √(G M a0)^(1/4) = 310.7 / 325.7 km/s` (canonical / alt),
`w_b²/v_law² = 8.392 / 7.634`, `w_b²/(a0 r_edge) = 0.646 / 0.588`,
`w_b²/y_lower = 8.075 / 7.345`. Exact identity: `a0 r_edge(M)/v_law²(M) = √(1−D0)/D0 = 12.9857`,
independent of M and a0. `K` (area/mass) cannot be derived from `(a0, D0, eps)` alone
(dimensional no-go). Door D09 is a scale-free derivation target `w_b² = F(D0,eps,q,K) v_law²`
with the same F on both footings.

## R6 (NEW) — No geometric second trait rescues the three gas-rich dwarfs
Script: `scripts/door08_dwarf_supply.py`; output: `runs/door08_dwarf_supply_smoke.json`.
From EVP1's own data: NGC 3741 (`M_b=4.33e9`, `R=7.0`, `V=51.6`, `s=0.0547`,
`C=g_b/a0=0.1317`), DDO 154 (`2.85e9`, `5.92`, `45.5`, `0.0676`, `0.1211`),
AGC 114905 (`1.42e9`, `10.0`, `28.3`, `0.092`, `0.0211`). Fitting
`X = X0 (trait/trait_3741)^p` to the three quoted supply ranges:
- compactness `C` and surface density `Σ`: **fail** (predict 10.83 / 9.30 / 0.39; DDO 154
  misses its 4.3–9.2 range and NGC 3741 misses 10–24);
- dynamical time `t_dyn`: **fails** (9.19 / 10.53 / 0.41);
- `V_last` (p ≈ +6.0), `M_b` (p ≈ +3.36), `s` (p ≈ −7.19): fit all three, but these are
  already the mass / star-share variables EVP1's search spans, so they are 3-point fits
  with no out-of-sample power until part1b (45 dwarfs) and part3 (143 UDGs) are graded.

## R7 (NEW) — The fixed-M/L SPARC slope is carried by the low-SB half
Script: `scripts/door09_fixed_ml_control.py`; output: `runs/door09_fixed_ml_smoke.json`.
Reproduces G0's crude K5 median −0.1569 ± 0.0220 (scale swing −0.1291 to −0.1825) and
MGL6's proper fixed-Υ χ² slope +0.0873 ± 0.0380. `SD(ln SBeff) = 1.7597`, so the filed
+0.1312 dex slope is +0.2309 per SD (κ/2, not κ/4), while the fixed-Υ slope is
+0.1537 ± 0.0669 per SD. Split at median ln SBeff: **low half +0.4302 ± 0.1448 (n=75),
high half −0.0168 ± 0.0912 (n=78)** — the entire state-law slope lives in the
low-surface-brightness half where the gas-rich dwarfs sit.

## R9 — Erratum to R2's shell ratio
`door02_obstacle_edge.py` printed `M_shell/M_b = 12.4878` because its Plummer model used the
*total* baryon mass `M_b(∞)` while the edge relation `r_e² g_N(edge) = G M_b(<r_e)` uses the
mass **inside** `r_e` (slightly less than the total). With `M_b` = mass inside `r_e`, the exact
spherical ratio certified in Lean (`FP3_ObstacleEdge.shell_mass_ratio`) is
`(1−D0)/D0 = 12.495277` for `D0 = 0.0741`. Edge radii in R2 are unchanged to 0.02%.

## R8 — JKO flow sanity check
Script: `scripts/door06_jko_relaxation.py`; output: `runs/door06_jko_smoke.json`.
A 1-D mass-conserving Wasserstein flow toward the obstacle equilibrium conserves cold mass
to 1.3e−16 relative drift and decreases the law residual (0.5049 → 0.4965 in 600 toy steps);
the meeting-law timescale at 10 kpc is 1.92e6 yr vs a dynamical time 4.87e8 yr. The toy
start (5.41 M_b inside 20 kpc) does not contain enough outer mass to reach the target, so
this is a *setup check*, not a settling measurement (Door D08).
