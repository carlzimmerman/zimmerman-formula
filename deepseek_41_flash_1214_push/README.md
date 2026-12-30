# deepseek_41_flash_1214_push — audit and open doors, 30 December 2026

**Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L\* are FITTED;
the two footings (canonical / alt) are never pooled. Cold dark energy, never a particle.

This folder is a fresh-eyes pass over the programme from 2 December to 30 December 2026. It has
two halves:

1. **`01_WHERE_WE_WENT_WRONG.md`** — an audit: what the record has admitted, what the 26 and 30
   December audits found, and twelve findings (F-01..F-12) with the arithmetic redone.
2. **`02_OPEN_DOORS.md`** — fifteen new doors (D-01..D-15) plus the record's own six jobs, each
   with a first computation, a script, a kill line and (honest) odds.
3. **`03_CERTIFIED_CORE.md`** and **`lean/DeepSeek1214.lean`** — a conditional first-principles
   core: 22 machine-checked theorems (the Tonks free-energy derivation of the calm-charge law,
   the superluminal sound speed, the |P|^3 bound, the a0-line mass shell, the exact two-channel
   integral, the greedy-T4 counterexample, the eps G renormalisation, and the kappa = 1/2
   moment arithmetic). No hole; standard axioms only; `leanchecker` pass.
4. **`04_DO_IT_RIGHT_D01.md`** — the clean test of D-01: exact finite-N two-channel kernel, a0
   free, all 153 SPARC discs. N = infinity is the best fit; every finite N is worse or equal.
   D-01 as a footing explanation is closed on SPARC.
5. **`05_KERNEL_CHOICE_A0FREE.md`** — F-04 with a0 free: K-SIMPLE (calm-charge) beats K-LINE
   and K-RAR; the free a0 is 1.1331e-10 m/s^2, 1.2105 x canonical, 0.17% above alt.

I read the repository; **I wrote only inside this folder** (nothing outside it was touched).

---

## Read this first: the state of play on 30 December

* **The law at rest** is the calm-charge law: `g_bar = g_obs^2/(a0 + g_obs)` (simple mu), from one
  action with a push `P` and a clock. Exact from the action for a body at rest (NCC1, LCC8/LCC23,
  Lean). It fits the 153 SPARC discs with nothing fitted at +0.027 / -0.001 dex, 0.133 scatter.
* **In motion** the calm-charge form breaks at small satellites, at the Milky Way's flat cold part,
  and at galaxies inside clusters (two programs each). Of 18 changed rule sets only two survive on
  alt (P and J, each halo its own push, only calm charge breaks calm charge).
* **29 December:** LTS3's rule "a bit belongs to the halo that holds it" (4th version, 8 chances),
  run by a second program in LTF1 with finer angular detail, gives **P and J a CLEAN PASS on alt
  for galaxies inside clusters** — two masses, three orbits, one static cluster, no gas. Next on
  record: small satellites, then mergers with H3; not yet run. Canonical has nothing.
* **EVP1 (28 Dec):** no set passes every part, ours or ordinary gravity with halos. Two complaints
  block everything, ours and LCDM alike: the far light as printed (part 7) and slow gas-rich discs
  (parts 2-4). On alt our best version and ordinary gravity with cold halos both show five
  failures; the seven-cell correction (F-01) moves T8 from 15 to 12 "ok" and leaves the five
  failures.
* **Numbers by hand:** kappa = 1/2, 5.41, the threshold 0.08 (D0 = 2/27), eps = 0.003, K, q, w_b,
  the wall b and several rest lines. kappa has resisted 1,000 routes (`kappa_1000`).

The single sentence I would put on the wall: **the law at rest works and is not derived; the
joining rule now passes one test after eight chances; the two failures that stop every theory are
data-side; and no version has ever been a prediction over ordinary halos.**

---

## Top findings (details and citations in `01_WHERE_WE_WENT_WRONG.md`)

| id | finding | script / output |
|---|---|---|
| F-01 | EVP1's 23-row comparison graded **7 cells without matching runs** (Form B T2 row 20; T7/T8 formation, mergers, satellites). Recount: Form B 12/5/1, T7 10/7/3, T8 12/5/3 (OK/fail/never) — T8's 3-pass advantage over Form B is gone. | `reviews/framework_audit_2026_12_30` |
| F-02 | The LTS3/LTF1 shape guard trips when **either** term of S^2 > 100, where the written rule says the **sum**; and `hold()` stops after **60 passes** and can return a positive-energy bit (61-body test: 1 retained, +0.25). | `s03_lts3_audit.py` |
| F-03 | LTF1's CLEAN PASS is a **pass on the fifth asking**: 4 versions x 2 sets = 8 chances; known answer K3 failed first and was re-asked with finer detail; check C1e was excluded by a parser change after failing; decision rule changed after LTS3; second program had LTS1/LTS2 outcomes in context. What survives: 56 runs, two masses, one static cluster, alt only. | LTS1-3, LTF1, audit |
| F-04 | **Two different laws are called "the law".** The a0-line (`g_obs^2-g_bar^2=a0 g_bar`) is not the calm-charge kernel; at the knee it is 4.6-15% low. SPARC (153 discs): a0-line +0.074/+0.046 dex, simple-mu +0.027/-0.001, RAR +0.034/+0.005. The record's own QW8 says the same. The a0-line is exactly a 1+1D SR mass shell (rapidity). | `s01_kernel_sparc.py` |
| F-05 | **eps = 0.003** has two inequivalent implementations in the code (up to 3.85% apart near the edge), and its large-g limit renormalises Newton's constant: `G_eff = G/(1-eps) = 1.003009 G`. If G is the measured constant, a0 shifts 0.15% and kappa 0.15%. D0 = 2/27 exactly. | `s02_eps_audit.py` |
| F-06 | The push's **sound speed is superluminal**: c_s^2/c^2 = 1/(1-D) = 1+g/a0 >= 1. w_b = 750 km/s is 2.4e-3 of c_s: the "breaking speed" is not a sound speed or a shock. | `s07_medium_numbers.py` |
| F-07 | The **"wall" is a bulk term**, not a wall: b S(D) has no gradient, scales as volume (r^3), and its force peaks 38x the push at the edge. A real Ginzburg-Landau kink has sigma = sqrt(kappa lambda)/(6 sqrt 2), width ~ sqrt(kappa/lambda). | `s06_wall_vs_interface.py` |
| F-08 | **5.41 is the dark-matter/baryon ratio** (Omega_c/Omega_b = 5.36-5.38). The medium is a cold-matter-density component; a0 is tied to rho_Lambda separately by postulate. rho_Lambda c^2/(a0^2/(4 pi G)) = 16 pi = 50.27. | `s07_medium_numbers.py` |
| F-09 | **The two footings are one hidden binary parameter**: alt = the same form with kappa_eff = 0.5/sqrt(Omega_Lambda) = 0.604 on rho_Lambda. Nothing chooses. (N=2 of D-01 gives ratio 1.200 vs 1.2085 — a curiosity, not evidence.) | `s05_two_channel_mixing.py` |
| F-10 | **Four "cards" / one stale README**: form-B 17-row card (README frozen at 9/4/4; a 26 Dec decision makes it 9/5/3 on both), the calm-charge card (8/5/4), EVP1's 23 rows, GRH6's law. | README, CRD1, EVP1, GRH6 |
| F-11 | **Post-hoc model versions are not counted.** Pre-registration is enforced on numbers, not on model choices; put the number of askings in the title. | LTS1-3, LTF1 |
| F-12 | **"Blind second program" is often not blind**: LTF1's author had LTS1/LTS2 outcomes in context; SPS6's two codes shared random numbers; HIS1R's commit subjects were in context. | LTF1 H4, SPS6, audit |

A short list of what **still stands** is at the end of `01` (the algebra of the law, NCC1, the Lean
spine, SPARC at rest, the failure map, the negative results).

---

## Open doors at a glance (details in `02_OPEN_DOORS.md`)

| door | what | script | one-line kill |
|---|---|---|---|
| D-01 | two-channel random mixing: law + kappa = 1/2; finite N gives two scales (N=2 ratio 1.200 vs footings 1.2085) | `s05`, `s09` | SPARC prefers N = infinity with a0 free -> footings unexplained |
| D-02 | W(D) is the Tonks 1D hard-rod free energy; supplies the |P|^3; target 16 pi | `s04` | no single 3D line-gas gives 5.41 and D0=2/27 |
| D-03 | a0-line = 1+1D SR mass shell / Josephson hyperbola; the knee chooses the kernel | `s01` | kernels indistinguishable on all data -> pick by definition |
| D-04 | one eps convention; state G renormalisation (0.30%) | `s02` | none (cleanup) |
| D-05 | halo membership = global ground state of an assignment energy (Ising/Potts, min-cut); greedy T4 vs global; nucleation | `s08` | with a physical interface cost the ground state contradicts GIC3's line |
| D-06 | real Ginzburg-Landau interface: derive b, D0, wall length; critical droplets | `s06` | no (kappa, lambda) fits b, D0 and a positive tension |
| D-07 | two-fluid / superfluid: roton or vortex v_L can be w_b while c_s > c; phase coherence = halo | `s07` | no gapped spectrum has c_s >= c and v_L = 750 km/s |
| D-08 | Roche lobe / basin of the effective potential (MOND Hill radius) as membership | `s10` | AQUAL field has no saddle at the relevant masses |
| D-09 | recompute G2/G15 bands with the action's kernel (they used the RAR kernel) | `s01` | hidden-star width dominates the 5% knee difference |
| D-10 | supply rule for gas-rich dwarfs from a galaxy's own history | bench `evp1_lib.supply` | no rule on either a0 fits the three and keeps the card |
| D-11 | far light: neighbour-corrected stack; waits for data | none | n/a |
| D-12 | one field for rho_Lambda and a0: explain 16 pi | `s04`/`s05` | the only route is a normalization choice |
| D-13 | causal completion of a c_s > c medium (preferred clock, khronon/Lifshitz) | `s07` | c_s > c plus one foliation is unstable/ghostly |
| D-14 | the record's own surface-weighing clock on the full card (J-3) | record bench | first part it fails that data cannot excuse |
| D-15 | count the askings (bookkeeping as a method door) | none | none |

**What I would run first:** D-03/D-09 (kernel + G2/G15 bands; hours), D-01 (a0-free finite-N fit;
a day), then D-06/D-05 (put the joining rule on a variational footing), then D-02/D-12, then
D-14. See `02` Section 3 for why.

**What not to reopen:** more kappa hunts, the 18 CLO1 sets, the withdrawn DBI no-go, more disc
speeds, the photometric lens list, WALLABY-by-our-program, the WBC13 sweep, and a smooth local
covariant action for simple-mu without a new idea (NCC1 `odd_push`).

---

## How to run

From anywhere:

```bash
python3 deepseek_41_flash_1214_push/scripts/run_all.py   # all scripts, ~10 s, writes outputs/
python3 deepseek_41_flash_1214_push/scripts/s01_kernel_sparc.py   # one script
python3 deepseek_41_flash_1214_push/lean/build_lean.py   # compile and judge the Lean core
```

Requires Python 3 and NumPy only. The SPARC scripts read
`real_research/data/SPARC_Lelli2016c.mrt` and `.../sparc_data/` from the repository (read-only).
`s03` reproduces the audit's 61-body example; `s06` integrates a 1D kink; `s09` takes ~2 s.

| file | what | type |
|---|---|---|
| `01_WHERE_WE_WENT_WRONG.md` | the audit: admitted errata, re-verified catches, structural findings | prose, tables |
| `02_OPEN_DOORS.md` | 15 new doors + the record's 6 jobs, with scripts and kill lines | prose, tables |
| `03_CERTIFIED_CORE.md` | axioms, theorem map, gaps, next Lean targets | prose, tables |
| `04_DO_IT_RIGHT_D01.md` | exact finite-N two-channel test: a0 free, N = infinity wins | prose, tables |
| `05_KERNEL_CHOICE_A0FREE.md` | F-04 with a0 free: K-SIMPLE wins; a0-line needs 1.58 x canonical | prose, tables |
| `scripts/s01_kernel_sparc.py` | three kernels, hyperbolic identity, SPARC (153 discs) | test |
| `scripts/s02_eps_audit.py` | eps conventions, G renormalisation, D0 = 2/27 | audit test |
| `scripts/s03_lts3_audit.py` | guard sum-vs-term and the 60-pass hold cap, reproduced | audit test |
| `scripts/s04_tonks_gas.py` | W(D) as the 1D hard-rod free energy; 16 pi | door D-02 |
| `scripts/s05_two_channel_mixing.py` | exact integral, finite-N MC, N=2 vs 1.2085 | door D-01 |
| `scripts/s06_wall_vs_interface.py` | wall is bulk; Ginzburg-Landau kink sigma/width | doors D-06, F-07 |
| `scripts/s07_medium_numbers.py` | c_s > c; w_b/c_s; 5.41 vs Omega_c/Omega_b | doors D-07, F-06/8 |
| `scripts/s08_potts_assignment.py` | greedy vs global assignment; critical droplet | door D-05 |
| `scripts/s09_finite_n_sparc.py` | finite-N kernel fitted to SPARC | door D-01 |
| `scripts/s10_roche_mond.py` | MOND Hill/Roche radius for the LTS3 cluster; held vs tidal radius | door D-08 |
| `scripts/s11_tonks_equilibrium.py` | numerical check of the 03 variational core: convexity, D*=g/(a0+g), sound speed, a0 mass shell | test of 03 |
| `scripts/s12_finite_n_exact.py` | exact Beta-quadrature finite-N kernel; free-a0 SPARC fit; N=inf best | test of D-01 |
| `scripts/s13_kernel_choice_a0free.py` | three kernels with a0 free on SPARC | test of F-04 |
| `outputs/*.out` | captured stdout of each script | evidence |
| `lean/DeepSeek1214.lean` | the 22-theorem certified core | Lean 4 / Mathlib |
| `lean/build_lean.py` | compiles, prints axioms, runs leanchecker | judge |

---

## Provenance and limits

* Everything here is a reading of the repository at commit `0ca4800d10` (30 Dec 2026) plus my own
  arithmetic. Where I cite a lane, the lane is the authority for its own numbers.
* The `s01`/`s09` SPARC cuts reproduce CLO1's `discs()` (inc >= 30, quality 1-2, errV/V < 10%,
  a = Vgas² + 0.5 Vdisk² + 0.7 Vbulge² over R) and get 153 galaxies / 2696 points; my
  simple-mu means (+0.0275 / -0.0005) match CLO1's printed +0.025 / -0.003 to rounding of the eps
  convention. The chi2 column is uncalibrated (errV is ~1 km/s against a 0.13 dex scatter); use
  the means and rms, and treat chi2 only as relative.
* s05/s09 are Monte Carlo with fixed seeds; rerun for different noise. s09's s(1) for
  "inf" is 0.5039 because of grid interpolation, not the model (exact 0.5).
* No claim here is adopted; the record's gate words, papers and DOIs are Carl's. I did not edit
  them.

Termination line: deepseek_41_flash_1214_push; information only; adopts nothing; moves no gate
word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
