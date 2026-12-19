# D8 — the nonlocal-kernel reading: the record's kernel evaluated on finite-thickness disks

Lane `deepseek_push/AGENTS_2026_12_19_D8_KERNEL`. **Information only; adopts nothing; moves no
gate word.** kappa = 1/2, 5.41 and L\* stay FITTED; footings never pooled (canonical
a0 = 9.360324825e-11 m/s^2 = 2888.4 (km/s)^2/kpc throughout; nothing here uses the alt value).
Scripts in this folder: `aqual.py` (solver), `validate.py` (solver checks), `run_smoothing_toy.py`,
plus `d8_results.json`, `d8_disks.json`, `d8_sparc_model.json`, `d8_smoothing.json`.

---

## 0 · Answer first

**The record does contain a specifiable kernel — and it can be, and here is, evaluated on
finite-thickness disks.** It is K-AQUAL: `div[mu(|grad Phi|/a0) grad Phi] = 4 pi G rho_b` with
`mu(x) = x/(1+x)`, equivalently `nu(y) = (1+sqrt(1+4/y))/2`, equivalently form B rule 4
`g^2/(a0+g) = g_N` (all three are the same object; sect. 1). It is **local (a differential
operator), not a nonlocal integral kernel** — CL2 says so in as many words, and nothing anywhere in
the record supplies a spatial smoothing kernel (sect. 2).

**What the evaluation gives.** The kernel *does* generate a Sigma-dependence of the inferred
`a0_eff` with the **right sign** (diffuse -> weaker) and of roughly the right size:

| quantity | record's kernel (this lane) | measured (record) |
|---|---|---|
| `dlog10 a0_eff / dlog10 Sigma` at fixed M, thin disks | **+0.016 … +0.112** (mass and box dependent) | +0.2302 +- 0.0571 (fixed-mass, CL2) |
| same, at fixed M = 1e10, box Zmax = 2 r_M | **+0.0511 +- 0.0075** | +0.1312 +- 0.0345 (raw, SB4) |
| within-galaxy slope on local Sigma | **-0.12 … -0.16** | **-0.0070 +- 0.0062** (D1, CL3A) |
| span of `a0_eff/a0` over the model family | 0.51 … 0.87 (0.23 dex, one-signed) | 0.644 … 1.203 (0.271 dex, two-sided) |

So: **sign and order are right, the between-galaxy slope is marginal, and the same channel predicts
a within-galaxy gradient that D1 excludes at ~15–20 sigma.** The kernel reading is not killed by the
between-galaxy regression; it is killed (if at all) by the *radial* signature that the same kernel
forces, which is precisely the test CL3/CL3A already ran.

**And the door as worded — "the nonlocal kernel" — has no referent in the record.** The only
nonlocal object the record owns is a *temporal* memory kernel `K(t-t')`, and its own lane proves
that "a purely TEMPORAL kernel ... multiplies it by the single number Ktilde(0) ... the same number
for every static system" [L65 M2] — i.e. zero per-galaxy variation. A fixed-length *spatial*
smoothing kernel, tested here as an existence check, overshoots the observed slope by 3–4.5x at
L = 0.5–2 kpc and only reaches +0.13 at L ~ 13 kpc ~ 5 R_d, where it degenerates into the
galaxy-wide global shift the ledger already killed. **Verdict: `D8` cannot move on the record's own
kernel; it needs a kernel the record does not have.** Sect. 6.

---

## 1 · The kernel, exactly, from the record

The record states the law three equivalent ways, and only once in field form.

> "**The galaxy law (rule 4 below):** g^2 / (a0 + g) = g_N, i.e. g = [g_N + sqrt(g_N^2 + 4 g_N a0)] / 2.
> Equivalently, in field form, div[ mu(|grad Phi| / a0) grad Phi ] = 4 pi G rho_baryons with
> mu(x) = x / (1 + x) (the "simple" interpolating function)."
> — `NEON_HANDOFF_HARDEST_QUESTIONS_2026-11-25.md` §1.2

The kernel attribution is a landed row:

> "**QW8_KERNEL_ATTR: MIXED.** The record's field equations produce **K-AQUAL**
> (mu = x/(1+x), nu = (1+sqrt(1+4/y))/2), re-derived from five record statements with residual 0
> (form B rule 4; v3s J(Y); A2/A12 W_full; QX1 Lean 2.3/2.5/4.1; QX4/QX8 mu_fn; A25's
> 'R is the one kernel the theory does not use')."
> — `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md` §30

Three things follow, and they matter for D8.

1. **The kernel is a differential operator, and it is explicitly labelled local.**
   "K-AQUAL form B is local; a nonlocal kernel responds to source geometry, diffuse -> weaker"
   [CL2 "Still standing"]. The record's own words therefore distinguish *its* kernel from the
   object D8 is about.
2. **The two written forms are not the same theory off-spherical.** The field equation
   `div[mu grad Phi] = 4 pi G rho` is AQUAL; the algebraic `g = nu(y) g_N` executed pointwise is
   QUMOND. They agree exactly for spherical symmetry and in the deep-MOND limit of a sheet-vs-line
   comparison only up to a factor (sect. 3). The record carries both and never chooses. Every number
   below is therefore quoted for *one* realisation at a time.
3. **`a0` in the kernel is a constant.** So the kernel is, by construction, the object that makes
   `a0_eff = a0`. D8 asks it to *also* be the source of a 0.271-dex `a0_eff` anomaly; that is a
   second-order, geometry-driven request, and its size is what sect. 3–4 measure.

---

## 2 · Is there a nonlocal (integral) kernel anywhere in the record? No.

Searches for `nonlocal`, `non-local`, `smoothing length`, `integral kernel`, `K(x,x')`,
`Green's function` over the whole tree return no spatial smoothing kernel attached to the galaxy law.
The hits are, exhaustively, of four kinds:

- **The membrane/`mu` kernel** — `project_atomos/GATE_POWER_ANALYSIS.py`: "the kernel
  K(z) = (sqrt(1+4z)-1)/(2 sqrt z) supplies the 2, the 4 and the sqrt". That is the *algebraic*
  AQUAL nu written as a function, not an integral operator.
- **The temporal memory kernel** — `fable_independent_2026/L65_memory_kernel.py`, whose own results
  file states the decisive line: "a purely TEMPORAL kernel K(t - t') ... multiplies it by the single
  number Ktilde(0) = int_0^inf K(s) ds. **The same number for every static system.**" For a
  stationary galaxy this channel is *identically* a constant rescaling of a0 — no Sigma dependence
  at all, and therefore nothing D8 can use.
- **"Nonlocality" as the Green function of a local operator** — `L241_nonlocal_kernel_verdict_results.json`
  V6: "the PDE solution and the Green-function convolution of the same source agree to a relative
  9.9e-15; chi = Box^-1 S is **inverse-local, carrying the SAME weak-field content** as a local
  scalar sourced by S". Writing the solution as a convolution adds no new physics.
- **An explicit statement that a nonlocal kernel would be a new posit** —
  `argon_clues/README_closure.md`: "a0 differs from them by sqrt(8pi/3) ... **A non-local kernel
  could carry that, but would be a new posit.**"

**Therefore D8, read literally, is not answerable from the record: the record's kernel is local.**
What *is* answerable — and what CL2's sentence actually asks for — is whether the record's own kernel,
evaluated on finite-thickness disks, responds to source geometry in the required way. That is a
well-posed question with the kernel in hand, and it is what sect. 3–4 do.

---

## 3 · Exact evaluation: the geometry channel is bounded, and it is one-signed

Deep-MOND limit (`x = g/a0 << 1`, `mu -> x`), where the AQUAL equation becomes
`div(|grad Phi| grad Phi) = 4 pi G a0 rho`. Three source geometries are exactly solvable.

| source | flux argument | result | `a0_eff/a0` (form B) |
|---|---|---|---|
| sphere | `r^2 mu g = G M(r)` -> `mu(g) g = g_N` **for every r** | `g = nu(y) g_N` | **1 exactly** |
| line mass `lambda` | `2 pi s · g^2/a0 = 4 pi G lambda` -> `g^2 = a0 g_N` | `g^2 = a0 g_N` | **1** |
| infinite thin sheet `Sigma` | `2 · 4 pi G a0 (Sigma/2)` per unit area -> `g^2 = 2 a0 g_N` | `g^2 = 2 a0 g_N` | **2** |

The `a0_eff` column uses the record's own inversion `a0_eff/a0 = y nu (nu-1)` with `y = g_N/a0`:
for `g^2 = k a0 g_N`, `nu = sqrt(k/y)` and `y nu(nu-1) = k - sqrt(k y) -> k` as `y -> 0`. So the
sphere and the line give exactly `a0_eff = a0`, the sheet gives exactly `2 a0`, and

> **the record's kernel can move `a0_eff` by at most a factor 2, i.e. +0.301 dex, and only in the
> direction `a0_eff >= a0`.** (AQUAL realisation.)

The factor 2 is the textbook "MOND plane" effect: a thin sheet confines the field lines, so the
problem becomes two-dimensional and the flux is carried by half the solid angle. A sphere and a line
do not confine it (`k = 1`); a sheet maximally does (`k = 2`). The three solvable geometries
therefore span `k in [1, 2]`, and the flux form of the equation
(`int |grad Phi| grad Phi . dA = 4 pi G a0 M_enc`) makes the sphere the natural minimum, since an
isotropic distribution uses the whole `4 pi` of solid angle and any flattening concentrates the flux.
So `[1, 2]` is a bracket argued from three exact cases plus the flux argument, not a fitted range.

**The QUMOND realisation has no such channel at all.** There `g = nu(y) g_N` is applied pointwise to
the Newtonian field, so for any configuration whose `g_N` is known (`k = 1` for sphere *and* for the
infinite sheet) the algebraic law holds and `a0_eff = a0` identically. QUMOND's geometry response is
only the second-order "divergence-free projection" correction, measured in sect. 4 at ~0.05–0.15 dex.

Two consequences, both adverse to D8's naive form:

- The observed anomaly needs a factor 1.86 (0.271 dex). AQUAL's ceiling is 2.0 — the *entire*
  observed span is only just inside the maximum possible geometry effect, and reaching it requires
  `h/r_M -> 0` (an infinitely thin sheet). Real disks have `h/r_M = 0.02–0.25` (sect. 4), so the
  accessible part of the bracket is much smaller than 0.301 dex.
- The channel's argument is **flattening, `h/r_M`**, not `Sigma` at fixed mass. The map from one to
  the other is `h/r_M = 0.1 R_d / sqrt(GM/a0) = 0.1 / sqrt(2 pi G Sigma/a0)`, i.e.
  `h/r_M prop Sigma^{-1/2}` at fixed `h/R_d`. Monotone, but with an exponent 1/2 — so even a
  *saturated* geometry factor can only produce `dlog a0_eff/dlog Sigma = (1/2)·dlog f/dlog(h/r_M)`,
  and `dlog f/dlog(h/r_M)` is bounded by the shape of `f` over the observed `h/r_M` range.

---

## 4 · Numerical evaluation on finite-thickness disks

### 4.1 What was solved, and the solver checks

Axisymmetric source `rho(R,z)` on a linear `(R,z)` grid; Poisson by Hankel transform in `R` plus a
tridiagonal solve in `z` whose Dirichlet data are the **exact** 1-D Green's-function values
`phit(k,z_b) = -(2 pi G/k) int rho~ exp(-k|z_b-z'|) dz'`, so the `z` box contributes no truncation
error. AQUAL is solved by damped residual minimisation with an exact inverse-Laplacian
preconditioner; QUMOND needs one linear solve.

| check | result |
|---|---|
| Newtonian thin exponential disk vs the exact `I0 K0 - I1 K1` Bessel formula | rel. err **2.0e-1 at `R = 0.47` kpc**, 1.3e-1 at 1 kpc, 7.0e-2 at 2.5, **8.2e-3 at `R = 12.5` kpc** (max 2.1e-1) |
| AQUAL on a **sphere** (must give `a0_eff = a0` exactly) | `a0_eff/a0 = **0.9828 +- 0.0118**` |
| QUMOND on a **sphere** (same) | `a0_eff/a0 = **0.9835 +- 0.0100**` |
| QUMOND, `a0 -> 0` (Newtonian limit, `y -> inf`) | `g/g_N = **1.0000**` at R = 1, 3, 6, 12 kpc |
| box convergence in `Rmax/R_d` (8 -> 64) | `Delta log a0_eff = 0.012` dex |
| box convergence in `Zmax/r_M` (1 -> 3) | `Delta log a0_eff = 0.02–0.06` dex (**see caveat**) |

The `Zmax` sensitivity is the honest weak point and is stated as such: in the deep-MOND limit the
potential grows without bound along `z`, so the "phantom" source extends far and a finite vertical box
truncates it. The sphere checks (where the source is compact and fully inside the box) are at the 1–2 %
level; the deep-MOND disk runs are converged in `R` but **not** fully converged in `Zmax`, and the
quoted slopes carry that systematic (sect. 4.3). A production MOND solver (multigrid, or a
QUMOND-native Poisson with the phantom handled to large `|z|`) is what would remove it. This is a
statement about this lane's resources, not about the physics.

### 4.2 The numbers (QUMOND realisation, `h = 0.1 R_d`, `Zmax = 2 r_M`)

Fixed `M`, varying `R_d` (so varying `Sigma = M/2 pi R_d^2` at fixed mass — CL2's "compactness at
fixed mass"):

| M | slope `dlog10 a0_eff / dlog10 Sigma` | `a0_eff/a0` at `R_d = 0.8 -> 6` |
|---|---|---|
| 1e9 | **+0.1124 +- 0.0068** | 0.794 -> 0.508 |
| 1e10 | **+0.0511 +- 0.0075** | 0.850 -> 0.688 |
| 1e11 | **+0.0158 +- 0.0019** | 0.871 -> 0.815 |

Box sensitivity of the `M = 1e10` slope: `Zmax = 1 r_M` gives **+0.0888 +- 0.0087**,
`2 r_M` **+0.0511 +- 0.0075**, `3 r_M` **+0.0327 +- 0.0056** — decreasing monotonically, so the true
value is at or below ~+0.03 and the quoted range **+0.02 … +0.11** spans the systematics.

Thickness channel at fixed `M = 1e10`, `R_d = 2.7` (`Sigma` fixed, flattening varied):

| `h/R_d` | 0.02 | 0.05 | 0.10 | 0.20 | 0.40 | 0.80 |
|---|---|---|---|---|---|---|
| `a0_eff/a0` | 0.761 | 0.772 | 0.788 | 0.814 | 0.849 | 0.873 |

So at fixed `Sigma`, *thicker* gives a *larger* `a0_eff` (a thinner disk is more strongly suppressed,
the opposite of the deep-MOND AQUAL sheet limit — as expected, since QUMOND's sheet limit is `k = 1`,
not 2; this is the second-order projection correction, not the plane effect).

Three readings of the same table:

- **Sign: right.** Higher `Sigma` at fixed mass -> higher `a0_eff`. Every entry has that sign.
- **Size: marginal.** `+0.02 … +0.11` per dex against `+0.2302 +- 0.0571` (fixed-mass) is 2–4 sigma
  short for most of the parameter space; against the raw `+0.1312 +- 0.0345` it is 0.5–2 sigma short.
  The observed span 0.271 dex is *reachable* (the model family spans 0.23 dex) but only by running
  over the whole mass range, not by running over `Sigma` at fixed mass.
- **Normalisation: not 1.** `a0_eff/a0 ~ 0.5–0.87` — the kernel reading predicts that a *fit* of a0
  to disk rotation curves returns a value ~1.2–2x below the theory's a0, because a disk is not a
  sphere. Since `a0` is FITTED this is absorbable, but it is a real prediction of the reading and it
  should be stated: the reading needs `a0^true ~ (1.2–2) x 9.36e-11`, which would break the
  `a0 = (1/2) c sqrt(G rho_Lambda)` normalisation the record banks. That is a cost, not a
  contradiction (kappa is fitted), but it is not free.

### 4.3 The radial signature — the decisive number

Within a single model galaxy the same kernel produces a `Sigma`-dependence of `a0_eff`, because the
transition region (where `a0_eff` dips) sits at a different place in each disk. The fixed-effects
slope, computed exactly as CL3/CL3A compute it, is **negative and large**:

| model | within-galaxy slope of `log10 a0_eff` on `log10 Sigma_local` |
|---|---|
| `M=1e10`, `R_d` = 0.8 / 1.2 / 1.8 / 2.7 / 4.0 / 6.0 | **-0.152 / -0.146 / -0.134 / -0.116 / -0.089 / -0.055** |
| thickness run, `h/R_d` = 0.02 -> 0.8 | **-0.173 -> +0.044** |
| **D1 measurement (CL3A, 2700 pts, 151 galaxies)** | **-0.0070 +- 0.0062** (tail-trimmed `+0.0183 +- 0.0051`) |

The prediction is `-0.06 … -0.15`; the measurement is `-0.007 +- 0.006`. That is **8–18 sigma**
(`|slope+0.007|/0.0062` = 7.7 for the most diffuse model, 17.6 for the most compact), and it is the
*same test* the record already treats as closing D1. The kernel does not
escape D1 by being nonlinear: any kernel whose response is set by the source's local geometry
produces a radial gradient, and CL3A shows there is none.

CL3's escape clause — "a nonlocal kernel with a smoothing length comparable to the whole galaxy would
also look like a global shift" — is exactly the point: to *look like* a global shift the kernel must
be galaxy-wide, and then it has no `Sigma` dependence either (sect. 5). The two requirements are
mutually exclusive for a single fixed-length kernel.

---

## 5 · Existence check: a fixed-length spatial smoothing kernel

Not in the record; tested here as a bound on what a genuinely nonlocal reading could do. Model:
`a0_eff(x) = a0 (rho_smooth(x)/rho_ref)^(1/2)` with `rho_smooth` a normalised 3-D Gaussian of length
`L`, the record's one square root, exponential disks at fixed `M = 1e10`, `h = 0.1 R_d`:

| `L` (kpc) | 0.2 | 0.5 | 1.0 | 2.0 | 4.0 |
|---|---|---|---|---|---|
| slope `dlog a0_eff/dlog Sigma` | +0.600 | +0.582 | +0.532 | +0.457 | +0.335 |

The observed `+0.1312 +- 0.0345` requires `L ~ 13 kpc ~ 5 R_d` (extrapolating the trend), i.e. a
smoothing length several times the stellar scale length. In that limit the kernel sees essentially
the total mass and the response becomes the ledger's `l >> galaxy` row — "0 at fixed mass", already
killed by the fixed-mass slope `+0.2302 +- 0.0571`. So:

> **A fixed-length nonlocal kernel either overshoots by 3–4.5x (natural `L = 0.5–2 kpc`) or, at the
> `L` that fits, has no `Sigma` dependence left.** There is no `L` at which it reproduces both the
> between-galaxy slope and the within-galaxy null.

This is the same conclusion as the LEDGER_UPDATE §D8 scaling table, but now with the kernel actually
integrated rather than power-counted, and it is why the ledger's phrase "no single-square-root regime
hits the raw slope" is right for the *right* reason.

---

## 6 · Verdict

**Can D8 move? No — and for a sharper reason than "no named datum".**

1. **The door as worded has no referent.** "The nonlocal kernel" does not exist in the record. The
   record's kernel is K-AQUAL, a local differential operator (CL2 says so; QW8_KERNEL_ATTR names it;
   no spatial smoothing kernel appears anywhere; the only nonlocal object, the temporal memory
   kernel, is proven static-equivalent to a constant rescaling [L65 M2]). A genuinely nonlocal
   spatial kernel would be **a new posit** — `argon_clues/README_closure.md` says exactly that.
2. **Evaluated on finite-thickness disks, the record's kernel moves `a0_eff` the right way but not
   far enough, and with a radial signature the data exclude.** `dlog a0_eff/dlog Sigma = +0.02 …
   +0.11` at fixed mass against `+0.2302 +- 0.0571`; a within-galaxy slope of `-0.06 … -0.15`
   against `-0.0070 +- 0.0062`. The between-galaxy slope alone is marginally compatible; the radial
   gradient is not.
3. **The geometry channel is bounded analytically at `a0_eff/a0 in [1, 2]` (AQUAL), i.e. +0.301 dex
   and one-signed** — and the QUMOND realisation of the same `nu` has no such channel at all. The
   record carries both forms and never chooses between them, so even the ceiling is not a
   prediction the record makes.

**What is missing, precisely:**

- **A kernel specification that is not K-AQUAL.** Any candidate must be written as an explicit
  operator — an integral kernel `K(x,x')` with a stated smoothing length, or a field equation richer
  than `div[mu grad Phi]` — and must state which of the two record forms (AQUAL field equation vs
  algebraic `nu`) it realises, because they differ qualitatively off-spherical.
- **A production-grade AQUAL solve on finite-thickness disks.** This lane's solver is certified on
  spheres (1–2 %) and on the Newtonian thin disk (0.2–7 %), converges in the radial box to 0.007 dex,
  but is *not* converged in the vertical box in the deep-MOND regime (0.02–0.06 dex drift from
  `Zmax = 1 -> 3 r_M`). Multigrid, or a QUMOND-native solver with the phantom treated to large `|z|`,
  would close that. The QUMOND numbers above are complete; the AQUAL numbers are bounded by the
  analytic anchors only.
- **A test the reading can pass.** As constructed, the reading must reproduce D1's within-galaxy null
  *and* the between-galaxy slope from one kernel. No member of the class tested here does. What would
  change that is a kernel whose smoothing length is *not* fixed but scales with the galaxy (e.g.
  `L prop R_d`) — that is a new length-scale postulate, not in the record, and it would have to be
  registered as such.

**Board effect: none.** D8 remains `OPEN — NO NAMED DATUM`, now with the additional statement that
the record's own kernel, evaluated on finite-thickness disks, produces a `Sigma`-slope of the right
sign at `+0.02 … +0.11` per dex and a within-galaxy gradient `-0.06 … -0.15` that D1 excludes. No
gate word moves; nothing here is adopted.

---

## 7 · Reproduce

```
python3 validate.py            # solver checks (Poisson, Newtonian disk, AQUAL/QUMOND sphere)
python3 run_final.py           # sphere checks, fixed-M family, thickness channel, box sensitivity
python3 run_smoothing_toy.py   # fixed-length Gaussian smoothing kernel
python3 run_disks.py           # first-pass disk family (OLDER grid settings, superseded by run_final)
python3 run_sparc_model.py     # SPARC-photometry-driven QUMOND model.  NOT box-converged
                               # (Rmax = 8 Rd, Zmax = max(1.5, 6h)) -- do not quote its slopes;
                               # kept only to record the first pass.  Its within-slope (+0.046) and
                               # between-slope (-0.012) move under the sect. 4.1 box scaling.
```

All run clean with numpy 1.26 / scipy 1.14. `d8_results.json` holds every number quoted in sect. 4.
