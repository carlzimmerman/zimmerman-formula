# K1_CMB — the cold sector's sound speed at recombination, against CJ1's cold-sector line

**Lane 1 of wave 2. Candidate physics, not a result. Adopts nothing, changes no gate word, pools no
footings. kappa = 1/2 and 5.41 remain FITTED. No network, no fit to the CMB.**
Everything below is produced by the four scripts in this folder; every number is traceable to
`numbers.json` and to a committed input named inline.

---

## 1. The question, and what the record already fixes

SYNTH2's only new-physics candidate is a one-object cold sector: a two-channel U(1) order
parameter whose gravitating energy is the **modulus** of its charge, `rho_E = |q| c^2`, whose
background equation of state is **w = 0 exactly**, and whose phase current is
`J^mu = |q| u^mu` (`deepseek_push/AGENTS_2026_12_09/SYNTH2/REPORT.md`, A1/A2). The candidate's
own first kill is K1: the cold sector's sound speed at recombination against the record's CMB
cold-sector line (SYNTH2 §8).

The line, from the repo's CMB lanes:

- **CJ1's likelihood** is the primary-CMB grader: `3732.7558` against LCDM's `3732.7550` with
  the share 5.41 fitted (`closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md` row G14;
  `closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md` row 23).
- **CJ1 grades the cold sector as the cold reference** — row 23's word is PASSES TRIVIALLY
  "because the linear content is the cold reference". So the line is not a fit: it is that the
  cold component's linear content must *be* pressureless dust, and the record measured how far
  from dust the primary CMB can go. That distance is on record in CMB1:
  - `c_s^2 = 1e-6` reproduces the cold TT to **0.13–1.8 %**, apparatus offset `O = 24.8 / 23.3`
    in chi2 against cold dust (`closure_2026_11_07/CMB1_cmb_requirement_anatomy/FROZEN_CRITERIA.md:25-27`,
    `RESULT.md:123`);
  - `c_s^2 = 1e-4` gives up to **6 %**;
  - `c_s^2 = 1` puts the first TT peak at `l = 165` instead of `221`, and the completely smooth
    component costs **+35,812** chi2 (`CMB1 RESULT.md` block C).

So **the CJ1 cold-sector line used here is `c_s^2 <= 1e-6`**, with two flanking rungs from other
committed lanes: the third peak is restored only for `c_s^2 <= 1e-2` (L185,
`fable_independent_2026/FINDINGS.md:5369`) and the record's tightest cold-sector line is the
forest's `c_s^2 <= 1e-9` (L185/L186). The record does not write the CJ1 rung as an inequality; it
is read off CMB1's recorded residuals, and the verdict is reported at **every** rung so that the
choice of rung cannot carry it.

The a0 footing (frozen, never pooled): canonical `9.3603e-11`, alt `1.1312e-10 m/s^2`. The 5.41
share's own background at z = 1100 reproduces the record's CMB3 A1 numbers exactly:
`cH(1100)/a0 = 1.657e5` (canonical) / `1.371e5` (alt) against CMB3's `1.65e5 / 1.37e5`
(`closure_2026_11_07/CMB3_cmb_assumption_audit/RESULT.md:55`), with `R = 5.4070` against the
fitted 5.410. `rho_d(z=1100) = 3.0308e-18 kg/m^3`, `rho_d/rho_tot = 0.633`.

*Record note, checked:* CSA1 carries the `3732.7558` on its H0-free form-B fit, where the share
reads `X = 5.2137`; the tied `X = 5.4096` fit reads `3740.1571`
(`closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/RESULT.md`, key-numbers table). The
"3732.7558 with 5.41 fitted" pairing is the CLOSURE_SHEET's shorthand. It does not matter to K1:
the line is "the cold sector is the cold reference", and both fits are dust.

---

## 2. The derivation

### 2.1 Background

`Psi = (phi/sqrt2) e^{i theta}`, `theta' = mu` (the chemical potential), `n = phi^2 mu` (the
Noether charge), `rho = phi^2 mu^2/2 + V`, `p = phi^2 mu^2/2 - V`. A2 says `rho = |q| c^2` with
`|q| = n`, i.e. `rho = n mu` with a constant `mu`. Solving that for the potential:

    V(phi) = mu^2 phi^2 / 2   exactly,  so  V'' = mu^2  and  m_r^2 := V'' - mu^2 = 0  exactly.

And the pressure is then **zero for every phi0**, i.e. for every charge density —
`p = 0` is an identity, not a point condition. That is what "the equation of state is exactly
dust" means: **zero compressibility**. (A2's `|q|` is the charge density; if `|q|` were instead
the field amplitude the potential turns linear — A3's kink at q = 0 — and that reading is carried
below as completion (b), whose variants give `c_s^2 = −1/3` or `−1`.)

The FLRW realisation of this background is a free (unbroken) massive condensate with
`phi^2 ~ a^-3` from charge conservation, hence `w = (9/4)(H/m)^2`. At z = 1100 and
`m = 1e-22 eV`, `w = 2.61e-13` — dust to 13 digits. `w = 0` *exactly* additionally requires the
constrained-dust structure (the charge as an integration constant), which is the record's own
cold sector.

### 2.2 Linear perturbations (synchronous gauge)

Metric `ds^2 = a^2[dtau^2 - (delta_ij + h_ij)dx^i dx^j]`. Linearising `Box phi - phi (d theta)^2 + V'(phi) = 0`
and `nabla_u(phi^2 d^u theta) = 0`:

    (M)  dphi'' + 2H dphi' + k^2 dphi + a^2 (V'' - mu^2) dphi - 2 a^2 phi0 mu dth'  - (1/2) h' phi0' = 0
    (P)  dth''  + 2H dth'  + k^2 dth  + 2 (mu/phi0) dphi' + 2 (mu/phi0)' dphi      - (1/2) h' mu   = 0

`h'` is the synchronous-gauge source. It drops out of `delta p/delta rho` for two reasons:
`delta p` and `delta rho` are built from the field perturbations alone at first order
(`g^{00} = 1` in synchronous gauge; the `h^{ij} d_i dth d_j dth` term is second order), and at
z = 1100 with k = 0.02–0.3 /Mpc, `k/(aH) = 3.3e3–5.0e4`, so `h` is `O((aH/k)^2)` against the
gradient terms. The ratio is gauge-independent at this lane's accuracy.

The first-order stress-energy is

    delta rho = 2 phi0 mu^2 dphi + phi0^2 mu dth'          delta p = phi0^2 mu dth'

— the `V'` pieces cancel exactly. So the phase channel alone is **luminal** (`delta p = delta rho`)
and the modulus channel alone is **pressureless** (`delta p = 0`). The sound speed is a property
of the *mode*, not of the background.

### 2.3 Dispersion and the sound speed

In the deep sub-horizon limit the system is

    (k^2 + m_r^2 - w^2) dphi - 2 i w phi0 mu dth = 0
    2 i w (mu/phi0) dphi + (k^2 - w^2) dth       = 0

    determinant:  (k^2 + m_r^2 - w^2)(k^2 - w^2) - 4 w^2 mu^2 = 0

The gapless (phonon) branch has `w^2 = c_s^2 k^2 + O(k^4)` with

    **c_s^2 = m_r^2 / (m_r^2 + 4 mu^2)**          (the lane's central formula)

and the gapped branch sits at `w^2 -> m_r^2 + 4 mu^2` (a massive mode, not a fluid mode). The
exact identity

    **delta p / delta rho = w^2/k^2**   for every mode

is verified symbolically: it is what makes the two special cases of §2.2 consistent, and it makes
`c_s^2` the exact coefficient of the mode's pressure response.

### 2.4 What A1 + A2 do, and do not, fix

| completion | reading | `m_r^2` | `c_s^2` |
|---|---|---|---|
| (a) **A2 exact** | `rho = nmu` for every q: `V = mu^2 phi^2/2` | 0 | `k^2/(4 mu^2)` → **0** at k→0 |
| (b) kink (A2 weakened to the background point; `|q|` = field amplitude, A3's language) | `V = mu|phi|` (or `mu phi - mu^2 phi^2/2`) | `-mu^2` (or `-2 mu^2`) | **−1/3** (or −1): gradient instability |
| (c) generic stiffness (A2 relaxed) | `m_r ~ mu` | `+mu^2` | 0.20 |
| (c') stiffer | `m_r = 3mu`, `10mu` | — | 0.69 / 0.96 |
| (d) stiff modulus (fixed modulus, canonical phase) | `m_r >> mu` | — | → **1** |

**A2 as written ("wherever q != 0") selects (a).** That is the whole result: the linearity of the
modulus energy is zero compressibility, so the cold sector is exactly dust at k → 0 and its only
pressure is the quantum-pressure term `k^2/(4 mu^2)`. Every completion in which the second
channel carries an independent pressure has `c_s^2 > 0` with a generic value of order 0.2–1 —
up to five and a half orders above the CJ1 line (1e-6) and two orders above the third-peak edge.

---

## 3. The number at z = 1100

The finite-k sound speed of completion (a), with the 5.41 share at z = 1100 and the frozen a0:

    c_s^2(k,a) = (k/a)^2 / (4 mu^2),     mu = the condensate mass (chemical potential)

For `mu = 1e-22 eV` — SYNTH2's own healing-length scale (`xi = 25 pc`, `c_s = 30–100 km/s` →
`m = 1e-22 … 1e-21 eV`, SYNTH2 §3; that `c_s` is SYNTH2's galactic phonon speed, not the z = 1100
quantum-pressure speed computed here — it is the mass that carries over):

| k (/Mpc) | c_s^2 | c_s (km/s) | P/G | margin vs 1e-6 | margin vs 1e-9 |
|---|---|---|---|---|---|
| 0.02 | 4.957e-13 | 0.21 | 8.93e-12 | 2.02e6 | 2.02e3 |
| 0.05 | **3.098e-12** | 0.53 | 3.49e-10 | **3.23e5** | 3.23e2 |
| 0.10 | 1.239e-11 | 1.06 | 5.58e-09 | 8.07e4 | 80.7 |
| 0.20 | 4.957e-11 | 2.11 | 8.93e-08 | 2.02e4 | 20.2 |
| 0.30 | 1.115e-10 | 3.17 | 4.52e-07 | 8.97e3 | 8.97 |

`P/G = c_s^2 k^2/(4 pi G rho_d a^2/c^2)` is the exact linear-theory pressure-to-gravity ratio at
z = 1100 (pressure wins for `P/G > 1`). At k = 0.05 it is `c_s^2 x 112.53`, so `P/G = 1` sits at
`c_s^2 = 8.8864e-3` — **11 % from L185's committed third-peak edge of 1e-2**, an independent
calibration of the whole ladder. The record's rungs map onto it monotonically:
`c_s^2 = 1 → P/G = 113` (smooth; CMB1's +35,812 chi2), `1e-4 → 1.13e-2` (CMB1's 6 % TT),
`1e-6 → 1.13e-4` (CMB1's 0.13–1.8 %), `1e-9 → 1.13e-7` (forest). The model sits at `P/G = 3.5e-10`:
**gravity beats pressure by 2.9e9 at k = 0.05.**

The comoving Jeans length is `lambda_J = 2.346 kpc` (2.13 pc physical) — four orders below the
smallest CMB scale (`2pi/0.3 = 20.9 Mpc`). At the forest's own scale (`k = 5 h/Mpc`, z = 3):
`c_s^2 = 1.858e-13`, margin `5.4e3` against 1e-9.

**The frozen a0 enters nowhere in `c_s^2`.** `d c_s^2/d a0 = 0` identically: the two-channel
condensate's pressure is a0-blind. The a0 footings appear only in the record's comparison scales
(`cH/a0 = 1.657e5 / 1.371e5`, above) and in CMB3's own y = g/a0 at z = 1100,
`12.1/11.0/9.9/7.5/6.1` canonical and `10.1/9.1/8.2/6.2/5.1` alt — the cold sector sits *mildly*
Newtonian at recombination (`nu − 1 = 0.08–0.14`), so no a0-driven pressure can be claimed in
either direction.

**The missing premise.** `mu` is a new mass scale. A1/A2 do not supply it, and SYNTH2's "no new
parameter: the modulus is a normalisation, not a coupling" is therefore true of the amplitude
`phi0` and false of the mass. The pass requires (largest CMB k = 0.3 /Mpc):

    mu >= 1.056e-24 eV   (CJ1 line 1e-6)
    mu >= 3.340e-23 eV   (forest line 1e-9)
    mu >= 1.056e-26 eV   (third-peak edge 1e-2)

`mu = 1e-22 eV` clears the CJ1 threshold by 95x and the forest threshold by 3x. So the pass is
robust across the ultralight window the candidate itself names — but it is a pass *conditional on
that window*, not a prediction.

---

## 4. Verdict

**The sound-speed test passes.** `c_s^2(z=1100) = 0` exactly as k → 0, with the finite-k
quantum-pressure term `k^2/(4 mu^2 a^2)` = **3.10e-12 at k = 0.05 /Mpc** for `mu = 1e-22 eV`.
Against the CJ1 cold-sector line (`c_s^2 <= 1e-6`) the margin is **3.2e5**; against the record's
tightest cold-sector line (forest, `1e-9`) it is **3.2e2**. Sign positive (stable, no gradient
instability). At `P/G = 3.5e-10` the model's cold sector is the cold reference to nine digits, so
CJ1's `3732.7558` is untouched — K1 predicts no shift in the cached likelihood (not re-run: no
network, and one number against one line is the brief).

**But the kappa premise dies on the same number.** A2's linearity is `p = 0` identically, so
`eps = 3p/rho = 0` and the verified KAPPA_CLOSURE/KAPPA_SLIP identity gives
`kappa = gamma = 1/(1+eps) = 1` — not 1/2. The perturbation route closes the same way: if one
tries to source `eps` from the cold sector's pressure perturbation, `eps_eff = 3 delta p/delta rho
= 3 c_s^2 <= 3e-6` at the CJ1 line, so `kappa >= 0.999997`. `kappa = 1/2` needs `eps = 1`, i.e.
`p = rho/3` (or, perturbatively, `c_s^2 = 1/3`), whose `P/G = 37.5` is the smooth component CMB1
excludes by +35,812 chi2 — the CJ1 line excludes `c_s^2 = 1/3` by **3.3e5**. So the pressure that
kappa = 1/2 requires is exactly the pressure the CMB forbids, by five and a half orders of
magnitude. This is the parent's batch-3 correction re-derived from the CMB side, and it is
independent of it.

**A1 itself: not killed, not vindicated.** The two-channel order parameter survives the
sound-speed bound — but only in the completion where its second channel carries no independent
pressure (`m_r = 0`: the low-energy mode is quadratic, `omega ∝ k^2`, and the radial partner is
gapped at `2 mu`). Every completion where the second channel does carry pressure fails: (c)
`c_s^2 = 0.2–1` exceeds the CJ1 line by 5–6 orders, and (b) the kink potential gives
`c_s^2 = −1/3`, a gradient instability of the same class as the record's L185 V3 and GQS1 — a
harder failure than any sound-speed excess. So **A1's letter passes and A1's content does not**:
the pass is the statement that the cold sector is dust, which is the record's existing cold
sector, not new physics.

**What this lane's result would move, if it moved anything:** nothing. No gate word changes,
kappa = 1/2 and 5.41 stay FITTED. The information is that SYNTH2's first kill is a pass, that the
pass costs a new mass parameter (`mu >= 1.06e-24 eV`), and that the same pass kills the kappa
reading it was built to carry.

---

## 5. What is proven, what is assumed, what is not done

**Proven symbolically (sympy, exact, asserted):** the A2 background identity `V = mu^2 phi^2/2`;
`p = 0` for every charge density; the two linearised field equations (M)/(P); the determinant; the
gapless `c_s^2 = m_r^2/(m_r^2+4 mu^2)`; the exact `delta p/delta rho = w^2/k^2`; the four
completion values; `kappa = 1/(1+eps) = 1` at `eps = 0`.

**Verified numerically (independent code path, `k1_verify.py`, exit 0):** the background
(`R = 5.4070`, `cH/a0 = 1.657e5 / 1.371e5` against CMB3), the exact dispersion against the
closed form to 1e-16 relative, the `d ln c_s^2/d ln k = 2` slope, the dense-grid CJ1 margin, the
`mu` threshold, the `P/G = 1` crossing against L185's edge, and the kappa identity. A MUTATE arm
(`mu = 1e-25 eV`, below threshold) fails the CJ1 line and exits 1.

**Assumed, not derived:** A2's reading of `|q|` as the charge density (the alternative — the field
amplitude, A3's kink — gives `c_s^2 = −1/3` and is reported as completion (b)); the value of `mu`;
the standard sub-horizon limit at `k/(aH) = 3.3e3–5.0e4`.

**Not done, and named:** no Boltzmann run (no network, and the brief asks for one number against
one line); no CAMB re-fit of CJ1 at `c_s^2 = 3e-12` (the `P/G = 3.5e-10` statement is the
linear-theory proxy for "no shift"); no treatment of the `q = 0` null surface (that is K3); no
K2 phase-key calculation.

---

## 6. Reproduction

```
cd deepseek_push/AGENTS_2026_12_09_WAVE2/K1_CMB
python3 k1_derivation.py     # sympy: background, perturbations, dispersion, identity, kappa   (~2 s)
python3 k1_recombination.py  # z=1100 numbers, ladder, margins, kappa numbers                  (<1 s)
python3 k1_verify.py         # independent recomputation + dense grid            exit 0
MUTATE=1 python3 k1_verify.py # below-threshold modulus: must fail the CJ1 line  exit 1
python3 k1_merge.py          # -> numbers.json
```

Each writes its own `.out` transcript and `.json`; `numbers.json` is the merged record.
`k1_derivation.py` and `k1_recombination.py` are the calculation; `k1_verify.py` is the audit.
