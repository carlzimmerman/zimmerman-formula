# SLT1 frozen criteria: do observed quiet, sheet-like molecular structures outlive form B-T's cold-sheet instability?

Frozen 2026-12-08 at about 12:15 UTC (clock read first), committed alone, before any script, number or paper of this
lane. Written after GQS1 (647990e3f1) and its A1 (b1f23d1bd3), so the lane is not blind to their numbers at n = 1.
The starting session reports that Carl asked for this lane (Carl's decision 12-08d, cb013b794d, had left the
sheet-lifetime row "not run without Carl's word"). kappa = 1/2, 5.41, n and T* are FITTED. Canonical and alt are never
pooled. **Information for form B-T's rows. Adopts nothing. Changes no gate word.**

## 1. Question

Form B-T's static carrier (generalised QUMOND, E = |g|^2 + S(T) W_Q(g), S = 1/(1 + (T/T*)^n), T = sqrt(2/3 H:H) + T_host)
gives a high-k instability in cold, near-thermal, sheet-like gas (GQS1). Is that prediction contradicted by the observed
record of quiet, sheet-like (or quiet, flattened) molecular structures?

## 2. Stage A: the numbers at form B-T's setting (script `slt1.py`, reusing `gqs1.py`'s definitions unchanged)

- Generalise S to exponent n: with x = T/T*, S' = -n x^(n-1) / (T* (1 + x^n)^2),
  S'' = [n(1-n) x^(n-2) / (1 + x^n)^2 + 2 n^2 x^(2n-2) / (1 + x^n)^3] / T*^2. N = (W_Q/2)(2/3)[S'' q + S' (1-q)/T_F].
- Graded setting: **n = 0.7, T* = 4.22e-26 s^-2**, one value on both footings (a0 canonical 9.3603e-11, alt 1.1312e-10).
  Information row: n 0.7, T* 5.62e-26 (the window's other point).
- GQS1's frozen M1 jet: g0 = GEXT = 2.32e-10 m/s^2, T_host 9.0786e-30 s^-2, sheet H = diag(4 pi G rho, 0, 0) (q = 1),
  T_kin 10 K, mu 2.33, k = 10/L with L = 0.1 pc, line t_ff = sqrt(3 pi / (32 G rho)).
- Rows computed:
  (a) sheet c* at rho0 = T*/(4 pi G) and as a function of n_H2 from 1e2 to 1e6 cm^-3;
  (b) the window in n_H2 where c* > c_s(10 K), and where c* > c_s(T_kin) for T_kin 7-15 K;
  (c) the stabilising sigma_NT, sigma_stab^2 = c*^2 - c_s^2 (turbulence as isotropic pressure, generous), at 10 K;
  (d) growth time t_g at k = 10/(0.1 pc) for B along the normal (equal to the unmagnetised case, A1), at sigma_NT
      0, 0.05, 0.1, 0.2 km/s, and the ratio t_ff / t_g;
  (e) in-plane B: the fast-branch threshold v_A^2 > c*^2 - c_s^2 - sigma_NT^2 (k exactly normal) and the tilted slow
      branch's peak growth at 10 and 30 uG (A1's method), information only.
- g0 dependence: W_Q grows with |g|; the cloud's own g (2 pi G Sigma) can exceed GEXT. One information row at g0 = 3 a0.
  The graded row is GQS1's frozen g0 = GEXT.

### Stage A controls
- **K1 (reproduce):** at n = 1 the generalised S', S'' reproduce GQS1's M1 sheet c* (0.264 canonical 4.22e-26, 0.327 alt
  3.16e-26 km/s, in gqs1.json) to 1e-10 relative, and t_g to 1e-10.
- **K2 (sympy):** S'' of the generalised S matches sympy's second derivative at 5 random (x, n) to 1e-12.
- **KP (planted stable case):** a sheet at sigma_NT = 0.5 km/s, or T_kin 40 K, must read STABLE (no growth); a planted
  sheet with c* forced to 2 c_s must read UNSTABLE with t_g = 1/(k sqrt(3) c_s) to 1e-10.
- **MUTATE:** W_Q -> -W_Q must remove the sheet window (no n_H2 with c* > 0).
- **Lean:** a Lean 4 file certifying, as rational inequalities, the graded margin rows (c*^2 - c_s^2 - sigma_NT^2 sign
  at sigma_NT 0, 0.1, 0.2, 0.5 on each footing, and the 3 t_g vs lifetime rows of stage B where a lifetime is used).
  It must exit 0; a mutant with one sign flipped must exit 1.

## 3. Stage B: the observed record

Sources must be papers actually opened (abstract or text) in this lane; each row cites what was opened. Anything from
memory is labelled **from memory** and cannot carry a graded row.

For each candidate structure, record: T_kin, sigma_NT (and how measured, tracer), n_H2 (and how derived), geometry
(evidence for sheet vs filament vs core; what breaks the projection degeneracy), B geometry (plane-of-sky angle;
line-of-sight if known; normal vs in-plane relative to the putative sheet), and lifetime/age (value; MEASURED or
MODELLED; method).

Candidates (at least): Goodman et al. 1998 / Pineda et al. 2010 coherent cores and B5's coherent region; Musca (sheet
claim, e.g. Tritsis & Tassis 2018, against filament reading); Taurus B211/B213 / L1495 and its striations; core lifetime
statistics (Ward-Thompson et al. 2007, Enoch et al. 2008, or later); chemical clocks (deuterium fraction, CCS/NH3, ortho-
para H2D+/N2D+) where applied to quiet dense gas.

### Strictness rules
- **Geometry.** A structure counts as SHEET-LIKE only with published evidence that breaks the projection degeneracy
  (e.g. line-of-sight extent from 3D dust maps or extinction, a normal-mode / striation analysis that requires a sheet,
  or a kinematic argument) AND its quiet (sigma_NT < sigma_stab) part is the sheet itself. A flattened core with axis
  ratio from projection alone counts as FLATTENED, NOT SHEET-LIKE (q of an oblate core is 1/2 < q < 1, and GQS1's
  N rises with q; such a row is information only). A filament (q = 1/2 jet) is NOT SHEET-LIKE (GQS1: filament
  stiffened).
- **Support.** Use the measured T_kin (NH3 or similar), not 10 K, for c_s; sigma_NT from the measured line width minus
  the thermal width of the tracer. The structure is in the unstable regime only if c_s(T_kin)^2 + sigma_NT^2 < c*^2(n_H2)
  at its measured density, B is not shown in-plane with v_A large enough to protect (A1's fast-branch threshold), and
  t_g < t_ff.
- **Lifetime.** MEASURED: an age bound derived from data for that structure or its population (chemical clock fit to
  observed abundances, starless/protostellar number ratios times a protostellar lifetime, dynamical ages from velocity
  gradients). MODELLED: lifetimes assumed from theory (e.g. "a few free-fall times") or a chemical model with an assumed
  initial density history that is not fit. A population lifetime applies to a structure only if the population is the
  same class (quiet, in the window, sheet-like).

## 4. Words (one per footing; footings never pooled)

- **PREDICTION CONTRADICTED:** at least one structure that is SHEET-LIKE (rule above), with n_H2 in the window, measured
  c_s(T_kin)^2 + sigma_NT^2 < c*^2, B not in-plane-protecting, and a MEASURED lifetime > 3 t_g (t_g at that density and
  support, k = 10/(0.1 pc)).
- **PREDICTION NOT CONTRADICTED:** every quiet structure in the window is either stabilised by observed support, not
  sheet-like, or has no lifetime measurement longer than 3 t_g.
- **CANNOT BE DECIDED WITH DATA IN HAND:** the decisive structure(s) exist in principle but one deciding quantity is
  missing (e.g. a sheet with no measured age, or a quiet structure whose geometry is open). The word names the deciding
  observation.
- Precedence: CONTRADICTED if any row meets it. Else CANNOT BE DECIDED if a candidate meets every condition except one
  that is open (not measured / not settled) rather than failed. Else NOT CONTRADICTED.

## 5. By-hand expectation (written before any number)

At n = 0.7 and x = T/T* about 0.82 (the frozen density), S'' is about 0.26 / T*^2 against 0.33 / T*^2 at n = 1, so the
sheet c* should drop by about 12 %: about 0.23 km/s canonical, above c_s(10 K) = 0.188. The stabilising sigma_NT should
be about 0.13 km/s, and t_g at kL = 10 about 7e4 yr (t_ff about 3e5 yr). For n < 1, S'' grows like x^(n-2) at small x,
so c*^2 ~ rho^(n-1) and the window should extend to lower density than at n = 1, down to where T_host takes over.
Coherent cores (sigma_NT about 0.05-0.1 km/s) sit in the unstable band in support. But they are cores (q < 1, closer to
spheres), and their lifetimes are statistical (about 0.5-1 Myr from number ratios) over a mixed population. Musca and
Taurus striations have sheet claims but contested geometry and no measured age of the quiet part. Expected word:
**CANNOT BE DECIDED WITH DATA IN HAND** (deciding observation: a measured age for a quiet structure whose sheet geometry
is established), with NOT CONTRADICTED a close second.

## 6. Files

`SLT1_CRITERIA.md` (this file, alone first), `slt1.py`, `slt1.out`, `slt1.json`, `slt1_MUTATE.out`,
`SLT1_SOURCES.md` (each paper opened and what was read), `SLT1.lean`, `SLT1_MUTATE.lean` and their outputs, `RESULT.md`.
