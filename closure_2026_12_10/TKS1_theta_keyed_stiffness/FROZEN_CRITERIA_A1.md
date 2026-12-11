# TKS1 addendum A1: the discretisation known answer read at a precision double arithmetic can give

2026-12-10. Committed alone before the A1 script exists or is run. Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; not theory closed.
Append-only: `FROZEN_CRITERIA.md` is not edited. Footings never pooled.

## 1. What stands as first run

The main run (`tks1.py`) passes KA1, KA2, KA3 and fails KA4 as first implemented: 1.77e-8 against the frozen 1e-8.
By section 4 of the frozen criteria the numerical words as frozen are **NOT EVALUABLE** on both footings. That word
stays on the record. The Lean word (THETA KEY EQUATIONS PROVED) does not depend on it.

## 2. Why an addendum, and what was seen before it was frozen

The frozen text of KA4 did not fix a method. The first implementation took the eigenvalues of the periodic test
matrix from a dense general eigensolver and compared each with the formula relative to its own size. The worst row is
the k = 0 mode: an eigenvalue of 23.5 per Gyr^2 in a matrix of 2-norm 1.18e9 per Gyr^2, where double arithmetic
cannot do better than about eps * norm / 23.5 = 1.1e-8. The miss (absolute 4.2e-7 = 1.6 eps * norm) is the solver's
rounding, not the stencil.
Seen before freezing A1 (all of the main run): every rate, the G-INST and G-HAD rows (all pass; the smallest margin
is 331 e-folds per Gyr against the line of 10, and ratios 2.07 to 2.12 inside 1.6 to 2.4), the agent's diagnostic
(the stencil applied to each grid Fourier mode: 1.52e-9; largest absolute eigenvalue error 3.4e-5 per Gyr^2), and the
lead's scratch rates from an independent full static solve (within 20 % of the main run's, every G-INST row passing).
A1 is therefore post hoc on this one known answer. No gate, radius, mass, wavelength, tolerance or word rule of
section 4 is changed.

## 3. A1 known answers

- KA4a (seen): the N5 stencil of the periodic constant-coefficient test, applied to each of the grid's Fourier
  modes, reproduces W2 (1 - l_2 k_h^2 / Nbar), k_h = (2/h) sin(k h / 2), to 1e-8 relative to that mode's own value.
  The A1 script builds the stencil itself, not through `tks1.py`.
- KA4b (seen): the dense eigensolver's sorted spectrum of that matrix agrees with the formula's sorted values to
  1e-8 of the largest absolute value (the end of the spectrum that G-HAD reads).
- A1-K1 (not seen): KA4a and KA4b for a second case, 6e10 Msun, alt, r = 10 kpc, n = 800, h = 58 / 800 kpc, with W2 and
  l_2 / Nbar taken from the main run's N4 row.
- A1-K2 (seen in the lead's scratch, here made reproducible): with Sbar, Nbar and W2 from an independent full static
  solve at mu_f that keeps the cold mass (interior hydrostatic integration, exterior decaying tail, shooting on the
  central cold density; Sbar = -(K/m) rho from the lock; W2 = -d acc / d r at fixed enclosed charge), G-INST passes
  for the three masses on both footings, and each of its e-fold numbers lies within a factor 1.5 of the main run's.

## 4. A1 words

If KA1 to KA3 (main run), KA4a, KA4b, A1-K1 and A1-K2 pass, the gates G-INST and G-HAD of the frozen criteria are
read, unchanged, on the main run's rows, and the words carry the suffix "(A1)": **LAYOUT UNSTABLE, RATE GROWS WITH k
(A1)** or **LAYOUT STABLE (linear) (A1)** per footing, and the lane word **CLASS CLOSED (smooth theta-keyed stiffness,
stiffer at rest) (A1)** / **OPEN (linear) (A1)** by the frozen rule (which also needs the Lean result). If any of them
fails: **NOT EVALUABLE (A1)**.

The lead's expectation from the rows already seen: LAYOUT UNSTABLE on both footings; CLASS CLOSED (A1).

## 5. Limits

Those of section 5 of the frozen criteria, plus: an A1 word is weaker than a frozen word, because the known answer's
method was fixed after the numbers were seen. Script `tks1_a1.py` (reads `tks1.json`, changes nothing in `tks1.py`),
outputs `tks1_a1.out`, `tks1_a1.json`; one thread, nice -n 15.
