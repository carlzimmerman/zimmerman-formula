# FROZEN_CRITERIA_K20: is (3, 2) the only pair of whole numbers that gives 1/2, and not only up to six?

Lane `deepseek_push/another_kappa_attempt`, 27 December 2026. Committed **alone**, before the Lean file and the Python check of
this lane. Information only; adopts nothing; changes no gate word; frozen v3s kappa = 1/2 stays FITTED; footings never pooled.

## Why
The flagship (versions up to 1.23) says that among the laws f(A) ~ exp(-lambda |A|^p) in d dimensions only (d, p) = (3, 2) gives 1/2 **for d and p from 1
to 6** (K6, by numbers). An independent reader of version 1.23 found that this says too little. An argument by hand gives it for all whole numbers.

## Known before this file was written (so nothing here is blind)
K6's 36 numbers. By hand and in a scratch program, today: Euler's limit formula for Gamma turns the squared ratio
R = <A^2>/<|A|>^2 = Gamma((d+2)/p) Gamma(d/p) / Gamma((d+1)/p)^2 into the product over m = 0, 1, 2, ... of s^2/(s^2 - 1), s = d + 1 + m p. Every
factor falls when d grows, and from m = 1 on when p grows. 1/2 asks for R = 3 pi/8 = 1.17810. Near it: (2, 4) 1.18034, (2, 5) 1.16447, (6, 1) 7/6, (5, 1) 6/5,
(3, 3) 1.13209, (4, 2) 1.13177.
Known too: with real numbers 1/2 lies on a whole curve, through (2, 4.11), (3, 2) and (4, 1.42).

## What the Lean file `UniqueKappa.lean` must prove (pinned Mathlib, no `sorry`, only `propext`, `Classical.choice`, `Quot.sound`)
kappa(d, p) is defined by the integrals themselves: M_n = integral over x > 0 of x^(d-1+n) exp(-lambda x^p), and
kappa = sqrt(8 pi/3)/(2 pi) times sqrt(M_2/M_0)/(M_1/M_0).
- **U1** the squared ratio is the Gamma expression above, for all real d, p, lambda > 0 (so lambda drops out).
- **U2** it is the limit of the product above.
- **U3** it falls strictly when d or p grows (real d, p > 0).
- **U4** kappa(3, 2) = 1/2.
- **U5** with d = 3 no other real p > 0 gives 1/2; with p = 2 no other real d > 0 does.
- **U6** for all whole numbers d, p >= 1: kappa(d, p) = 1/2 if and only if d = 3 and p = 2.
- **U7** the other side: in two dimensions some real p between 4 and 5 gives 1/2 as well. So 1/2 alone does not single out (3, 2) among real numbers.

A false twin `UniqueKappa_MUTATE.lean`, the same file with the period 2 pi of the thermal scale changed to 4 pi, must fail to build.

## What the Python check `kappa20_unique.py` must show (exit 0 only if all hold)
- **Q1** the integrals done numerically agree with the Gamma expression to 1e-10 at ten pairs, whole and not whole.
- **Q2** the product to 200,000 factors agrees with the Gamma expression to 1e-5 at the same pairs, from below.
- **Q3** strict fall in d and in p on 2,000 random pairs of real numbers between 0.2 and 40.
- **Q4** over whole d, p from 1 to 200 the only pair within 1e-9 of 1/2 is (3, 2); the nearest other pair is printed.
- **Q5** the points of the real curve: a real p in (4, 5) for d = 2, and a real p in (1, 2) for d = 4.
`KAPPA20_MUTATE=1` puts the third moment where the second belongs; Q1, Q3 or Q4 must fail and the exit code be 1.

## Word
- **ONLY PAIR OF WHOLE NUMBERS** if the Lean file builds with U1 to U7, its twin fails, and the check passes with its mutation caught.
- Otherwise **NOT PROVED**, and the paper keeps "from 1 to 6".

## What it would not say
Not that 1/2 is derived in the frozen action, not that nature uses this family of laws, and not that 1/2 is singled out among real numbers. The whole numbers matter only because a
count of dimensions is a whole number and the energy is taken as a whole power; the power 2 is the free quadratic energy of postulate TVP-1.
