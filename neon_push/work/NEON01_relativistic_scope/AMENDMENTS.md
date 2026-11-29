# NEON01 amendments

## A1, POST HOC (written 2026-11-29 after the frozen run had been read)

**What was wrong.** Part A of `CRITERIA.md` says "the only tension in the action is the held field's,
sigma_rr = W". That is false: the cosmological constant is a tension too (p = -rho_Lambda c^2), and in the
static-observer acceleration it enters the numerator as m - (8 pi / 3) r^3 rho_Lambda. It is a Newtonian-order term
(Lambda c^2 r / 3), not a relativistic one, and it does not enter Part B or Part C. The error was found while checking
the frozen pass, before RESULT.md was written.

**What A1 does.** `neon01_A1_posthoc.py` recomputes Part A's ratio with Lambda included,
R_L(r) = [4 pi r^3 W / c^2 + (8 pi / 3) r^3 rho_Lambda] / m(r), maximised over 0.05 r_M <= r <= R_k, with
rho_Lambda = 0.69 rho_crit (H0 = 67.4, the cosmology OUT1 and this lane use) on both footings, since Lambda is one
physical number and only a0 differs between footings. It also solves for the radius x_0 (in r_M) where the law's own
field is cancelled, m(r) = (8 pi / 3) r^3 rho_Lambda, the zero-gravity radius, and compares the law's charge there,
X(x_0), with the supply 59.49 / 59.50 and x_0 with x_ta.

**How it is read.** The frozen word stands as computed and is reported first. The A1 numbers are graded by the same
frozen lines (1e-3, 1) and kept apart, marked POST HOC. No line is moved.
