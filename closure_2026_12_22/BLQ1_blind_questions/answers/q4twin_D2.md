**ANSWER**

A one-constant rule in s = a + b does not describe all objects. What it misses is a property of the whole object: the share of stuff 1, h = A/(A+B). The strength constant must fall roughly as h^1.5. After that, one fitted constant is enough. I found no need for a second or third.

**Formulas, best first**

"Error" is the mean |log10(y/f)| per object, averaged over 63 objects. "Left out" means 9-fold cross-validation on whole objects, averaged over 10 random splits. "Gain" is measured against the simplest rule, S0.

S0, the simplest rule (reference only), c0 = 1.0:
`0.5*maximum(a+b,1e-3) + sqrt(0.25*maximum(a+b,1e-3)**2 + c0*maximum(a+b,1e-3))`
Error 0.151 fitted, 0.158 left out. For comparison, y = a + b gives 0.375.

**1.** c0 = 1.86
`maximum(a+b,1e-3) + sqrt(c0*(A/(A+B))**1.5*maximum(a+b,1e-3))`
- Error: 0.0952 fitted, 0.0963 left out.
- Gain: 0.056 fitted, 0.062 ± 0.011 left out.

**2.** c0 = 3.1
`0.5*maximum(a+b,1e-3) + sqrt(0.25*maximum(a+b,1e-3)**2 + c0*(A/(A+B))**1.5*maximum(a+b,1e-3))`
- Error: 0.0959 fitted, 0.0974 left out.
- Gain: 0.055 fitted, 0.061 ± 0.011 left out.
- This is tied with formula 1 (difference 0.001 ± 0.002). It follows the shape within objects slightly better (scatter 0.038 against 0.042).

**3.** c0 = 1.25, c1 = 0.60
`maximum(a+b,1e-3) + sqrt(c0*minimum(A/(A+B)/c1,1)**2*maximum(a+b,1e-3))`
- Error: 0.0934 fitted, 0.0963 left out.
- Gain: 0.058 fitted, 0.062 ± 0.012 left out.
- It says the strength is constant once h exceeds 0.6 and drops below that. It is no better than formula 1 on left-out objects, so its second constant is not earned.

**How much of the gain survives**
- Essentially all of it. Take the survival as "about 100%, give or take 20%", not more. The left-out gain exceeds the fitted gain only because S0's own constant is unstable between splits.
- A least-squares fit gives 0.058 ± 0.011 left out for formula 1.
- I also repeated the choice of formula inside every fold, across 21 candidate forms. The gain was then 0.059 ± 0.012, with error 0.0995. That is the fairest forecast for unseen objects: about 0.10.
- Part of the gain is only the choice of curve. The formula 1 shape with no h factor, `s + sqrt(c0*s)`, already reaches 0.139 left out. The h factor takes it from 0.139 to 0.096.
- Shuffling h among objects 100 times never gave a fitted error below 0.136, against 0.096 for the real h (coarse grid, formula 2 family).

**What the misfit depends on**

All left-out errors below use the formula 2 curve, with the constant multiplied by a power of the named quantity.

| quantity | left-out error |
|---|---|
| A/(A+B), power 1.5 fixed | 0.097 |
| A | 0.111 |
| A+B | 0.115 |
| B | 0.125 |
| r | 0.136 |

- h beats A by 0.014 ± 0.007, which is only about 2 sigma. It beats A+B by 0.018 ± 0.008 and B by 0.028 ± 0.010.
- After the h factor, the object residuals show no significant trend with A, B, A+B, mean r, (A+B)/r² or s.
- The mean slope with log r inside an object is -0.014 ± 0.009, consistent with zero.

**Are more constants needed? No.**
- Freeing the power of h gives about 1.5 to 1.6 (95% range 1.23 to 1.97), and the left-out error does not improve.
- A third constant changed the left-out error by no more than about 0.001. I tried a rescaling of a, a power of r, A or A+B, and a free curve shape.
- The remaining object-to-object scatter is 0.114, already at the stated shared error of 0.10 to 0.13. The scatter within objects matches the stated 0.04. The table has no room for a finer rule.

**Cautions**
1. The h effect comes from the 28 objects with A < 1. Among them, the S0 residual correlates with h at Spearman 0.72. Among the 35 larger objects there is no such trend (-0.14, p = 0.42), and formula 2's power law slightly over-corrects them (-0.37, p = 0.03). That is the reason for listing formula 3.
2. h, A and object size go together in this table. "Share of stuff 1" is the best label, not a proven cause. An error in y peculiar to small, stuff-2-rich objects would look the same.
3. The power 1.5 was chosen after seeing the free fit, so it is not fully independent. The repeated-selection figure covers part of that. I tried roughly 70 forms in all.
4. Setting b's weight to zero also helps (0.120 left out), but less than the h factor.
5. The floor 1e-3 on a+b is a numerical guard, not a fitted constant.
6. I recognised the likely field at the start. That influenced the curve shapes I tried first, but not the h factor, which came from the scan.

RECOGNISED: yes, galaxy rotation curves: measured against predicted acceleration from stars and gas (the radial acceleration relation, or modified-gravity versus dark-matter question).
