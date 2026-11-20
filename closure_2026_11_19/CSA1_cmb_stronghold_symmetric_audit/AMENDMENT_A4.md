# CSA1 amendment A4 (2026-11-19 20:52, post hoc, labelled as such)

Kappa = 1/2 FITTED; X = 5.41 FITTED; not theory closed.

- Seen: L7A gave A_L 1.0033 with chi2 3732.7521 against L6P's 3732.7550 (Delta 0.003). The frozen profile shift
  sqrt(Delta chi2) is 0.05 sigma but carries no width.
- Added (csa1_post.py, run after the B5 refits): conditional chi2 curvature in A_L (step 0.1) and Omega_k (step 0.01)
  at the L7A / L7K best fits with every other parameter fixed. The conditional sigma is a lower bound on the marginal
  one, so the conditional shift in sigma is an upper bound on the shift. Also the post-hoc tau reading against
  Planck 2018 low-L EE (not in the likelihood). Neither changes a frozen word.
