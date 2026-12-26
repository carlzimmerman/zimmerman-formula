"""WBM21: what each pair's kind does to the odds of a hidden star, from the real strong pairs only (over 6 a0); the made-up skies are given these. argv: FOOT
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm21_known import *
foot = sys.argv[1]; N = counts(); Ds, J, T, B, NL = together(SETS, foot, "main"); V = {k: R18.motions(k) for k in SETS}
y, u = [np.concatenate(x) for x in zip(*[y_of(D, V[k], N, 1.17) for k, D in Ds.items()])]
s = shares(foot, J, kinds(Ds, J), T, B, NL, y, u)
print(foot, "odds of a hidden star over the census's: middle", np.round(np.median(s), 2), "5 to 95 per cent", np.round(np.quantile(s, [.05, .95]), 2))
