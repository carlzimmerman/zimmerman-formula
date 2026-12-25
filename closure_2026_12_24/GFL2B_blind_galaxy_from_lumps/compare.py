"""GFL2B: two runs without a push held against each other, pull at the read radii, dex. compare.py SEED KIND (KIND against main). No pull against the law."""
from run import *
s, k = int(sys.argv[1]), sys.argv[2]; a, b = np.load(fn(s, 'main', 'none', 1)), np.load(fn(s, k, 'none', 1)); r = np.unique(np.r_[vote_r('canonical'), vote_r('alt')]); i = np.searchsorted(RAD, r - 1e-6); g = lambda o: ball(r) + o['M'][-21:, :2].sum(1)[:, i].mean(0); d = np.log10(g(b) / g(a)); print(s, k, 'less main, dex:', ' '.join('%.0f:%+.3f' % q for q in zip(r, d)), '| largest %.3f' % np.abs(d).max())
