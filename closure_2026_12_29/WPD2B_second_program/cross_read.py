import sys; from lib2 import *
k = sys.argv[1]; V = np.load(os.path.join(EXT, '..', 'wpd2', 'cross.npz'))[k]; Mo = Model('o199'); R = []
for i in range(0, 60, 10): R += Mo.run([np.einsum('nij,nj->ni', R_, v) / vc[:, None] for v in V[i:i + 10]])
c, a = [np.array([r[f] for r in R]) for f in ('can', 'alt')]; own = dict(c=c, a=a, n=c)[k[0]]; C = np.array([ceiling(r['D'], 11.3) for r in R]); t = dict(c=1.33, a=1.40, n=1.)[k[0]]
print("%-15s 60 skies of the first program: canonical over 13.6 in %d, alt in %d | own law: middle %.1f, 95 per cent %.1f, largest %.1f | ceiling middle %.2f, under the true pull in %d" % (k, (c > 13.6).sum(), (a > 13.6).sum(), np.median(own), np.quantile(own, .95), own.max(), np.median(C), (C < t).sum()))
