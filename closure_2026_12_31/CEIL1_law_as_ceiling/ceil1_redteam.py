"""CEIL1 red team, after the frozen verdict: is the skew one galaxy? Does the deep cut matter? Is there a tail ABOVE the law?"""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ceil1
T = ceil1.table1(); rng = np.random.default_rng(7)
def null_lo(N): return np.percentile([ceil1.skew(rng.standard_normal(N)) for _ in range(20000)], 2.5)
for a0 in (0.94e-10, 1.13e-10):
    G = ceil1.galaxies(a0, T); r = np.array([g[1] for g in G]); s = np.array([g[2] for g in G]); names=[g[0] for g in G]
    z = (r - np.median(r)) / s; N = len(z); lo = null_lo(N - 1)
    loo = np.array([ceil1.skew(np.delete(z, i)) for i in range(N)])
    print(f"a0={a0:.2e}: gamma all {ceil1.skew(z):+.3f}; leave-one-out max {loo.max():+.3f} (drop {names[int(loo.argmax())]}); null 2.5% (N-1) {lo:+.3f}")
    keep = np.argsort(z)[3:]
    print(f"  drop 3 lowest: gamma {ceil1.skew(z[keep]):+.3f}; drop 3 lowest AND 3 highest: {ceil1.skew(np.sort(z)[3:-3]):+.3f}")
    # relative to the LAW, not the median: how many sit above the law by > 3 sigma? Gaussian expects N*0.00135
    zl = r / s
    print(f"  above the law by >3 sigma: {(zl>3).sum()} (Gaussian expects {N*0.00135:.2f}); below by >3 sigma: {(zl<-3).sum()}")
    print(f"  above the law by >0.2 dex: {(r>0.2).sum()} of {N}; below by >0.2 dex: {(r<-0.2).sum()}")
    for cut in (0.05, 0.2):
        Gc = ceil1.galaxies(a0 * 1, T) if cut == 0.1 else None
    print()
# deep-cut sensitivity: re-run with a modified cut
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ceil1.py')).read()
for cut in ('0.05', '0.2'):
    ns = {'__file__': os.path.abspath('ceil1.py')}; exec(src.replace('gN < 0.1 * a0', f'gN < {cut} * a0').replace('if __name__ == "__main__":', 'if False:'), ns)
    for a0 in (0.94e-10, 1.13e-10):
        G = ns['galaxies'](a0, ns['table1']()); r = np.array([g[1] for g in G]); s = np.array([g[2] for g in G])
        z = (r - np.median(r)) / s
        print(f"cut {cut} a0={a0:.2e}: N={len(z)} gamma={ceil1.skew(z):+.3f} null2.5%={null_lo(len(z)):+.3f}")
