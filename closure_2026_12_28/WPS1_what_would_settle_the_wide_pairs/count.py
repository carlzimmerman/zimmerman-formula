import sys; sys.argv=['x',sys.argv[1]]; from wps1 import *
print(foot,'boost (speed) for weak pairs', np.percentile(boost(M,C['s'])[weak],[5,50,95]).round(3),' strong', np.percentile(boost(M,C['s'])[strong],[5,50,95]).round(3))
for g in (10,11,12,13,14,15,17):
    print(g, *[f'd<{D}: {int((weak&(faint<g)&(C["d"]<D)).sum())}/{int((strong&(faint<g)&(C["d"]<D)).sum())}' for D in (100,150,200,300,500)])
