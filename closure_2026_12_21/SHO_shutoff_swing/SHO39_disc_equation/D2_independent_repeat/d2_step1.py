from d2_core import *
G=load(); print("galaxies",len(G),"points",sum(len(g['R']) for g in G),"i<=65:",sum(g['i']<=65 for g in G))
print("mean T out/in",np.mean([g['T'][2,2][g['R']>=2*g['Rd']].mean() for g in G if (g['R']>=2*g['Rd']).any()]),np.mean([g['T'][2,2][g['R']<2*g['Rd']].mean() for g in G if (g['R']<2*g['Rd']).any()]))
for n in ("step","second"):
    for s in SEL: show(n,s,run(G,s,noise=n))
