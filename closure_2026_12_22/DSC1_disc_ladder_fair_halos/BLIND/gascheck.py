from lad import *
P=load_P(20,85,None); P=P[P.edge==0]; r=np.log10(P.mgp/P.mg)
print(len(P)); ci=np.log10(np.cos(np.radians(P.inc)))
b=np.digitize(P.inc,[20,35,45,55,65,75,85]); print('median profile/total by tilt'); 
for k in range(1,7): print(k,(b==k).sum(),round(np.median(r[b==k]),3),round(np.median(ci[b==k]),3))
print('by size in beams'); 
q=np.digitize(P.nr,[3,4,5,6,8,20])
for k in range(1,6): print(k,(q==k).sum(),round(np.median(r[q==k]),3), round(np.median((P.R/P.bmaj)[q==k]),2))
g=viz(GV+'galaxies.tsv'); g['DHI']=num(g.DHI);g['MHI']=num(g.MHI); m=P.merge(g[['AWES','DHI','MHI']],left_on='name',right_on='AWES'); 
print('DHI/2 over outer ring', m.DHI.notna().sum(), np.nanquantile(m.DHI/2/m.R,[.1,.5,.9]))
# HI size-mass relation: log DHI=0.506 log MHI -3.293
print('DHI over Wang16', np.nanquantile(np.log10(m.DHI)-(0.506*np.log10(m.MHI*1e9)-3.293),[.1,.5,.9]))
# sigma at last ring/first
d=viz(GV+'density.tsv'); d['SigmaHI']=num(d.SigmaHI); d['r']=num(d['rad-arcsec']); l=d.groupby('AWES').SigmaHI.last(); print('last ring Sigma', l.quantile([.1,.5,.9]).values)
kk=viz(GV+'kinem.tsv'); kk['r']=num(kk['rad-arcsec']); print('last density r/last kin r', (d.groupby('AWES').r.max()/kk.groupby('AWES').r.max()).describe())
# exponential tail
print('exp-tail extra', )
out=[]
for n,x in d.groupby('AWES'):
    if n not in set(P.name): continue
    s=x.SigmaHI.values; rr=x.r.values
    if len(s)<3 or s[-1]>=s[-2]: continue
    h=(rr[-1]-rr[-2])/np.log(s[-2]/s[-1]); tail=2*np.pi*h*(rr[-1]+h)*s[-1]
    tri=np.trapezoid(2*np.pi*np.r_[0,rr]*np.r_[s[0],s],np.r_[0,rr]); out.append((tri+tail)/tri)
print(np.quantile(np.log10(out),[.1,.5,.9]))
