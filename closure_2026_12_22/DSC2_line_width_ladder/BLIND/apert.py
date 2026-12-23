# do resolved outer speeds (Apertif) show the same dependence on gas share and colour? uses only the raw tables in given/
from model import *
from scipy.spatial import cKDTree
s=pd.read_pickle('sga_small.pkl').reset_index(drop=True); g=tsv('galaxies.tsv'); k=tsv('kinem.tsv')
def xyz(r,de):
    r,de=np.radians(r),np.radians(de); return np.c_[np.cos(de)*np.cos(r),np.cos(de)*np.sin(r),np.sin(de)]
T=cKDTree(xyz(s.ra,s.dec)); q=T.query(xyz(g.RAJ2000,g.DEJ2000)); sep=np.degrees(q[0])*3600; m=sep<np.maximum(20,s.d26.values[q[1]]*15)
S=s.iloc[q[1]].reset_index(drop=True); D=g['Dcf4-1'].values; mhi=g.MHI.values; print('MHI median',np.nanmedian(mhi)); lh=mhi if np.nanmedian(mhi)>5 else np.log10(mhi*1e9)
cal=json.load(open(os.path.join(GIV,'apf1_light.json')))['fr']; rm=S.r_mag_sb26.where(S.r_mag_sb26>0)-2.165*S.ebv; gm=S.g_mag_sb26.where(S.g_mag_sb26>0)-3.214*S.ebv; gr=(gm-rm).values
l=cal['c0']+0.4*(22.5-rm.values)+cal['c1']*(gr-.6)+np.log10(.5)+2*np.log10(D)
last=k.sort_values('rad-arcsec').groupby('AWES').last(); V=last.Vcirc.reindex(g.AWES).values; R=last['rad-arcsec'].reindex(g.AWES).values/206265*D*1e3; nr=k.groupby('AWES').size().reindex(g.AWES).values
F=logV('law',l,lh,R,9.36e-11,{'x':0}); ok=m&np.isfinite(F)&(g.IncKin.values>=40)&(g.IncKin.values<=80)&(g.Inter.values==0)&(nr>=3)&(V>0); y=np.log10(V)-F; gs=lh-l; mb=np.log10(10**l+1.33*10**lh)
print('used',ok.sum(),'median miss',np.median(y[ok]))
for lab,v,E in (('gas share',gs,[-2.5,-.7,-.4,-.1,.3,2]),('g-r',gr,[0,.4,.5,.6,.7,1.2])):
    for a,b in zip(E[:-1],E[1:]):
        t=f'{lab} {a:5.1f} to {b:5.1f}'
        for lo,hi in ((9,10),(10,10.6),(10.6,11.7)):
            i=ok&(v>=a)&(v<b)&(mb>=lo)&(mb<hi); t+=f'  [{lo}-{hi}] n {i.sum():3d} '+(f'{np.median(y[i]):+.3f}+-{1.25*1.48*np.median(np.abs(y[i]-np.median(y[i])))/np.sqrt(i.sum()):.3f}' if i.sum()>7 else '   -   ')
        print(t)
