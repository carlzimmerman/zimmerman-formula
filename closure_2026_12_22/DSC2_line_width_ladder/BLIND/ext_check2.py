from lib import *
import re
use=['galaxy','ra','dec','pa','ba','sma_sb26','d26','r_sma50','g_mag_sb26','r_mag_sb26','z_mag_sb26','group_mult','group_primary','morphtype','z_leda','sersic','ebv','flux_g','flux_r','flux_w1','shape_r','type']
s=pd.read_csv(SGA,usecols=use); s.to_pickle(os.path.join(HERE,"sga_small.pkl"))
rows=[]
for l in open(os.path.join(GIV,"SPARC_Lelli2016c.mrt")):
    p=l.split()
    if len(p)>=18 and re.match(r'^[A-Z]',p[0]) and p[1].isdigit(): rows.append((p[0],float(p[2]),float(p[5]),float(p[7]),int(p[17])))
sp=pd.DataFrame(rows,columns=['galaxy','D','inc','L36','Q'])
m=sp.merge(s,on='galaxy'); print(len(m))
print(m[['g_mag_sb26','r_mag_sb26','z_mag_sb26','flux_g','flux_r','flux_w1']].apply(lambda c:(c>0).sum()))
def fit(fr,gr,lab,clip):
    y=np.log10(m.L36*1e9/m.D**2)-np.log10(fr); x=gr-0.6
    ok=np.isfinite(y)&np.isfinite(x); n0=ok.sum()
    for i in range(30):
        A=np.c_[np.ones(ok.sum()),x[ok]]; c=np.linalg.lstsq(A,y[ok],rcond=None)[0]; r=y-c[0]-c[1]*x; sd=r[ok].std(); n=(r.abs()<clip*sd)
        if (n==ok).all(): break
        ok=n
    print(f"{lab:32s} clip {clip} c0 {c[0]:.4f} c1 {c[1]:.4f} sd {sd:.4f} used {ok.sum()} of {n0}")
for clip in (2.5,3,3.5):
  for cor in (0,1):
    ar,ag=2.165*m.ebv*cor,3.214*m.ebv*cor
    fr=m.flux_r.where(m.flux_r>0)*10**(0.4*ar); fg=m.flux_g.where(m.flux_g>0)*10**(0.4*ag)
    fit(fr,2.5*np.log10(fr/fg),f'tractor cor{cor}',clip)
    rm=m.r_mag_sb26.where(m.r_mag_sb26>0)-ar; gm=m.g_mag_sb26.where(m.g_mag_sb26>0)-ag
    fit(10**(0.4*(22.5-rm)),gm-rm,f'sb26 cor{cor}',clip)
