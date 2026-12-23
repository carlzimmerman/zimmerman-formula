from lib import *
import re
use=['galaxy','ra','dec','pa','ba','d26','r_sma50','morphtype','z_leda','sersic','ebv','flux_g','flux_r','shape_r','type','group_mult','group_primary','sma_sb26']
s=pd.read_csv(SGA,usecols=use); s.to_pickle(os.path.join(HERE,"sga_small.pkl")); print(len(s))
rows=[]
for l in open(os.path.join(GIV,"SPARC_Lelli2016c.mrt")):
    p=l.split()
    if len(p)>=18 and re.match(r'^[A-Z]',p[0]) and p[1].isdigit():
        try: rows.append((p[0],float(p[2]),float(p[5]),float(p[7])))
        except: pass
sp=pd.DataFrame(rows,columns=['galaxy','D','inc','L36']); print(len(sp)); print(sp.head())
m=sp.merge(s,on='galaxy'); m=m[(m.flux_r>0)&(m.flux_g>0)]; print(len(m))
for nm,cor in (('raw',0),('MW corrected',1)):
    fr=m.flux_r*10**(0.4*2.165*m.ebv*cor); fg=m.flux_g*10**(0.4*3.214*m.ebv*cor)
    gr=2.5*np.log10(fr/fg); y=np.log10(m.L36*1e9/m.D**2)-np.log10(fr); x=gr-0.6
    ok=np.isfinite(y)
    for i in range(20):
        A=np.c_[np.ones(ok.sum()),x[ok]]; c=np.linalg.lstsq(A,y[ok],rcond=None)[0]; r=y-c[0]-c[1]*x; sd=r[ok].std(ddof=2); n=(r.abs()<3*sd)
        if (n==ok).all(): break
        ok=n
    print(nm,c,sd,ok.sum())
    r=y-3.4215-0.7547*x; print('  with the given numbers: med',np.median(r),'16-84',np.percentile(r,[16,84]))
