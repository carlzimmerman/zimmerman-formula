# rebuild the width-to-speed sample and ask whether its leftovers hang on colour, type or gas share
from model import *
import re,glob
from scipy.spatial import cKDTree
d=ALL.copy(); s=pd.read_pickle(os.path.join(HERE,'sga_small.pkl'))
d['S_galaxy']=pd.Series(s.reset_index(drop=True).galaxy.values[np.clip(d.sga.values,0,None)],index=d.index).where(d.sga>=0); c=d[d.cal].copy(); print('calibration ids',len(c))
sp={}
for l in open(os.path.join(GIV,"SPARC_Lelli2016c.mrt")):
    p=l.split()
    if len(p)>=18 and re.match(r'^[A-Z]',p[0]) and p[1].isdigit(): sp[p[0]]=dict(D=float(p[2]),inc=float(p[5]),L=float(p[7]),MHI=float(p[13]),Q=int(p[17]),Vf=float(p[15]))
def nn(g):
    m=re.match(r'^([A-Z]+)0*([0-9]+.*)$',g); return (m.group(1)+m.group(2)) if m else g
spn={nn(k):k for k in sp}
g=tsv('galaxies.tsv'); k=tsv('kinem.tsv')
def xyz(r,de):
    r,de=np.radians(r),np.radians(de); return np.c_[np.cos(de)*np.cos(r),np.cos(de)*np.sin(r),np.sin(de)]
T=cKDTree(xyz(g.RAJ2000,g.DEJ2000)); rows=[]
for i,r in c.iterrows():
    nm=None
    if isinstance(r.S_galaxy,str) and nn(r.S_galaxy) in spn: nm=spn[nn(r.S_galaxy)]
    elif 'UGC%d'%r.AGC in spn: nm=spn['UGC%d'%r.AGC]
    if nm:
        a=np.loadtxt(glob.glob(os.path.join(GIV,'sparc_data',nm+'_rotmod.dat'))[0]); rows.append(dict(AGC=r.AGC,src='S',nm=nm,V=a[-1,1],R=a[-1,0],inc=sp[nm]['inc'],D=sp[nm]['D'],lMs=np.log10(sp[nm]['L']*1e9*0.5),lMHI=np.log10(sp[nm]['MHI']*1e9),Q=sp[nm]['Q'],flag=1,Vmax=a[:,1].max())); continue
    if np.isfinite(r.RAJ2000):
        q=T.query(xyz(np.array([r.RAJ2000]),np.array([r.DEJ2000])))
        if np.degrees(q[0][0])*60<1.0:
            G1=g.iloc[q[1][0]]; kk=k[k.AWES==G1.AWES].sort_values('rad-arcsec'); rows.append(dict(AGC=r.AGC,src='A',nm=G1.AWES,V=kk.Vcirc.values[-1],R=np.nan,inc=kk.inc.median(),D=G1['Dcf4-1'],lMs=np.nan,lMHI=G1.MHI,Q=G1.AccepFlag,flag=1-G1.Inter,Vmax=kk.Vcirc.max())); continue
    rows.append(dict(AGC=r.AGC,src='?'))
m=c.merge(pd.DataFrame(rows),on='AGC'); print(m.src.value_counts().to_dict())
m['x']=np.log10(m.W50/(2*np.sin(np.radians(m.inc))))-np.log10(150); m['y']=np.log10(m.V/150)
m=m[np.isfinite(m.y)&(m.inc>=45)&(m.lq>=12)&(m.flag==1)]; print('kept',len(m),m.src.value_counts().to_dict())
for lab,q in (('all',m),('S',m[m.src=='S']),('A',m[m.src=='A'])):
    p=np.polyfit(q.x,q.y,1); r=q.y-np.polyval(p,q.x); print(lab,len(q),'my own simple fit: at 150',round(p[1],3),'slope',round(p[0],3),'rms',round(r.std(),3)); r0=q.y-PR['p0']-PR['p1']*q.x; print('    given rule: median leftover',round(r0.median(),3),'rms',round(r0.std(),3))
m['res']=m.y-PR['p0']-PR['p1']*m.x; m['gi']=m['g-i']; m['lms']=m.lMs1+2*np.log10(m.Dist); m['gs']=m.logMHI-m.lms
ok=m.res.abs()<0.15; q=m[ok]
for v in ('gi','gr','gs','S_sersic','lms'):
    f=np.isfinite(q[v]); A=np.c_[np.ones(f.sum()),q.x[f],q[v][f]-q[v][f].median()]; co,_,_,_=np.linalg.lstsq(A,q.y[f],rcond=None); r=q.y[f]-A@co; e=np.sqrt(np.diag(np.linalg.inv(A.T@A))*r.var(ddof=3)); print(f"  speed against width and {v:8s}: slope on it {co[2]:+.3f} +- {e[2]:.3f} (n {f.sum()}), width slope {co[1]:.3f}")
S=m[m.src=='S']; print('SPARC in both: ALFALFA minus SPARC, medians: distance',round(float(np.median(np.log10(S.Dist/S.D))),3),'gas at same distance',round(float(np.median(S.logMHI-S.lMHI-2*np.log10(S.Dist/S.D))),3),'stars at same distance',round(float(np.median(S.lms-S.lMs-2*np.log10(S.Dist/S.D))),3))
A=m[m.src=='A']; print('Apertif: distance',round(float(np.nanmedian(np.log10(A.Dist/A.D))),3),'gas at same distance',round(float(np.nanmedian(A.logMHI-A.lMHI-2*np.log10(A.Dist/A.D))),3))
# law on them: with own data, and with catalogue data
for lab,q in (('S',S),('A',A)):
    F1=logV('law',q.lms.values,q.logMHI.values,1.1*.5*10**(.506*q.logMHI.values-3.293),9.36e-11,{'x':0}); f=np.isfinite(F1)
    print(lab,'law miss with measured outer speed, catalogue masses',round(float(np.median((np.log10(q.V)-F1)[f])),3),' with width speed at the same tilt',round(float(np.median((np.log10(150)+PR['p0']+PR['p1']*q.x-F1)[f])),3),end='')
    if lab=='S': F2=logV('law',q.lMs.values,q.lMHI.values,q.R.values,9.36e-11,{'x':0}); print('  SPARC masses and ring',round(float(np.median(np.log10(q.V)-F2)),3))
    else: print()
print(m[['AGC','nm','src','W50','inc','i1','V','Vmax','res','gi','gs']].sort_values('res').to_string())
