import pandas as pd, numpy as np, json
from scipy.spatial import cKDTree
def rd(f):
    L=[l for l in open('../given/'+f).read().split('\n') if l and not l.startswith('#')]
    h=[x.strip() for x in L[0].split('\t')]
    d=pd.DataFrame([[x.strip() for x in l.split('\t')] for l in L[3:]],columns=h)
    return d.apply(pd.to_numeric,errors='coerce')
a=rd('alfalfa_a100_haynes2018.tsv'); t1=rd('alfalfa_sdss_durbala2020_t1.tsv'); t2=rd('alfalfa_sdss_durbala2020_t2.tsv')
print(len(a),len(t1),len(t2), a.AGC.duplicated().sum(),t1.AGC.duplicated().sum(),t2.AGC.duplicated().sum())
d=a.merge(t1[['AGC','Flag','RAJ2000','DEJ2000','b/a','e_b/a']],on='AGC').merge(t2[['AGC','g-i','logMsT','logMsM','e_logMsM']],on='AGC')
s=pd.read_pickle('sga.pkl').reset_index(drop=True)
def xyz(ra,de):
    ra=np.radians(ra);de=np.radians(de);return np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]
T=cKDTree(xyz(s.ra,s.dec)); 
dd,ii=T.query(xyz(d.RAJ2000,d.DEJ2000),k=6,distance_upper_bound=np.radians(600/3600))
sep=np.degrees(dd)*3600
best=np.full(len(d),-1); bs=np.full(len(d),np.nan)
z=s.z_leda.values; d26=s.d26.values*60
cz=d.Vhel.values
for k in range(6):
    ok=np.isfinite(sep[:,k]); j=np.where(ok,ii[:,k],0)
    lim=np.maximum(20,0.25*d26[j])
    zz=z[j]; zok=(zz<-1)|(abs(zz*299792.458-cz)<600)
    g=ok&(sep[:,k]<lim)&zok&(best<0)
    best[g]=ii[g,k]; bs[g]=sep[g,k]
d['sga']=best; d['sep']=bs
m=d[d.sga>=0].copy(); q=s.loc[m.sga.values].reset_index(drop=True); m=m.reset_index(drop=True)
m['ba_sga']=q.ba; m['g']=q.g_mag_sb26; m['r']=q.r_mag_sb26; m['ebv']=q.ebv; m['z_leda']=q.z_leda; m['morph']=q.morphtype
print('matched to atlas',len(m),'duplicate atlas',m.sga.duplicated().sum(),'no atlas z',(m.z_leda<-1).sum())
cal=json.load(open('../given/apf1_light.json'))['fr']; used=set(int(x) for x in json.load(open('../given/used_in_width.json')))
import sys; q0=float(sys.argv[1])
def inc(b): return np.degrees(np.arccos(np.sqrt(np.clip((b**2-q0**2)/(1-q0**2),0,1))))
m['i_sdss']=inc(m['b/a']); m['i_sga']=inc(m.ba_sga)
ok=(m.g>0)&(m.r>0)
Ag,Ar=3.214*m.ebv,2.165*m.ebv
gr=(m.g-Ag)-(m.r-Ar)
m['gr']=gr
m['lms']=np.where(ok,np.log10(0.5)+cal['c0']+(22.5-m.r+Ar)/2.5+cal['c1']*(gr-0.6)+2*np.log10(m.Dist),np.nan)
m['lgas']=np.log10(1.33)+m.logMHI
cuts=[('code1',m.HI==1),('quality',m.SNR*np.sqrt(m.W50/200)>=12),('D>15',m.Dist>15),('tilt',(m.i_sdss>=45)&(m.i_sdss<=80)),('tilts agree',abs(m.i_sdss-m.i_sga)<=8),('eW',m.e_W50/m.W50<0.2),('lms',np.isfinite(m.lms)),('not used',~m.AGC.isin(used))]
k=np.ones(len(m),bool)
for n,c in cuts: k&=c.values; print(n,k.sum())
c=m[k].copy()
c['lb']=np.log10(10**c.lms+10**c.lgas)
print('n',len(c),'star>1e11',(c.lms>11).sum(),'ord>9.5',(c.lb>9.5).sum(),'dup atlas',c.sga.duplicated().sum(),'flag',c.Flag.value_counts().to_dict())
print('lms-McGaugh',(c.lms-c.logMsM).describe().to_dict(),'nan McG',c.logMsM.isna().sum())
print('fracDist err',(c.e_Dist/c.Dist).describe().to_dict())
print(np.histogram(c.lb,np.arange(8.5,12,.25)))
c.to_pickle('sample_q%s.pkl'%sys.argv[1])
