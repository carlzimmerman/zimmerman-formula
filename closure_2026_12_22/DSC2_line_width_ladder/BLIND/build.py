# DSC2 second reader: sample building, own program
from lib import *
from scipy.spatial import cKDTree
a=tsv("alfalfa_a100_haynes2018.tsv"); t1=tsv("alfalfa_sdss_durbala2020_t1.tsv"); t2=tsv("alfalfa_sdss_durbala2020_t2.tsv")
print(len(a),len(t1),len(t2),a.AGC.duplicated().sum(),t1.AGC.duplicated().sum(),t2.AGC.duplicated().sum())
t1=t1.drop_duplicates('AGC'); t2=t2.drop_duplicates('AGC')
d=a.merge(t1[['AGC','Flag','RAJ2000','DEJ2000','b/a','e_b/a','imag']],on='AGC',how='left').merge(t2[['AGC','iMAG','g-i','logMsT','logMsM']],on='AGC',how='left')
s=pd.read_pickle(os.path.join(HERE,"sga_small.pkl")).reset_index(drop=True)
def xyz(r,de):
    r,de=np.radians(r),np.radians(de); return np.c_[np.cos(de)*np.cos(r),np.cos(de)*np.sin(r),np.sin(de)]
T=cKDTree(xyz(s.ra,s.dec)); has=d.RAJ2000.notna().values
P=xyz(d.RAJ2000.fillna(0),d.DEJ2000.fillna(0))
R=2*np.sin(np.radians(3/60.)/2)
cand=T.query_ball_point(P,R)
idx=np.full(len(d),-1); sep=np.full(len(d),np.nan); 
zc=s.z_leda.values*299792.458; d26=s.d26.values*60; r26=s.r_mag_sb26.values
for i,c in enumerate(cand):
    if not has[i] or not c: continue
    c=np.array(c); ss=np.degrees(2*np.arcsin(np.linalg.norm(T.data[c]-P[i],axis=1)/2))*3600
    ok=(ss<np.maximum(20,d26[c]/4)); z=zc[c]; ok&=(~np.isfinite(z))|(z<=0)|(np.abs(z-d.Vhel.values[i])<600)
    if ok.any():
        j=np.argmin(np.where(ok,ss,1e9)); idx[i]=c[j]; sep[i]=ss[j]
d['sga']=idx; d['sep']=sep
for c in ['ra','dec','pa','ba','sma_sb26','d26','r_sma50','g_mag_sb26','r_mag_sb26','group_mult','group_primary','morphtype','z_leda','sersic','ebv','flux_g','flux_r','shape_r','type']:
    v=s[c].values[np.clip(idx,0,None)]; d['S_'+c]=pd.Series(v).where(idx>=0)
print('matched',(idx>=0).sum(),'two AGC to one atlas entry',pd.Series(idx[idx>=0]).duplicated().sum())
cal=json.load(open(os.path.join(GIV,'apf1_light.json')))['fr']
rm=d.S_r_mag_sb26.where(d.S_r_mag_sb26>0)-2.165*d.S_ebv; gm=d.S_g_mag_sb26.where(d.S_g_mag_sb26>0)-3.214*d.S_ebv
d['gr']=gm-rm; d['logf']=0.4*(22.5-rm)
d['lMs1']=cal['c0']+d.logf+cal['c1']*(d.gr-0.6)+np.log10(0.5)   # at 1 Mpc
def inc(q,q0=0.2): 
    c2=(q**2-q0**2)/(1-q0**2); return np.degrees(np.arccos(np.sqrt(np.clip(c2,0,1))))
d['i1']=inc(d['b/a']); d['i2']=inc(d.S_ba)
d['lq']=d.SNR*np.sqrt(d.W50/200)
used=set(int(x) for x in json.load(open(os.path.join(GIV,'used_in_width.json'))))
d['cal']=d.AGC.isin(used)
d.to_pickle(os.path.join(HERE,'all.pkl'))
steps=[('all',np.ones(len(d),bool)),('code 1',d.HI==1),('line quality 12',d.lq>=12),('D>15',d.Dist>15),('tilt 45-80 SDSS',(d.i1>=45)&(d.i1<=80)),('atlas match',d.sga>=0),('tilts within 8',(d.i1-d.i2).abs()<=8),('W50 err<20%',d.e_W50<0.2*d.W50),('atlas star mass',d.lMs1.notna()),('not in calibration',~d.cal)]
m=np.ones(len(d),bool)
for n,c in steps:
    m&=np.asarray(c); print(f"{n:22s} {m.sum()}")
x=d[m]; lms=x.lMs1+2*np.log10(x.Dist); print('above 11:',(lms>11).sum()); print(x[['Dist','W50','i1','i2','sep','gr']].describe())
print('fallback tractor would add', ((d.HI==1)&(d.lq>=12)&(d.Dist>15)&(d.i1>=45)&(d.i1<=80)&((d.i1-d.i2).abs()<=8)&(d.e_W50<0.2*d.W50)&d.lMs1.isna()&~d.cal).sum())
print('dups in used',x.sga.duplicated().sum(), 'Flag',x.Flag.value_counts().to_dict())
