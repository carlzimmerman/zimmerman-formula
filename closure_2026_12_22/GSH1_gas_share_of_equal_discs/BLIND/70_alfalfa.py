import importlib.util
from core import *
sp_=importlib.util.spec_from_file_location('samp','10_sample.py'); M=importlib.util.module_from_spec(sp_); sp_.loader.exec_module(M)
def rd(f):
    l=[x.rstrip('\n').split('\t') for x in open(GIV+f) if not x.startswith('#') and x.strip()]
    d=pd.DataFrame(l[3:],columns=l[0]).apply(lambda q:pd.to_numeric(q.str.strip(),errors='coerce')); return d
h=rd('alfalfa_a100_haynes2018.tsv'); t1=rd('alfalfa_sdss_durbala2020_t1.tsv'); t2=rd('alfalfa_sdss_durbala2020_t2.tsv')
d=h.merge(t1[['AGC','RAJ2000','DEJ2000','b/a']],on='AGC').merge(t2[['AGC','g-i','logMsT','logMsM']],on='AGC'); print(len(h),len(d))
d=d[d.HI==1]; d=d[(d.Dist>15)&(d.SNR*np.sqrt(d.W50/200)>=12)&(d.e_W50<.2*d.W50)&d['b/a'].notna()&d.logMHI.notna()].reset_index(drop=True)
j,known,sep=M.match(d.RAJ2000,d.DEJ2000,d.Vhel); d['j']=j; d['sep']=sep; d=d[j>=0].reset_index(drop=True)
for k in('lr','inc','ebv','gr','lz'): d['s_'+k]=M.s[k].values[d.j]
q0=.2; d['inc']=np.degrees(np.arccos(np.sqrt(np.clip((d['b/a']**2-q0**2)/(1-q0**2),0,1))))
d=d[(d.inc>=45)&(d.inc<=80)&(np.abs(d.inc-d.s_inc)<=8)].sort_values('sep').drop_duplicates('j').reset_index(drop=True)
f=pd.read_pickle('fashi.pkl'); fu=f[f.fashi_id.isin(set(W['used']))]; A=pd.read_pickle('apertif.pkl')
Pu=np.r_[M.xyz(fu.ra,fu.dec),M.xyz(A.ra,A.dec)]; T=cKDTree(Pu) if False else M.cKDTree(Pu); dd,_=T.query(M.xyz(d.RAJ2000,d.DEJ2000)); d=d[dd>np.radians(2/60)].reset_index(drop=True)
d['ms']=d.s_lr+2*np.log10(d.Dist)-np.log10(2); d['mg']=d.logMHI+L3; d['mt']=np.log10(10**d.ms+10**d.mg); print('ALFALFA discs',len(d)); d.to_pickle('alfalfa.pkl')
m=((d.mt>9)&(d.mt<11.5)).values; sg=np.hypot(d.e_logMHI,.05).values
# DSC2 rule: level -0.046, slope 0.896
S=Sample(d.ms.values[m],d.mg.values[m],sg[m],d.W50.values[m],d.inc.values[m],pool_ms=d.ms.values,pool_mg=d.mg.values,p0=-.046,p1=.896)
V=importlib.util.spec_from_file_location('v','50_variants.py'); vv=importlib.util.module_from_spec(V); V.loader.exec_module(vv)
vv.rec('x16 ALFALFA (DSC2 rule)',S)
S2=Sample(d.ms.values[m],d.mg.values[m],sg[m],d.W50.values[m],d.inc.values[m],pool_ms=d.ms.values,pool_mg=d.mg.values); vv.rec('x16b ALFALFA (GSH1 rule)',S2)
vv.rec('x16c ALFALFA no lean',S,dict(uselean=0))
json.dump(vv.R,open('variants_x16.json','w'),indent=1)
