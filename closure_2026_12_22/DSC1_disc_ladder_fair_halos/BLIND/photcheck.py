from lad import *
n=pd.read_csv('sga_near2.csv'); n['rf']=22.5-2.5*np.log10(n.flux_r.clip(lower=1e-3)); n['gf']=22.5-2.5*np.log10(n.flux_g.clip(lower=1e-3))
P=load_P(40,80,None); m=P.merge(n,left_on='name',right_on='AWES',suffixes=('','_n')); m=m[abs(m.sepn-m.sep)<1e-3]
m['dr']=m.r_mag_sb26-m.rf; m['dg']=m.g_mag_sb26-m.gf; m['gz']=m.r_mag_sb26-m.z_mag_sb26
m['ylaw']=np.log10(m.V)-mk('law','canonical').logV(m); m['lms']=np.log10(m.ms); m['ly']=np.log10(m.V)-lM_count(np.log10(m.ms+m.mg))/3
print('sb26 minus tractor r mag',m.dr.quantile([.02,.1,.5,.9,.98]).round(2).values)
bad=m[(m.dr.abs()>1)|(m.gr<0.0)|(m.gr>1.05)|((m.gr-(m.gf-m.rf-1.049*m.ebv)).abs()>0.3)|(m.gz.abs()>1)|(m.gz<-0.05)]
print(bad[['name','alt2','inc','ip','V','lms','gr','dr','dg','gz','type','ylaw']].round(3).to_string())
