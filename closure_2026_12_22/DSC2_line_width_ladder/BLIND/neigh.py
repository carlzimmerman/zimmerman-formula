# neighbours inside ALFALFA's beam: atlas galaxies and other ALFALFA sources; redshift stretch
from lib import *
from scipy.spatial import cKDTree
d=pd.read_pickle(os.path.join(HERE,'all.pkl')); s=pd.read_pickle(os.path.join(HERE,'sga_small.pkl')).reset_index(drop=True)
def xyz(r,de):
    r,de=np.radians(r),np.radians(de); return np.c_[np.cos(de)*np.cos(r),np.cos(de)*np.sin(r),np.sin(de)]
P=xyz(d.RAJ2000.fillna(0),d.DEJ2000.fillna(0)); T=cKDTree(xyz(s.ra,s.dec)); A=cKDTree(P)
cz=s.z_leda.values*299792.458; f=s.flux_r.values
for th,nm in ((1.75,'nbA'),(3.5,'nbB'),(6.0,'nbC')):
    R=2*np.sin(np.radians(th/60)/2); c1=T.query_ball_point(P,R); c2=A.query_ball_point(P,R); n=np.zeros(len(d)); m=np.zeros(len(d))
    for i in range(len(d)):
        if d.sga.values[i]<0: continue
        for j in c1[i]:
            if j==d.sga.values[i]: continue
            ok=(not np.isfinite(cz[j])) or cz[j]<=0 or abs(cz[j]-d.Vhel.values[i])<1000
            if ok and f[j]>0.05*max(d.S_flux_r.values[i],1): n[i]+=1
        for j in c2[i]:
            if j!=i and abs(d.Vhel.values[j]-d.Vhel.values[i])<1000: m[i]+=1
    d[nm]=n; d[nm+'2']=m; print(nm,(n>0).sum(),(m>0).sum())
d.to_pickle(os.path.join(HERE,'all.pkl'))
