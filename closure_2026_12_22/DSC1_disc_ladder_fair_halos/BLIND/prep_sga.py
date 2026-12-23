# keep a small table of atlas galaxies near the 568 Apertif positions (read once)
import pandas as pd, numpy as np, io
B='BLIND_FOLDER/'
def viz(f):
    L=[l.rstrip('\n') for l in open(f) if not l.startswith('#') and l.strip()]
    h=L[0].split('\t'); rows=[[c.strip() for c in l.split('\t')] for l in L[3:]]
    return pd.DataFrame(rows,columns=h)
g=viz(B+'given/galaxies.tsv'); print(len(g))
ra=g['RAJ2000'].astype(float).values; de=g['DEJ2000'].astype(float).values
use=['galaxy','ra','dec','ba','d26','r_sma50','g_mag_sb26','r_mag_sb26','z_mag_sb26','z_leda','ebv','morphtype']
s=pd.read_csv('REPO/_external_data/dtf1_desi_tf/sga.csv',usecols=use)
s=s[s.dec>de.min()-0.2].reset_index(drop=True); print(len(s))
from scipy.spatial import cKDTree
def xyz(r,d):
    r=np.radians(r);d=np.radians(d); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
t=cKDTree(xyz(s.ra.values,s.dec.values)); rad=2*np.sin(np.radians(0.1)/2)
nb=t.query_ball_point(xyz(ra,de),rad)
out=[]
X=xyz(ra,de); Y=xyz(s.ra.values,s.dec.values)
for i,l in enumerate(nb):
    for j in l:
        sep=np.degrees(2*np.arcsin(np.linalg.norm(X[i]-Y[j])/2))*3600
        out.append(dict(AWES=g.AWES[i],sep=sep,**s.iloc[j].to_dict()))
pd.DataFrame(out).to_csv(B+'work/sga_near.csv',index=False); print(len(out))
