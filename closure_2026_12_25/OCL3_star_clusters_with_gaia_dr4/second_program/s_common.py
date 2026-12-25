import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, s_tool as T
P='_external_data/ocl3b/'
def clusters(seen=False,big=False):
    c=pd.read_parquet(P+'clusters.parquet',columns=['id','name','ra','dec','d','MassJ','r50Jpc','rJpc','NJ','logAge50','seen','use','Z','k','probJ','CST'] )
    return c[c.use&(c.seen==seen)&((c.NJ>250)==big)].reset_index(drop=True)
COL=['id','ra','dec','ev','Rpc','phot_g_mean_mag','probability','radial_velocity','radial_velocity_error','pmra_error','pmdec_error','pmra_pmdec_corr','xt','yt']
def stars(c,motions=False,extra=()):
    s=pd.read_parquet(P+'stars.parquet',columns=COL+(['pmra','pmdec'] if motions else [])+list(extra),filters=[('good','==',True),('id','in',c.id.tolist())])
    return s.sort_values('id',kind='stable').reset_index(drop=True)
def kernels(s,c,recipe='main'):
    d=s.id.map(c.set_index('id').d).values; K={}
    for i,(lo,hi) in enumerate(((0,.6),(.6,1.2),(1.2,3))):
        q=(d>lo)&(d<=hi); K[i]=T.kernel(s.phot_g_mean_mag.values[q],d[q],recipe)[:2] if q.sum()>50 else None
    return K
def kbin(d): return 0 if d<=.6 else 1 if d<=1.2 else 2
def pred(c,a,kind='plummer',fm=1.,fr=1.):
    N=np.log10(T.sig(c.MassJ*fm,c.r50Jpc*fr,None,kind)); return N,np.log10(T.sig(c.MassJ*fm,c.r50Jpc*fr,T.A0[a],kind))-N
def design(c): 
    x=np.c_[np.log10(c.MassJ),np.log10(c.r50Jpc),np.log10(c.d)]; return np.c_[np.ones(len(c)),x-x.mean(0)]
share=lambda p:.9/(1+np.exp(-p[-1]))
