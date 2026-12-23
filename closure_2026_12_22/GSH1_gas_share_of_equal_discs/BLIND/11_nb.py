import sys; sys.path.insert(0,'BLIND_FOLDER/work')
import importlib; m=importlib.import_module('10_sample'); import numpy as np, pandas as pd
n=pd.read_pickle('sample_all.pkl'); L=m.T.query_ball_point(m.S[n.j.values],np.radians(3/60.)); cz=n.v_opt.values;j=n.j.values
R={}
for V in(500,600,1000,1500):
  for noz in(0,1):
    o=np.zeros(len(n),bool)
    for k,l in enumerate(L):
        l=np.array([q for q in l if q!=j[k]],int)
        if len(l): o[k]=((m.hz[l]&(np.abs(m.z_s[l]-cz[k])<V))|((~m.hz[l]) if noz else False)).any()
    R[(V,noz)]=o; print(V,noz,(~o).sum(),((~o)&(n.mt>9)&(n.mt<11.5)).sum())
n['nb_z']=n.nb; n['nb']=R[(500,1)]; n.to_pickle('sample_all.pkl')
