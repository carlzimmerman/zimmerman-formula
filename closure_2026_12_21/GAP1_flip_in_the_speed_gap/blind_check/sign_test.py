"""Which signs of e1,e2 give a tangential signal round lenses? All four, log M* 11.1 to 11.5 centrals, 60 to 250 kpc."""
import numpy as np
from common import *
W=np.load(TMP+'W.npz'); q=W['central']&(W['m']>11.1)&(W['m']<11.5)
for reg in('north','south'):
    s=load_src(reg); k=np.flatnonzero(q&(W['south']==(reg=='south')))
    for s1 in(1,-1):
        for s2 in(1,-1):
            o=stack(s,W['ra'][k],W['dec'][k],W['z'][k],s1=s1,s2=s2)[:,RING].sum((0,1),dtype=float)
            e=np.sqrt(o[4])/o[0]; print(reg,'signs',s1,s2,'tangential %.2f cross %.2f +- %.2f Msun/pc2'%(o[1]/o[0],o[2]/o[0],e),len(k),flush=True)
