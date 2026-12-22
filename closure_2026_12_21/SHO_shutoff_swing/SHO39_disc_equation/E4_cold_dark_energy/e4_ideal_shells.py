import numpy as np
def shells(g,rn,mn):
    e=np.interp(np.log(g.rf),np.log(rn),mn); e[0]=0.; return np.diff(e)[:,None]*g.dc[None]/2
