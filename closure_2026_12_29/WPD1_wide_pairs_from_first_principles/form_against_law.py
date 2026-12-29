"""How far is the formula used in our readings from the full law, for the pairs we really have? Separations and masses only; no motion is read.
Contrast = mean ln speed boost of pairs under a0 minus that of pairs at 4 to 60 a0 (they set the scale)."""
import numpy as np
from wpd1 import *
z=np.load('../../_external_data/wbm20/census.npz'); s,M=z['s'],z['M1']+z['M2']; reg=dict(can=(.1614,1.4647),alt=(.1917,1.1513)); c,w=leggauss(4); c=(c+1)/2; w=w/2
for f,a0 in A0.items():
    lg=np.linspace(np.log(.03),np.log(100),16); d0=np.sqrt(G*1.5*MS/a0)
    full=[np.log(sum(wi*boost(1.5*MS,1.,d0/np.exp(l/2),a0,GE,np.arccos(ci),rmax=1e3,nt=48,nph=16,nr=260) for ci,wi in zip(c,w)))/2 for l in lg]
    y=G*M*MS/(1.273*s*KAU)**2/a0; yy=G*M*MS/(s*KAU)**2/a0      # true distance about 1.27 s
    F=np.interp(np.log(y),lg,full); R=np.log(1+reg[f][0]*reg[f][1]/(reg[f][1]+y)); wk,st=yy<1,(yy>4)&(yy<60)
    a,b=F[wk].mean()-F[st].mean(),R[wk].mean()-R[st].mean()
    print("%s: weak %d, strong %d | boost of speed, weak: full %.3f form %.3f; strong: full %.3f form %.3f | contrast full %.3f form %.3f, ratio %.2f"%(f,wk.sum(),st.sum(),F[wk].mean(),R[wk].mean(),F[st].mean(),R[st].mean(),a,b,a/b),flush=True)
