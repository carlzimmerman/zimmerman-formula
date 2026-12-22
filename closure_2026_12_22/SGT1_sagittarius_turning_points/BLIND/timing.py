from sgt import *
import time
wl=phase(LMC_EQ,49.6,262.,1.91,0.23); ws=phase(SGR_EQ,26.5,142.,-2.692,-1.359); v2=field("B_canonical")
for ml in (0.,1.5e11):
  for M,a,T in ((1e9,1.0,3.0),(3e9,1.5,3.0)):
    for s in (1,2):
        c=time.process_time(); t=time.time(); o,inf=simulate(v2,ws,wl,ml,M,a,T,3000,s,dtmyr=2.0); c1=time.process_time(); ans,res,B=measure_sim(o,full=True); print("ml %.1e M %.1e a %.1f T %.1f steps %d cpu %.2f wall %.2f meas %.3f"%(ml,M,a,T,inf['nst'],c1-c,time.time()-t,time.process_time()-c1),np.round(ans,2),[tuple(np.round(z,1)) if z else None for z in res],"stars/arm",[int(b[3].sum()) for b in B],"in 5kpc",int((np.linalg.norm(o['x']-o['c'],axis=1)<5).sum()),flush=True)
