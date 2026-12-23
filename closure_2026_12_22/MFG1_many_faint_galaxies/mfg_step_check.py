import sys,os,time,json,numpy as np
sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.argv.append("--compiled")
import mfg_grid as g
cal=json.load(open(os.path.join(g.HERE,"mfg_calibration.json"))); z=np.load("cache/pool_S_canonical_base.npz")["R"]
t=time.process_time(); o,x0=g.grid("S","canonical","base",cal,[(1,0),(2,2),(4,3)],160); print("processor time %.1f s"%(time.process_time()-t))
for k,(i,j) in enumerate([(1,0),(2,2),(4,3)]): print((i,j)); print(np.round(np.median(o[k],-1)[[1,3],:],2)); print(np.round(np.median(z[i,j],-1)[[1,3],:],2))
o,x0=g.grid("S","canonical","base",cal,[(2,0),(4,3)],160,off=True); print("friction off, end over start:"); print(np.round(np.median(o,-1).mean(2)/np.median(x0,-1).mean(2),2))
