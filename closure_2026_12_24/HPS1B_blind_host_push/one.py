from hps1b import *
import time
S={s['name']:s for s in satellites()}
t=time.time(); o=run(S[sys.argv[1]],'canonical',lam=float(sys.argv[2]),Tcap=float(sys.argv[3]),verbose=int(sys.argv[4])); print({k:(round(v,4) if isinstance(v,float) else v) for k,v in o.items()},time.time()-t)
