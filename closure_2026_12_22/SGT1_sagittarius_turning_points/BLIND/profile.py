import sys; F=sys.argv[1]; sys.argv=["x"]
from fit2 import *
import glob
A=np.vstack([np.load(f)[:,:15] for f in glob.glob(WORK+"pool_%s_*.npy"%F)]); print(F,len(A),"streams")
for ds in ("mine","phase","belo","hern","min4"):
    o,e=DATA[ds]; er=[math.hypot(a,b) for a,b in zip(e,ACC)]; c=np.array([chi2(r[11:14],r[:11],o,er) for r in A]); out=[]
    for lo,hi in ((8.0,8.5),(8.5,8.7),(8.7,8.85),(8.85,9.0),(9.0,9.2),(9.2,9.4),(9.4,9.55),(9.55,9.7)):
        k=(A[:,5]>=lo)&(A[:,5]<hi); out.append("%.2f-%.2f: %.1f (n%d)"%(lo,hi,c[k].min() if k.any() else np.nan,np.isfinite(A[k,13]).sum()))
    print("  %-6s best %.2f | by lgM "%(ds,c.min()),"  ".join(out))
