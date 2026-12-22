import sys; sys.argv=["x"]
from fit2 import *
import glob
for F_ in ("B_canonical","B_alt","NFW2"):
    A=np.vstack([np.load(f)[:,:15] for f in glob.glob(WORK+"pool_%s_*.npy"%F_)]); A=A[np.isfinite(A[:,13])]
    for nm,k in (("Cloud free",A[:,8]>=0),("no Cloud",A[:,8]<0.02),("Cloud 1.4-1.6e11",abs(A[:,8]-1.5)<0.1)):
        out=[]
        for acc in ((1.5,5.5,3.0),(1.5,3.0,3.0),(1.5,2.0,2.0)):
            for ds in ("mine","belo"):
                o,e=DATA[ds]; er=[math.hypot(a,b) for a,b in zip(e,acc)]; c=np.sort([chi2(r[11:14],r[:11],o,er) for r in A[k]]) if k.any() else [np.nan]*3; out.append("%s %s: %.1f"%(ds,acc,c[2]))
        print(F_,nm,int(k.sum()),"third-lowest single draw |"," | ".join(out),flush=True)
