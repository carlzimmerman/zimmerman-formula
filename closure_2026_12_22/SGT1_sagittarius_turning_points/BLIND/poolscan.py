import sys; sys.argv=["x"]
from fit2 import *
import glob
for f in sorted(glob.glob(WORK+"pool_*_mine_*.npy")):
    A=np.load(f)[:,:15]; ok=np.isfinite(A[:,13]); print(f.split('/')[-1],len(A),"found",ok.sum())
    for ds,(o,e) in DATA.items():
        er=[math.hypot(a,b) for a,b in zip(e,ACC)]; c=np.array([chi2(r[11:14],r[:11],o,er) for r in A]); k=np.argsort(c)[:5]; print("  %-6s best"%ds,np.round(c[k],2)," numbers of best",np.round(A[k[0],11:14],1)," top10 mean ML %.2f lgM %.2f a %.2f T %.2f d %.2f"%tuple(A[np.argsort(c)[:10]][:,[8,5,6,7,0]].mean(0)))
