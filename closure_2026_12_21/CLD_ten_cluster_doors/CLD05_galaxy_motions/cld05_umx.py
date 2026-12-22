# python3 -I cld05_umx.py SCRATCHDIR  -> SCRATCHDIR/um.npz (not in the repository)
# UniverseMachine DR1 Bolshoi-Planck z=0.1865: galaxies above 10^9 Msun and all hosts; scratch copy for the CLD05 mocks
import numpy as np, os, sys
REPO = os.path.dirname(os.path.abspath(__file__)).split("/closure_2026_12_21")[0]
R=REPO+"/_external_data/universemachine_dr1_bolshoip/sfr_catalog_0.842842.bin"
DT=np.dtype([("id","i8"),("descid","i8"),("upid","i8"),("flags","i4"),("uparent_dist","f4"),("pos","f4",(6,)),("vmp","f4"),("lvmp","f4"),("mp","f4"),("m","f4"),("v","f4"),("r","f4"),("rank1","f4"),("rank2","f4"),("ra","f4"),("rarank","f4"),("A_UV","f4"),("sm","f4"),("icl","f4"),("sfr","f4"),("obs_sm","f4"),("obs_sfr","f4"),("obs_uv","f4"),("empty","f4")],align=True)
mm=np.memmap(R,dtype=DT,mode="r"); n=len(mm); out={k:[] for k in ("id","upid","pos","m","r","v","mp","sm","sfr","fl")}
for i in range(0,n,1500000):
    b=np.array(mm[i:i+1500000]); g=b["sm"]>1e9
    for k in ("id","upid","pos","m","r","v","mp","sm","sfr"): out[k].append(b[k][g].copy())
    out["fl"].append(b["flags"][g].copy())
out={k:np.concatenate(v) for k,v in out.items()}
print("records",n,"galaxies >1e9",len(out["sm"]),"flags",np.unique(out["fl"],return_counts=True)); c=out["upid"]==-1; print("centrals",c.sum(),"hosts Mvir>1e13/h",(c&(out["m"]>1e13)).sum(),">1e14/h",(c&(out["m"]>1e14)).sum(),">5e14/h",(c&(out["m"]>5e14)).sum())
np.savez(sys.argv[1]+"/um.npz",**out)
