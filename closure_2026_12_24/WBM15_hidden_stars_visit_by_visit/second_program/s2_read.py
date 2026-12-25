"""Second program, step 1: own reader. One visit = weighted mean of the AF1..AF9 positions used by Gaia's solution.  python3 -B s2_read.py part nparts
Choice: inside a visit, CCD positions more than 5 robust widths (and 5 stated errors) from the visit's middle are dropped."""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import sys, glob, gzip, csv, json
import numpy as np
csv.field_size_limit(10**9)
ROOT=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),"../../..")); OUT=os.path.join(ROOT,"_external_data/wbm15_second")
part,n=int(sys.argv[1]),int(sys.argv[2]); F=sorted(glob.glob(os.path.join(ROOT,"real_research/data/widebinaries/dr4ea1/raw/*.ecsv.gz")))[part::n]
YR=365.25*86400e9; rows=[]; bad=0; ref={}
def arr(s): return np.array([np.nan if v is None else v for v in json.loads(s)],float)
for f in F:
    with gzip.open(f,"rt") as h:
        for r in csv.DictReader(x for x in h if x[0]!="#"):
            try:
                x=arr(r["centroid_pos_al"])[1:10]; e=arr(r["centroid_pos_error_al"])[1:10]; u=np.array(json.loads(r["used_by_agis_al"])[1:10])==True
                if not u.any(): continue
                t=np.array([np.nan if v is None else v-236682000000000000 for v in json.loads(r["obs_time_tcb"])],float)[1:10]; th=np.radians(arr(r["scan_pos_angle"])[1:10])
                bc=float(r["obs_time_bary_corr"]); pf=float(r["parallax_factor_al"])
            except (ValueError,TypeError): bad+=1; continue
            k=u&np.isfinite(x)&np.isfinite(e)&(e>0)&np.isfinite(t)&np.isfinite(th)
            if not k.any(): bad+=1; continue
            if k.sum()>=4:
                m=np.median(x[k]); s=1.4826*np.median(np.abs(x[k]-m)); k&=np.abs(x-m)<=5*np.maximum(s,e)
            w=1/e[k]**2; W=w.sum(); m=(w*x[k]).sum()/W; sid=int(r["source_id"])
            c=(r["ra0"],r["dec0"]); 
            if ref.setdefault(sid,c)!=c: raise SystemExit("reference point moves")
            rows.append((sid,((w*t[k]).sum()/W+bc)/YR,(w*np.sin(th[k])).sum()/W,(w*np.cos(th[k])).sum()/W,pf,m,W**-.5,k.sum(),((x[k]-m)**2).sum(),(e[k]**2).sum(),r["multipeak"]=="True",r["blended"]=="True"))
c=list(zip(*rows)); names="sid t s c f w e n ss se2 multi blend".split()
np.savez(os.path.join(OUT,"visits_%d.npz"%part),ref_sid=np.array(list(ref)),ref=np.array([[float(a) for a in v] for v in ref.values()]),**{k:np.array(v) for k,v in zip(names,c)})
print(part,len(F),"files",len(rows),"visits",len(ref),"stars, unreadable",bad)
