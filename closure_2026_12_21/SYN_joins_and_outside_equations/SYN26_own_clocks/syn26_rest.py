"""SYN26, the rest state of n equal clocks on paper: s/(1-s) = y + n s, s = G Q/(n r^2 a0), y = ordinary pull/a0. Checks T2's runs and gives the rows not run to the end. python3 -B syn26_rest.py      Footings never pooled."""
import os,json,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE+"/../SYN25_holder_equation"); os.environ.setdefault("SYN25_SCRATCH",os.environ["SYN26_SCRATCH"]+"/../syn25")
import numpy as np
from syn25_shells import G,A0,GAL,matter,law,rest
out={}
for ft in A0:
    A=A0[ft]
    for M in GAL:
        Qt=GAL[M][1]*M; re=rest(M,GAL[M][0],Qt,A,1500)[1]; R=np.geomspace(2.,.8*re,8); r=np.geomspace(.05,600,20000); Mb=matter(M,GAL[M][0])[1]; y=G*Mb(r)/r**2/A
        for n in (1,2,3,10):
            b=n-1-y; s=(b+np.sqrt(b*b+4*n*y))/(2*n); Q=np.minimum(n*s*A*r*r/G,Qt); Q=np.maximum.accumulate(Q); yr=G*Mb(R)/R**2; d=np.log10((yr+G*np.interp(R,r,Q)/R**2)/law(yr,A)); f=f"{HERE}/parts/t2_{ft}_{n}_{M:.0e}.json"; run=[float(np.abs(np.array(x["d"])-d).max()) for x in json.load(open(f))] if os.path.exists(f) else None; out[f"{ft} {M:.0e} {n}"]=dict(d=d.round(3).tolist(),worst=float(abs(d).max()),runs_differ_by=run); print("REST",ft,f"{M:.0e}","clocks",n,d.round(2),"largest",round(float(abs(d).max()),2),"runs differ by at most",None if run is None else np.round(run,3))
json.dump(out,open(HERE+"/parts/rest_paper.json","w"))
