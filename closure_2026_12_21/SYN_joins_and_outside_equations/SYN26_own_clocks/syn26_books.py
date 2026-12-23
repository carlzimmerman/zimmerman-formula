"""SYN26, S5 with numbers: what one clock's push energy costs against what a falling halo has. python3 -B syn26_books.py
For the resting law halo (charge X times the ordinary matter): self-pull energy W, push energy U, energy of the pull of the ordinary matter; for the same charge in an ordinary halo at the same radii: heat T = (W + V)/2 with V = Int r x ordinary pull dq. Footings never pooled; kappa = 1/2 FITTED."""
import os,json; os.environ.setdefault("SYN25_SCRATCH",os.environ["SYN26_SCRATCH"]+"/../syn25")
import sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE+"/../SYN25_holder_equation")
import numpy as np
from syn25_shells import G,A0,GAL,matter,rest
MS=1.98892e43; out=[]
for ft in A0:
    A=A0[ft]
    for M in GAL:
        a,Mb=matter(M,GAL[M][0]); N=4000; r,re=rest(M,GAL[M][0],GAL[M][1]*M,A,N); q=(np.arange(N)+.5)/N*GAL[M][1]*M; dq=GAL[M][1]*M/N; W=float((G*q/r*dq).sum()); V=float((G*Mb(r)/r*dq).sum()); x=np.concatenate([np.geomspace(r[0],re,6000),np.geomspace(re,300*re,6000)[1:]]); Q=np.interp(x,r,q); s=G*Q/x**2/A; w=-s-np.log1p(-np.minimum(s,.999)); U=float(np.trapz(A*A/G*x*x*w,x)); T=(W+V)/2
        d=dict(footing=ft,M=M,W=W*MS,V=V*MS,U=U*MS,heat=T*MS,U_over_W=U/W,U_over_heat=U/T,largest_s=float(s.max())); out.append(d); print("BOOKS",ft,f"{M:.0e}","self-pull %.1e push %.1e heat of the same halo unheld %.1e erg"%(W*MS,U*MS,T*MS),"push/self-pull",round(U/W,2),"push/heat",round(U/T,2),"largest field over a0",round(d["largest_s"],2))
json.dump(out,open(f"{HERE}/parts/books.json","w"))
