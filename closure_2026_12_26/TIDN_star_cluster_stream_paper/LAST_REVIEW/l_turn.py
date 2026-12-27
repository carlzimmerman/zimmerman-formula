"""Own check on the lane's stored Newton clusters: the same plain slopes read against the fixed sky and in the frame that turns with the cluster; and how far the cluster leans. Also the pull at the doors of the 664 real clusters."""
import numpy as np, l_real as R0
from tid1_lib import Library, OM, TX, GN
L=Library("",tmin=100.,step=3); rows=[]
for x,v,M in zip(L.X,L.V,L.M):
    if M<60: continue
    rt=(GN*M/TX)**(1/3); u=v.copy(); u[:,0]+=OM*x[:,1]; u[:,1]-=OM*x[:,0]     # back into the turning frame
    o=[]
    for a,h in ((0,1),(1,0)):
        k=(np.hypot(x[:,a],x[:,2])<rt); inn=k&(np.linalg.norm(x,axis=1)<rt)
        for w in (v,u):
            for s in (k,inn):
                y=w[s,a]-np.median(w[s,a]); g=abs(y)<1.5; o.append(1e3*R0.slope(np.c_[x[s][g,a],x[s][g,2]],y[g])[0][0] if g.sum()>20 else np.nan)
        o.append(np.cov(x[k,0],x[k,1])[0,1]/np.var(x[k,a]))
    rows.append(o)
q=np.nanmean(rows,0); n=len(rows)
for t,i in (("fixed sky, all stars in the circle",0),("fixed sky, only stars inside the tidal radius",1),("turning frame, all",2),("turning frame, inside",3)): print(f"{t:48s} along {q[i]:+6.1f} across {q[i+5]:+6.1f} difference {q[i]-q[i+5]:+6.1f}")
print("views",n,"| -Omega x lean gives along %+.1f, across %+.1f"%(-1e3*OM*q[4],1e3*OM*q[9]))
U,_=R0.run(R0.m); gn=GN*U.M.values/U.RJ.values**2/3.0857e13*1e-0*1e3/1e3; g=(GN*U.M.values)**(1/3)*TX**(2/3)*1e6/3.0857e16
for a in (9.36e-11,11.3e-11): print("a0 over the pull at the doors, 5 16 50 84 95 per cent:",np.round(np.percentile(a/g,[5,16,50,84,95])),"share within 100 to 250: %.2f"%np.mean((a/g>100)&(a/g<250)))
print("masses 5 50 95:",np.percentile(U.M,[5,50,95]))
