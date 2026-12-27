"""Rival: groups with no hold on their stars at all, born compact with equal random speeds in all directions, drifting freely in the Galaxy's tide. Slope against the fixed sky of all stars on the line of sight circle; ages spread over 100 to 600 million years."""
import numpy as np
A,B=15.3,-11.9; W=A-B; k=np.sqrt(4*A*W-0+0) ; kap=np.sqrt(4*W*W-4*A*W); U=1.0227e-3 # km/s/kpc -> 1/Myr
g=np.random.default_rng(2); D=[]
for t in np.arange(100,601,5.):
    T=t*U; n=400000; s=.3; x0=g.normal(0,2e-3,(n,2)); v0=g.normal(0,s,(n,2)); u=v0[:,0]+W*x0[:,1]; v=v0[:,1]-W*x0[:,0]   # km/s, kpc; into the turning frame
    C=2*W*x0[:,0]+v; xg=2*W*C/kap**2; a=x0[:,0]-xg; b=u/kap; c,z=np.cos(kap*T),np.sin(kap*T)
    x=xg+a*c+b*z; xd=kap*(-a*z+b*c); y=x0[:,1]+C*T-2*W*(xg*T+(a*z-b*c+b)/kap); yd=C-2*W*x
    vx,vy=xd-W*y,yd+W*x; r=8.6e-3; o=[]
    for p,w in ((x,vx),(y,vy)):
        q=abs(p)<r; q&=abs(w-np.median(w[q]))<1.5; o.append(np.polyfit(p[q],w[q],1)[0])
    D.append((t,*o,o[0]-o[1]))
D=np.array(D); print("epicycle period %.0f Myr"%(2*np.pi/kap/U)); print("along %.1f across %.1f difference: mean %.1f, middle %.1f, 16 to 84: %.1f to %.1f"%(D[:,1].mean(),D[:,2].mean(),D[:,3].mean(),np.median(D[:,3]),*np.percentile(D[:,3],[16,84])))
for q in D[::10]: print("%4.0f Myr along %+7.1f across %+7.1f difference %+7.1f"%tuple(q))
