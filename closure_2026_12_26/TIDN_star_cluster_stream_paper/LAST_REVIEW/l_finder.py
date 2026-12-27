"""Does the picking of members make the drift by itself? Clusters are put into a made-up disc field and found again with HDBSCAN in (l, b, two proper motions, parallax); then the paper's slope is read.
kind: round = still round clusters; tide = clusters of the lane's Newton library. Field: Oort flow, Schwarzschild ellipsoid (35, 24, 17 km/s, vertex 15 deg), Sun's motion, parallax errors."""
import sys, os, glob, numpy as np
from sklearn.cluster import HDBSCAN
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H)
import l_real as R0
from tid1_flow import frame, side
from tid1_lib import Library, match, stars
kind,part,NP=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); K=4.74047; A,B=15.3,-11.9; OM=A-B; SUN=np.array([11.1,12.24,7.25])
c=R0.c; mm=R0.m; ids=[i for i,q in mm.groupby("id") if i in c.index and len(q)>=20][part::NP]
L=Library("",tmin=80.,step=2) if kind=="tide" else None
def flow(P): # P in kpc, X to centre, Y to l=90. circular flow, velocities relative to the Sun
    X,Y=P[:,0],P[:,1]; Rr=np.hypot(8.178-X,Y); vc=OM*8.178+(-(A+B))*(Rr-8.178); s,cs=Y/Rr,(8.178-X)/Rr; return np.stack([vc*s,vc*cs-OM*8.178,0*X],1)-SUN
out=[]
for i in ids:
    r=c.loc[i]; g=np.random.default_rng(int(i)+(7 if kind=="tide" else 0)); q=mm[mm.id==i]; n=int(min(max(len(q)*1.0,25),600)); D=r.distance_50/1e3; F0=frame(np.float64(r.l),np.float64(r.b)); S=side(r.l,r.b,r.distance_50)
    if kind=="tide":
        J,_=match(L,r.R/r.RJ,r.M,10**(r.age-6)); x,v,_=stars(L,g.choice(J),S,r.RJ,r.M,.2,.3,None,None); k=np.linalg.norm(x,axis=1)<4*r.RJ; k=np.flatnonzero(k); k=g.choice(k,min(len(k),int(n*1.1)),replace=False); x,v=x[k],v[k]; E=np.array([x@S[0],x@S[1],x@S[2]]).T; W=np.array([v@S[0],v@S[1],v@S[2]]).T
    else:
        a=r.R; rr=np.minimum(a/np.sqrt(g.random(n)**(-2/3)-1),3*a); d=g.normal(size=(n,3)); E=rr[:,None]*d/np.linalg.norm(d,axis=1)[:,None]; W=g.normal(0,.3,(n,3))
    P=D*F0[0]+E/1e3@F0; V=flow(D*F0[0][None])[0]+g.normal(0,[8,6,5]); Vs=V+W@F0
    # field: cone of 5 tidal radii (at least), distances within +-35 per cent
    th=np.radians(max(np.degrees(4*r.RJ/r.distance_50),.35)); N=12000; dd=D*(.65**3+g.random(N)*(1.35**3-.65**3))**(1/3); u=th*np.sqrt(g.random(N)); w=2*np.pi*g.random(N); PF=dd[:,None]*(F0[0]+u[:,None]*(np.cos(w)[:,None]*F0[1]+np.sin(w)[:,None]*F0[2])); vf=flow(PF); vv=np.radians(15); e=g.normal(size=(N,3))*[35,24,17]; vf[:,0]+=e[:,0]*np.cos(vv)-e[:,1]*np.sin(vv); vf[:,1]+=e[:,0]*np.sin(vv)+e[:,1]*np.cos(vv)-14; vf[:,2]+=e[:,2]
    PA=np.r_[P,PF]; VA=np.r_[Vs,vf]; t=np.r_[np.ones(len(P)),np.zeros(N)]>0; dist=np.linalg.norm(PA,axis=1); l=np.degrees(np.arctan2(PA[:,1],PA[:,0])); b=np.degrees(np.arcsin(PA[:,2]/dist)); f=frame(l,b); pm=np.stack([(VA*f[:,1]).sum(1),(VA*f[:,2]).sum(1)],1)/(K*dist)[:,None]
    er=g.choice(q.e.values,len(PA))/(K*D); pm+=er[:,None]*g.normal(size=pm.shape); plx=1/dist+1.0*er*g.normal(size=len(PA))
    ok=abs(plx-1/D)<max(.12/D,.12); idx=np.flatnonzero(ok); s=np.stack([(PA[ok]@F0[1])/dist[ok],(PA[ok]@F0[2])/dist[ok]],1)
    z=np.c_[s/np.std(s,0),(pm[ok]-np.median(pm[ok],0))/(1.4826*np.median(abs(pm[ok]-np.median(pm[ok],0)),0)),(plx[ok]-1/D)/np.std(plx[ok])]
    lab=HDBSCAN(min_cluster_size=20,min_samples=10,cluster_selection_method="leaf",copy=True).fit_predict(z); T=t[ok]; best,bn=-1,0
    for j in range(lab.max()+1):
        k=(lab==j)&T
        if k.sum()>bn: best,bn=j,k.sum()
    if best<0 or bn<12: continue
    k=lab==best; me=idx[k]; rho=np.hypot(*s[k].T)*r.distance_50
    for tag,sel in (("found",me[rho<r.RJ]),("true",np.flatnonzero(t&(np.hypot(PA@F0[1]/dist,PA@F0[2]/dist)*r.distance_50<r.RJ)))):
        if len(sel)<20: continue
        import pandas as pd
        Q=pd.DataFrame(dict(sl=l[sel],sb=b[sel],pl=pm[sel,0],pb=pm[sel,1])); r2=r.copy(); r2["radial_velocity"]=V@F0[0]
        o=R0.one(Q,r2)
        if o is not None: out.append(np.r_[i,tag=="found",o,t[sel].mean(),len(sel)])
np.save(os.path.join(os.environ.get("L_OUT","."),f"l_finder_{kind}_{part}.npy"),np.array(out)); print(kind,part,len(out))
