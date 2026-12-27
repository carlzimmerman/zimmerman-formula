"""Own slopes for the real clusters (sample cuts re-coded here; only the matched list is loaded with the lane's loader). Huber line fit, own bulk removal."""
import sys, os, numpy as np
H=os.path.dirname(os.path.abspath(__file__)); T=os.path.join(H,"..","..","TID1_does_the_tide_move_small_star_clusters"); sys.path.insert(0,T)
from tid1_flow import flowload, turn, where, frame, L3
import pyarrow.parquet as pq
K=4.74047
c,m=flowload(motions=True)
q=pq.read_table(os.path.join(L3.BIG,"clusters.parquet"),columns=["id","tentative_boundedness_probability","significance","radius_total_pc","distance_16","distance_84"]).to_pandas().set_index("id").loc[c.id]
c["bp"]=q.tentative_boundedness_probability.values; c["sig"]=q.significance.values
m["sl"],m["sb"]=where(m.ra.values,m.dec.values); m["pl"],m["pb"]=turn(m.ra.values,m.dec.values,m.pmra.values,m.pmdec.values)
k=(m.rho<m.RJ)&(m.astrometry_origin=="all_source_astrometry")&(~m.unreliable_astrometry.astype(bool))&(m.ruwe<1.4)&(m.e<.15)
m=m[k]; c=c[(c.age>8)&(c.distance_50<2000)].set_index("id")
def slope(x,y):
    X=np.c_[np.ones(len(x)),x]; w=np.ones(len(x))
    for _ in range(25):
        b=np.linalg.lstsq(X*w[:,None]**.5,y*w**.5,rcond=None)[0]; r=y-X@b; s=max(1.4826*np.median(abs(r)),.03); w=np.minimum(1,1.5*s/np.maximum(abs(r),1e-9)); w[abs(r)>5*s]=0
    J=np.linalg.inv((X*w[:,None]).T@X); C=J@((X*(w*r)[:,None]).T@(X*(w*r)[:,None]))@J; return b[1:],np.sqrt(np.diag(C))[1:]*np.sqrt(len(x)/(len(x)-3))
def one(q,r,rng=None,cut=None):
    D=r.distance_50; F0=frame(np.float64(r.l),np.float64(r.b)); F=frame(q.sl.values,q.sb.values); h=K*D/1e3
    V=np.array([r.radial_velocity if np.isfinite(r.radial_velocity) else 0.,h*np.median(q.pl),h*np.median(q.pb)])@F0
    s=D*np.stack([F[:,0]@F0[1],F[:,0]@F0[2]],1); v=h*np.stack([q.pl.values,q.pb.values],1)-np.stack([F[:,1]@V,F[:,2]@V],1); v=v-np.median(v,0); g=(abs(v)<1.5).all(1)
    if cut: R=np.hypot(*(s-np.median(s,0)).T)/r.RJ; g&=(R>=cut[0])&(R<cut[1])
    s,v=s[g],v[g]
    if len(s)<12: return None
    if rng is not None: v=v[rng.permutation(len(v))]
    a,ea=slope(s,v[:,0]); b,eb=slope(s,v[:,1]); return np.r_[a,b,ea,eb,len(s)]*np.r_[np.full(8,1e3),1]
def run(mm,need=20,**k):
    ids,R=[],[]
    for i,q in mm.groupby("id"):
        if i not in c.index or len(q)<need: continue
        o=one(q,c.loc[i],**k)
        if o is not None: ids.append(i); R.append(o)
    return c.loc[ids],np.array(R)
def ang(U): l=np.radians(U.l.values); D=U.distance_50.values*np.cos(np.radians(U.b.values)); X=8178-D*np.cos(l); Y=D*np.sin(l); az=np.arctan2(Y,X); return np.pi/2-(l+az)   # f=0 when l direction lies along the centre line
def fit(U,R,extra=(),diff=False,n=300):
    f=ang(U); c2,s2=np.cos(2*f),np.sin(2*f); N=len(U); o=np.ones(N)
    if diff: y=R[:,0]-R[:,3]; v=R[:,4]**2+R[:,7]**2; X=np.stack([o,c2,s2,*extra],1); X=[X]; y=[y]; v=[v]
    else: X=[np.stack([o,c2,s2,*extra],1)]; y=[R[:,0]]; v=[R[:,4]**2]
    X,y,v=X[0],y[0],v[0]
    def sol(j):
        A,Y,W=X[j],y[j],1/(v[j]+13.**2*(2 if diff else 1)); k=np.ones(len(j))
        for _ in range(8): b=np.linalg.solve((A*(W*k)[:,None]).T@A,(A*(W*k)[:,None]).T@Y); z=abs(Y-A@b)*W**.5; k=np.minimum(1,2.5/np.maximum(z,1e-9))
        return b
    g=np.random.default_rng(1); b=sol(np.arange(N)); e=np.std([sol(g.integers(0,N,N)) for _ in range(n)],0); return b,e
def say(t,U,R,**k):
    b,e=fit(U,R,**k); print(f"{t:46s} n {len(U):4d} | along less across (2P) {2*b[1]:+6.1f} +- {2*e[1]:4.1f} | 2Q {2*b[2]:+5.1f} +- {2*e[2]:4.1f} | const {b[0]:+5.1f} +- {e[0]:.1f}"+("" if len(b)<4 else " | extra "+" ".join(f"{x:+.1f}+-{y:.1f}" for x,y in zip(b[3:],e[3:]))),flush=True)
if __name__=="__main__":
    U,R=run(m); print("clusters",len(U),"stars",int(R[:,8].sum())); say("l slopes",U,R); say("l slope less b slope",U,R,diff=True)
    l=np.radians(U.l.values); D=U.distance_50.values/1e3; vr=np.nan_to_num(U.radial_velocity.values)/D
    say("l slopes, free sky dipole cos l, sin l",U,R,extra=(np.cos(l),np.sin(l))); say("l less b, free dipole",U,R,diff=True,extra=(np.cos(l),np.sin(l)))
    say("l slopes, free term in vr/D",U,R,extra=(vr/10,)); say("l less b, terms 1/D and V_l/D",U,R,diff=True,extra=(1/D,K*U.pl.values/10))
    g=np.random.default_rng(4); U2,R2=run(m,rng=g); say("null: speeds dealt again within each cluster",U2,R2)
    for t,z in (("boundedness prob",U.bp.values),("significance",U.sig.values),("age",U.age.values),("abs b",abs(U.b.values)),("distance",D),("N stars",R[:,8])):
        h=np.nanmedian(z); say(f"{t} below {h:.2f}",U[z<h],R[z<h],diff=True); say(f"{t} above",U[z>=h],R[z>=h],diff=True)
    k=U.age.values>np.log10(5e8); say("older than 500 Myr",U[k],R[k],diff=True)
    for a in ((0,.5),(0,.7),(.5,1.01)): u,r=run(m,cut=a); say(f"stars between {a[0]} and {a[1]} tidal radii",u,r)
    u,r=run(m[m.probability>.9]); say("membership over 0.9",u,r); u,r=run(m[m.e<.06]); say("speed error below 0.06",u,r)
    f=np.degrees(ang(U)); f=abs((f+90)%180-90); 
    for a,b in ((0,30),(60,90)): k=(f>=a)&(f<b); print(a,b,k.sum(),(R[k,0]>0).sum(),(R[k,3]>0).sum(), "mean l,b slopes",np.average(R[k,0],weights=1/(R[k,4]**2+169)),np.average(R[k,3],weights=1/(R[k,7]**2+169)))
