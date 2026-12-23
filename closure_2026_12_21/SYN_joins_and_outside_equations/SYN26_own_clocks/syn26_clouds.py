"""SYN26 T3 (way C): streams line up with whatever they meet, whatever halo they are in. SYN25's Milky Way and Clouds (alpha = 3 inside each halo, each keeps its own push), plus held charge of the two halos lining up with each other at alpha_x sqrt(4 pi G rho), rho of both together. Rules ../FROZEN_CRITERIA_SYN26.md.
The two halos share cells: a grid round the Clouds inside 60 kpc of them, a grid round the Milky Way elsewhere. In each cell only the difference of the two mean speeds is braked, momentum kept. alpha_x = 0 is SYN25's row.
SYN23_CHIP=1 python3 -B syn26_clouds.py canonical:0.1 alt:3 ... | aim alt:3:450,650,850 ...  (option _s7 other draw, _half half step, _keep30 / _keep100 grid border)
Footings never pooled; kappa = 1/2 FITTED; bodies follow a field component, never a particle."""
import os,sys,json,math,time
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE+"/../SYN25_holder_equation")
import numpy as np, mlx.core as mx
import syn25_drift as D
from syn25_drift import S,C,hub,A0
PARTS=HERE+"/parts"; P25=HERE+"/../SYN25_holder_equation/parts"
class Meet(D.Hold):
    ax=0.; border=60.; cells=(28,9,12)
    def extra(s):
        super().extra()
        if not s.up or not s.ax or min(s.nh)==0: return
        q=s.rng.normal(size=4); q/=np.sqrt(q@q); a,b,c,d=q; Q=mx.array(np.array([[1-2*(c*c+d*d),2*(b*c-a*d),2*(b*d+a*c)],[2*(b*c+a*d),1-2*(b*b+d*d),2*(c*d-a*b)],[2*(b*d-a*c),2*(c*d+a*b),1-2*(b*b+c*c)]],np.float32)); NB,NZ,NF=s.cells; NC=NB*NZ*NF; l0,dl=math.log(1.),math.log(600.)/NB; T=[];M=[];I=[]; cc=[mx.array(s.c[k].astype(np.float32)) for k in (0,1)]
        for j in (0,1):
            n=s.nh[j]; a=s.k[j]; Y=s.Y[a:a+n]; near=((Y-cc[1])**2).sum(1)<s.border**2; g=near.astype(mx.int32); x=(Y-mx.where(near[:,None],cc[1],cc[0]))@Q; r=mx.sqrt((x*x).sum(1))+1e-6; i=mx.clip(mx.floor((mx.log(r)-l0)/dl),0,NB-1).astype(mx.int32); z=mx.clip(mx.floor((x[:,2]/r+1)/2*NZ),0,NZ-1).astype(mx.int32); f=mx.clip(mx.floor((mx.arctan2(x[:,1],x[:,0])/(2*math.pi)+.5)*NF),0,NF-1).astype(mx.int32); T.append(g*NC+(i*NZ+z)*NF+f); I.append(g*NB+i); M.append(s.M[a:a+n]*(1-s.inn[j][:,0]))
        W=[mx.zeros((2*NC,)).at[T[j]].add(M[j]) for j in (0,1)]; V=[mx.zeros((2*NC,3)).at[T[j]].add(M[j][:,None]*s.U[s.k[j]:s.k[j]+s.nh[j]])/mx.maximum(W[j],1e-12)[:,None] for j in (0,1)]; B=mx.zeros((2*NB,)).at[I[0]].add(M[0]).at[I[1]].add(M[1]); e=np.exp(l0+dl*np.arange(NB+1)); e[0]=0; vol=mx.array(np.tile(4*np.pi/3*np.diff(e**3),2).astype(np.float32)); g=s.ax*mx.sqrt(4*math.pi*S.G*C.MU*B/vol); w=mx.repeat(1-mx.exp(-g*s.dt),NZ*NF); w=w*(W[0]>0)*(W[1]>0); dV=V[0]-V[1]; tot=mx.maximum(W[0]+W[1],1e-12); k0=-(w*W[1]/tot)[:,None]*dV; k1=(w*W[0]/tot)[:,None]*dV
        k=s.k; u0=s.U[:s.nh[0]]+(1-s.inn[0])*k0[T[0]]; u1=s.U[k[1]:k[1]+s.nh[1]]+(1-s.inn[1])*k1[T[1]]; s.U=mx.concatenate([u0,s.U[s.nh[0]:k[1]],u1,s.U[k[1]+s.nh[1]:]])
def row(ft,ax,opt="",N=420000,nstar=96000):
    t0=time.time(); a,b,rt,cut,R3,r3=S.galaxies(ft,"main",250.); eng=type(f"Meet_{ft}_{str(ax).replace('.','p')}{opt}",(Meet,),dict(alpha=3.,R3=(R3,r3),a0=A0[ft],ax=ax,border=float(opt[4:]) if opt[:4]=="keep" else 60.)); name="halfstep" if opt=="half" else "main"
    if opt[:1]=="s": name=f"draw{opt[1:]}"; S.ROWS[name]=dict(seed=int(opt[1:]))
    near=json.load(open(f"{P25}/{ft}_a3.json")); g=[(abs(math.log((float(p[3:].split("_")[0].split(".json")[0]) if 0 else x)/max(ax,1e-9))),p) for p in os.listdir(PARTS) if p.startswith(f"t3_{ft}_") and p.count("_")==2 for x in [float(p[:-5].split("_")[2])] if x>0] if ax else []
    if g: near=json.load(open(f"{PARTS}/{min(g)[1]}"))
    tag=f"{ax:g}"+("_"+opt if opt else ""); (e,r,s,H,p),J,_=S.search(ft,name,near["start"][:2],J=np.array(near["J"]),full=(N,nstar),eng=eng,log=lambda q,**k:print(f"   [{ft} x{tag}]"+q,flush=True))
    x,v=s.rel(); out=S.report(s.S,s.T,s.W,s.c[0],s.u[0],x,v); inside=lambda X,m,c:[float(m[((X-c)**2).sum(1)<k*k].sum()) for k in (10,20,39,50,100)]
    h1=slice(0,s.nh[1]); h0=slice(0,s.nh[0]); x0,_=s.home[1]; st=[float(s.m[1][h1][(x0[h1]**2).sum(1)<k*k].sum()) for k in (10,20,39,50,100)]; now=inside(s.X[1][h1],s.m[1][h1],s.c[1]); y0,_=s.home[0]; st0=[float(s.m[0][h0][(y0[h0]**2).sum(1)<k*k].sum()) for k in (10,20,39,50,100)]; now0=inside(s.X[0][h0],s.m[0][h0],s.c[0])
    P0=s.mb@np.array([np.zeros(3),[0,p[1],0.]])+s.m[1].sum()*np.array([0,p[1],0.]); q=np.sqrt(((s.X[1]-s.c[1])**2).sum(1)); dP=float(np.linalg.norm(s.P()-P0))/((s.m[1][q<50].sum()+s.mb[1])*324.)
    out.update(footing=ft,alpha_x=ax,opt=opt,start=[p[0],p[1],0.],ends=r,off=[float(z) for z in e],J=J.tolist(),clouds_held_start_10_20_39_50_100=st,clouds_held_now=now,kept=[n/max(m,1e-9) for n,m in zip(now,st)],mw_kept=[n/max(m,1e-9) for n,m in zip(now0,st0)],momentum=dP,held=s.nh,tied=s.min,seconds=time.time()-t0); json.dump(out,open(f"{PARTS}/t3_{ft}_{tag}.json","w"),default=float)
    print("T3",ft,"alpha_x",tag,"drift",round(out["full"],1),"Clouds keep inside 10/20/39/50/100 kpc",np.round(out["kept"],2),"Milky Way",np.round(out["mw_kept"],2),"start",np.round(p,1),"off",np.round(e,1),"momentum",round(dP,3),"s",round(out["seconds"]),flush=True)
def aim(ft,ax,Ds,N=150000,full=420000,cells=(14,5,8),iters=4):
    """strong lining-up: for each starting distance find the sideways speed that brings the Clouds past 49 kpc moving outward as today, and read the speed they then have. Larger cells, so that every cell near the Clouds holds bodies of both halos and the braking does not depend on their number"""
    t0=time.time(); a,b,rt,cut,R3,r3=S.galaxies(ft,"main",250.); eng=type(f"Aim_{ft}_{str(ax).replace('.','p')}",(Meet,),dict(alpha=3.,R3=(R3,r3),a0=A0[ft],ax=ax,cells=cells)); T=S.target("main"); L0=20500.
    def shot(D0,v,N,nstar=0): s=S.one(ft,"main",D0,v,N,nt=1,dt=3.,eng=eng,**(dict(nstar=nstar) if nstar else {})); r,H=S.fly(s,cap=7000.); y=r["vr"]**2 if r["reached"] else -1800*(r["low"]-S.TODAY[0]); print(f"   [{ft} x{ax:g}] D0 {D0:.0f} v {v:.1f} N {N}: {'reached' if r['reached'] else 'not reached'} vr {r['vr']:.0f} vt {r['vt']:.0f} (today {T[0]:.0f}, {T[1]:.0f}) closest {r['low']:.1f} at {r['t']:.0f} Myr",flush=True); return y-T[0]**2,r,s
    def line(D0):
        lo,hi=16000.,26000.; L=L0; P=[]
        for _ in range(iters):
            e,r,s=shot(D0,L/D0,N); P.append((L,e,r)); del s
            if e>0: lo=max(lo,L)
            else: hi=min(hi,L)
            if abs(e)<1500: break
            z=sorted(P,key=lambda p:abs(p[1]))[:2]; n=z[0][0]-z[0][1]*(z[0][0]-z[1][0])/(z[0][1]-z[1][1]) if len(z)>1 and z[0][1]!=z[1][1] else (lo+hi)/2 if len(P)>1 else L+(900 if e>0 else -900); L=n if lo<n<hi else (lo+hi)/2
        z=min(P,key=lambda p:abs(p[1])); return dict(D0=D0,v=z[0]/D0,reached=z[2]["reached"],vr=z[2]["vr"],vt=z[2]["vt"],low=z[2]["low"],Myr=z[2]["t"])
    res=S.side([lambda D0=D0:line(D0) for D0 in Ds]); g=[x for x in res if x["reached"]]; best=min(g,key=lambda x:abs(x["vt"]-T[1])) if g else res[0]; _,r,s=shot(best["D0"],best["v"],full,96000); s.back(); x,v=s.rel(); out=S.report(s.S,s.T,s.W,s.c[0],s.u[0],x,v); h1=slice(0,s.nh[1]); x0,_=s.home[1]; f=lambda X,c,k:float(s.m[1][h1][((X-c)**2).sum(1)<k*k].sum()); kept=[f(s.X[1][h1],s.c[1],k)/f(x0[h1],np.zeros(3),k) for k in (10,20,39,50,100)]
    out.update(footing=ft,alpha_x=ax,scan=res,full_run=dict(D0=best["D0"],v=best["v"],vr=r["vr"],vt=r["vt"],low=r["low"],Myr=r["t"],reached=r["reached"]),target=T.tolist(),kept=kept,cells=list(cells),seconds=time.time()-t0); json.dump(out,open(f"{PARTS}/t3aim_{ft}_{ax:g}.json","w"),default=float)
    print("T3AIM",ft,"alpha_x",ax,[(x["D0"],round(x["vt"]) if x["reached"] else None,round(x["Myr"])) for x in res],"full run: D0",best["D0"],"speeds",round(r["vr"]),round(r["vt"]),"of",np.round(T),"drift",round(out["full"],1),"kept 10/20/39/50/100",np.round(kept,2),"s",round(out["seconds"]),flush=True)
if __name__=="__main__":
    if sys.argv[1]=="aim": hub.run([lambda q=q:aim(q.split(":")[0],float(q.split(":")[1]),[float(z) for z in q.split(":")[2].split(",")]) for q in sys.argv[2:]]); sys.exit()
    J=[]
    for q in sys.argv[1:]: f,x=q.split(":"); x,*o=x.split("_"); J.append(lambda f=f,x=float(x),o=o:row(f,x,*o))
    hub.run(J)
