"""SYN24: SYN23's live run with a return time. Each tracer of a halo goes back to its home place and speed round its own galaxy at the rate 1/tau; the ordinary matter takes the opposite change of momentum and of the centre of mass.
SYN23_CHIP=1 python3 -B syn24_return.py row canonical t0.3 | turns k: k1 | inside: i1 ; checks: alone canonical t1 ; upper
Footings never pooled; kappa = 1/2 FITTED; tracers follow a field component, never a particle."""
import os,sys,json,math,time
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE+"/../SYN23_drift_with_halo")
import numpy as np, mlx.core as mx
import syn23_drift as S, syn23_gpu as C, hub
PARTS=HERE+"/parts"; P23=S.PARTS
def kind(t): return {"t":"return time, Gyr","k":"own turns","i":"inside R_3 only, Gyr","w":"return time, Gyr, whole galaxy takes the opposite change (addendum A1)","u":"as t, far stars pushed too (A2)","y":"as w, far stars pushed too (A2)","g":"ordinary matter feels gravity only, the cold part takes the opposite change (A3)","h":"own turns, gravity only (after the results)","j":"inside R_3 only, gravity only (after the results)","m":"form B: inside R_3 only, gravity only, the inner tracers take the opposite change (A4)"}[t[0]],float(t[1:].split("_")[0])
def orbit(r,v2,M):
    """radius of the round orbit with the same energy: it does not change along the path, so a lone settled halo stays as it is; the home radius itself does not have this property"""
    Q=S.RQ; g=S.G*M/Q; p=-np.concatenate([np.cumsum(((g[1:]+g[:-1])/2*S.DL)[::-1])[::-1],[0.]])-g[-1]; return np.exp(np.interp(v2/2+np.interp(np.log(r),S.LQ,p),g/2+p,S.LQ))
class Ret(C.Live):
    tag=None; R3=None
    def __init__(s,g1,g2,*a,**k):
        s.pr=None; super().__init__(g1,g2,*a,**k); kd,val=kind(s.tag); s.hx=[];s.hv=[];s.pr=[];s.w=np.zeros((2,3)); s.wl=[]; s.key=mx.random.key(77+int(k.get("seed",1) or 1)); s.r=np.random.default_rng(5)
        for j,g in enumerate((g1,g2)):
            x,v=s.home[j]; r=orbit(np.sqrt((x*x).sum(1)),(v*v).sum(1),g[0]+g[2])
            if s.tag[0] in "kh": tau=val*r/np.sqrt(S.G*np.interp(np.log(r),S.LQ,g[0]+g[2])/r)*S.TU
            else: tau=np.full(len(r),val*1000.)
            p=1-np.exp(-s.dt*S.TU/tau)
            if s.tag[0] in "ijm": p=np.where(r<s.R3[j],p,0.)
            s.hx.append(mx.array(x.astype(np.float32))); s.hv.append(mx.array(v.astype(np.float32))); s.pr.append(mx.array(p.astype(np.float32))); s.own=getattr(s,"own",[])+[mx.array((p>0).astype(np.float32))[:,None]]; s.mown=getattr(s,"mown",[])+[float(s.m[j][p>0].sum())]
        s.cm0=None
    def turn(s):
        q=s.r.normal(size=4); q/=np.sqrt(q@q); a,b,c,d=q; return mx.array(np.array([[1-2*(c*c+d*d),2*(b*c-a*d),2*(b*d+a*c)],[2*(b*c+a*d),1-2*(b*b+d*d),2*(c*d-a*b)],[2*(b*d-a*c),2*(c*d+a*b),1-2*(b*b+c*c)]],np.float32))
    def extra(s):
        if s.pr is None: return
        Y=[];U=[];z=[]
        for j in (0,1):
            if not s.n[j]: z.append(None); continue
            y,u,m=s.Y[s.k[j]:s.k[j+1]],s.U[s.k[j]:s.k[j+1]],s.M[s.k[j]:s.k[j+1]]; q=(m*s.pr[j])[:,None]; c=mx.array(s.c[j].astype(np.float32)); v=mx.array(s.u[j].astype(np.float32)); z.append((mx.sum(q*(y-c),axis=0),mx.sum(q*(u-v),axis=0),mx.sum(q)))
        hub.wait(*[t for u in z if u for t in u]); w=np.zeros((2,3))
        for j in (0,1):
            if z[j] is None: Y.append(s.Y[s.k[j]:s.k[j+1]]); U.append(s.U[s.k[j]:s.k[j+1]]); continue
            D,Q,M=[np.array(t,float) for t in z[j]]; whole=s.tag[0] in "wy"; cold=s.tag[0] in "ghjm"; den=(s.mown[j] if s.tag[0]=="m" else s.m[j].sum())/C.MU-float(M) if cold else s.mb[j]/C.MU+(float(s.m[j].sum())/C.MU if whole else float(M))
            if not cold: s.c[j]=s.c[j]+D/den; s.u[j]=s.u[j]+Q/den; w[j]=D/den/s.dt
            n=s.n[j]//2; s.key,k=mx.random.split(s.key); hit=mx.random.uniform(shape=(n,),key=k)<s.pr[j][:n]; hit=mx.concatenate([hit,hit])[:,None]; R=s.turn(); y,u=s.Y[s.k[j]:s.k[j+1]],s.U[s.k[j]:s.k[j+1]]
            if whole or cold: f=s.own[j] if s.tag[0]=="m" else 1.; y=y+f*mx.array((D/den).astype(np.float32)); u=u+f*mx.array((Q/den).astype(np.float32))
            Y.append(mx.where(hit,mx.array(s.c[j].astype(np.float32))+s.hx[j]@R,y)); U.append(mx.where(hit,mx.array(s.u[j].astype(np.float32))+s.hv[j]@R,u))
            if j==0: far=(D/den,Q/den) if s.tag[0] in "uy" else (np.zeros(3),)*2
        s.Y=mx.concatenate(Y+[s.Y[s.k[2]:]+mx.array(far[0].astype(np.float32))]); s.U=mx.concatenate(U+[s.U[s.k[2]:]+mx.array(far[1].astype(np.float32))]); s.wl=(s.wl+[w])[-10:]; s.w=np.mean(s.wl,0)
    def rel(s): return s.c[1]-s.c[0],s.u[1]-s.u[0]+s.w[1]-s.w[0]
    def cm(s): s.back(); return s.mb@s.c+sum(s.m[j]@s.X[j] for j in (0,1))
def use(ft,tag):
    """the live run with this return time"""
    a,b,rt,cut,R3,r3=S.galaxies(ft,"main",250.); return type("Ret_"+tag,(Ret,),dict(tag=tag,R3=[R3,r3]))
def row(ft,tag,N=420000,nstar=96000):
    base=tag.split("_")[0]; opt=tag.split("_")[1] if "_" in tag else ""; name="halfstep" if opt=="half" else "main"; draw=int(opt[1:]) if opt and opt[1:].isdigit() else 0; t0=time.time(); eng=use(ft,base)
    f=.25 if opt[:1]=="q" else 1.
    if draw: name=f"draw{draw}"; S.ROWS[name]=dict(seed=draw)             # another random draw: t1_s2 with all tracers, t1_q2 with a quarter
    m=json.load(open(f"{P23}/S_{ft}_main.json")); h=json.load(open(f"{P23}/H_{ft}_main.json")); near=[g for g in (json.load(open(f"{PARTS}/{ft}_{q}.json")) for q in ({"u":"t","y":"w","g":"w","h":"k","j":"j" if base=="j0.03" else "i","m":"j"}.get(base[0],base[0])+(base[1:] if base not in ("j0.3","m0.03","m3","j0.03") else "0.1" if base!="m3" else "1"),) if os.path.exists(f"{PARTS}/{ft}_{q}.json"))] if opt or base[0] in "uyghjm" else []
    d,v=(near[0]["start"][:2] if near else m["start"][:2]); J=np.array((near[0] if near else m)["J"])
    if not near:
        kd,val=kind(base); q=np.clip(np.log(val/.1)/np.log(30/.1),0,1) if base[0] in "tw" else .6; D=math.exp(q*math.log(m["start"][0])+(1-q)*math.log(h["start"][0])); d,v=D,m["start"][1]*m["start"][0]/D*(q+(1-q)*S.TODAY[0]*S.TODAY[2]/(m["start"][1]*m["start"][0]))
    known=json.load(open(PARTS+"/first_runs.json")) if os.path.exists(PARTS+"/first_runs.json") else {}                 # short runs already made
    (e,r,s,H,p),J,_=S.search(ft,name,[d,v],J=J,full=(int(N*f),nstar),eng=eng,known=known.get(ft+" "+tag,()),log=lambda q,**k:print("   ["+tag+"]"+q,flush=True))
    P0=s.mb@np.array([np.zeros(3),[0,p[1],0.]])+s.m[1].sum()*np.array([0,p[1],0.]); X0=(s.mb[1]+s.m[1].sum())*np.array([p[0],0,0.]); cm=s.cm(); dP=float(np.linalg.norm(s.P()-P0)); dX=float(np.linalg.norm(cm-X0-P0*s.t/S.TU)); x,v=s.rel(); out=S.report(s.S,s.T+(s.w[0] if tag[0] in "uy" else 0.),s.W,s.c[0],s.u[0]+s.w[0],x,v); q=np.sqrt(((s.X[1]-s.c[1])**2).sum(1)); near50=(s.m[1][q<50].sum()+s.mb[1])*324.
    out.update(footing=ft,tag=tag,start=[p[0],p[1],0.],ends=r,off=[float(z) for z in e],J=J.tolist(),clouds_mass_inside_50=float(s.m[1][q<50].sum()+s.mb[1]),momentum=dP/near50,centre_of_mass=dX/(near50*s.t/S.TU),shift_speed=s.w.tolist(),tracers=s.n,seconds=time.time()-t0); json.dump(out,open(f"{PARTS}/{ft}_{tag}.json","w"),default=float); print("SYN24",ft,tag,"drift",round(out["full"],1),"plain",round(out["plain"],1),"los",round(out["los"],1),"toward",np.round(out["toward"]),"start",np.round(p,1),"off",np.round(e,1),"books",round(out["momentum"],3),round(out["centre_of_mass"],3),{a:round(b,1) for a,b in out["bins"].items()},flush=True)
def alone(ft,tag,N=420000):
    eng=use(ft,tag); a,b,*_=S.galaxies(ft,"main",300.); z=(np.zeros_like(S.RQ)+1e-3,np.zeros_like(S.RQ),np.zeros_like(S.RQ)); s=eng(a,z,np.array([5000.,0,0]),np.zeros(3),N,nstar=48000); inside=lambda:np.array([s.m[0][((s.X[0]-s.c[0])**2).sum(1)<r*r].sum() for r in (20,50,100,200)]); i0=inside(); drift=[];prof=[]
    while s.t<3000:
        s.step()
        if int(s.t)%300<2: s.back(); f,l=S.measure(s.S-s.c[0],s.T-s.u[0]-s.w[0],s.W); drift.append(round(float(np.linalg.norm(f)),2)); prof.append((inside()/i0).round(3).tolist())
    o=dict(footing=ft,tag=tag,drift=drift,mass_ratio=prof,passes=bool(max(drift)<1.5 and abs(np.array(prof)-1).max()<.04)); json.dump(o,open(f"{PARTS}/alone_{ft}_{tag}.json","w")); print("ALONE",o,flush=True)
def forecast(ft,r):
    m=json.load(open(f"{P23}/S_{ft}_main.json")) if os.path.exists(f"{P23}/S_{ft}_main.json") else None
    if r=="main": return S.forecast(ft,r,guess=[float(z) for z in os.environ["SYN23_GUESS"].split(",")])
    return S.forecast(ft,r,guess=[60.,m["start"][1]*.8] if r=="far" else m["start"][:2],J=None if r=="far" else np.array(m["J"]))
if __name__=="__main__":
    """many canonical:t1 alt:k2 S:canonical:cl_hi alone:alt:t1 ... : all at once on the chip"""
    J=[]
    for q in sys.argv[2:]:
        z=q.split(":"); J.append((lambda z=z:forecast(z[1],z[2])) if z[0]=="S" else (lambda z=z:alone(z[1],z[2])) if z[0]=="alone" else (lambda z=z:row(z[0],z[1])))
    hub.run(J)
