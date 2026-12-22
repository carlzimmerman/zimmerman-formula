from measure import *
from measure import _d
import importlib.util
_s=ctypes.CDLL(WORK+"libstream.dylib"); _i=ctypes.POINTER(ctypes.c_int); D_=ctypes.c_double; I_=ctypes.c_int
_s.orbit.argtypes=[_d,I_,D_,D_,D_,_d,_d,I_,D_,_d,_d,_d,_d]; _s.orbit.restype=None
_s.run.argtypes=[_d,I_,D_,D_,D_,I_,_d,_d,_i,D_,D_,I_,I_,D_,_d,_d,_d,_d,I_,_i,_d,_d,_i]; _s.run.restype=I_
P=lambda a:a.ctypes.data_as(_d); PI=lambda a:a.ctypes.data_as(_i)
DR=0.1; RG=np.arange(20001)*DR
_sp=importlib.util.spec_from_file_location("raw1",GIVEN+"raw1_model.py"); raw1=importlib.util.module_from_spec(_sp); _sp.loader.exec_module(raw1)
import pickle
def _gN():
    f=WORK+"gN.npy"
    if os.path.exists(f): return np.load(f)
    r=np.maximum(RG,0.5); g=raw1.g_model(r,"N"); g=np.where(RG<0.5,g*1.0,g); np.save(f+".%d.npy"%os.getpid(),g); os.replace(f+".%d.npy"%os.getpid(),f); return g
GN=_gN()                                      # m/s^2, ordinary matter, Newton
FT=json.load(open(GIVEN+"fhs1_field.json")); FR=np.array(FT["r_kpc"]); A0={"B_canonical":9.36e-11,"B_alt":1.13e-10}
def field(name,M200=None,c=None,par=None):
    """circular speed squared on RG"""
    r=RG
    if name in A0:
        a0=A0[name]; gin=0.5*(GN+np.sqrt(GN*GN+4*GN*a0)); gt=np.array(FT["g"][name],float)
        gout=np.exp(np.interp(np.log(np.maximum(r,10)),np.log(FR),np.log(gt))); g=np.where(r<10,gin,gout); v2=g*GUNIT*r
    elif name in ("H","N"):
        g=np.exp(np.interp(np.log(np.maximum(r,10)),np.log(FR),np.log(np.array(FT["g"][name],float)))); gi=raw1.g_model(np.maximum(r,0.5),name); v2=np.where(r<10,gi,g)*GUNIT*r
    elif name=="NFW2":
        h=0.6777; H0=100*h*1e3/(1e3*KPC); rhoc=3*H0**2/(8*math.pi*GSI); m200=M200*MSUN; r200=(3*m200/(4*math.pi*200*rhoc))**(1/3)/KPC; rs=r200/c
        x=np.maximum(r,1e-3)/rs; mm=(np.log1p(x)-x/(1+x))/(math.log(1+c)-c/(1+c)); v2=GN*GUNIT*r+G*M200*mm/np.maximum(r,1e-3)
    elif name=="flat": v2=np.full_like(r,par[0]**2)
    elif name=="point": v2=G*par[0]/np.maximum(r,0.05)
    elif name=="TF": v0,rs,al=par; x=np.maximum(r,1e-6); v2=v0**2*(1+(x/rs)**2)**(-al/1.0) if par[0]<0 else None
    v2=np.array(v2,float); v2[0]=0 if name!="flat" else v2[1]; return np.ascontiguousarray(v2)
SGR_EQ=(283.8313,-30.5453); LMC_EQ=(78.76,-69.19)
def phase(eq,dist,vr,pma,pmd,vsun=UVW):
    ra,de=math.radians(eq[0]),math.radians(eq[1]); p=np.array([math.cos(de)*math.cos(ra),math.cos(de)*math.sin(ra),math.sin(de)]); ea=np.array([-math.sin(ra),math.cos(ra),0]); ed=np.array([-math.sin(de)*math.cos(ra),-math.sin(de)*math.sin(ra),math.cos(de)])
    x=A_G@(dist*p); v=A_G@(vr*p+K*dist*(pma*ea+pmd*ed)); return np.concatenate([SUN+x,np.array(vsun)+v])
def plummer(N,M,a,rng,frac=0.98):
    X=rng.uniform(0,frac,N); r=a/np.sqrt(X**(-2/3)-1); q=np.empty(N); m=0
    while m<N:
        t=rng.uniform(0,1,2*N); y=rng.uniform(0,0.1,2*N); t=t[y<t*t*(1-t*t)**3.5][:N-m]; q[m:m+len(t)]=t; m+=len(t)
    ve=np.sqrt(2*G*M/a)*(1+(r/a)**2)**-0.25
    def iso(s): z=rng.uniform(-1,1,N); f=rng.uniform(0,2*np.pi,N); s1=np.sqrt(1-z*z); return s[:,None]*np.stack([s1*np.cos(f),s1*np.sin(f),z],1)
    x=iso(r); v=iso(q*ve); return x-x.mean(0),v-v.mean(0)
def al_of(ml): return 8.5*(max(ml,1e6)/1e11)**0.6
def orbit(v2,ws,wl,ml,nstep,dt):
    cs,vs,cl,vl=[np.empty((nstep+1,3)) for _ in range(4)]; _s.orbit(P(v2),len(v2),DR,G*ml,al_of(ml),P(np.ascontiguousarray(ws,float)),P(np.ascontiguousarray(wl,float)),nstep,dt,P(cs),P(vs),P(cl),P(vl)); return cs,vs,cl,vl
def plane_wind(cs):
    y=cs@EY; x=cs@EX; w=0; s=(y[1:]<0)!=(y[:-1]<0); k=np.where(s&(x[1:]<0))[0]
    return int(np.sum(np.where(y[k+1]<0,1,-1)))
def simulate(v2,ws,wl,ml,M,a,T_gyr,N,seed,mode=0,dtmyr=1.5,eps=0.1,extra_myr=0.,nsnap_extra=0,ws_start=None):
    """follow back T, put a Plummer dwarf there, run forward. Returns dict(x,v,dphi along the motion, ...)"""
    rng=np.random.default_rng(seed); om=math.sqrt(G*M/(a*a+eps*eps)**1.5); dt=min(dtmyr/TU,0.25/om); nst=int(math.ceil(T_gyr*1e3/TU/dt)); dt=T_gyr*1e3/TU/nst
    cs,vs,cl,vl=orbit(v2,ws,wl,ml,nst,-dt); cs,vs,cl,vl=[np.ascontiguousarray(q[::-1]) for q in (cs,vs,cl,vl)]
    nx=int(round(extra_myr/TU/dt)); 
    if nx>0:
        c2,s2,l2,u2=orbit(v2,ws,wl,ml,nx,dt); cs=np.vstack([cs,c2[1:]]); vs=np.vstack([vs,s2[1:]]); cl=np.vstack([cl,l2[1:]]); vl=np.vstack([vl,u2[1:]])
    c0,u0=(cs[0],vs[0]) if ws_start is None else (ws_start[:3],ws_start[3:])
    x,v=plummer(N,M,a,rng); x=x+c0; v=v+u0; ntot=nst+nx
    if nx>0 and nsnap_extra>1: snaps=np.unique(np.linspace(max(0,nst-nx),ntot,nsnap_extra).round().astype(int))
    else: snaps=np.array([nst])
    snaps=snaps.astype(np.int32); ns=len(snaps); sx,sv=np.empty((ns,N,3)),np.empty((ns,N,3)); sw=np.zeros((ns,N),np.int32)
    # start angles: every star unwrapped to within 180 deg of the dwarf
    f0=np.degrees(math.atan2(c0@EY,c0@EX)); f=np.degrees(np.arctan2(x@EY,x@EX)); w=-np.round((f-f0)/360).astype(np.int32); w=np.ascontiguousarray(w)
    x=np.ascontiguousarray(x); v=np.ascontiguousarray(v)
    _s.run(P(v2),len(v2),DR,G*ml,al_of(ml),N,P(x),P(v),PI(w),M,eps,mode,ntot,dt,P(cs),P(cl),P(EX),P(EY),ns,PI(snaps),P(sx),P(sv),PI(sw))
    sg=np.sign(np.dot(np.cross(cs[nst],vs[nst]),POLE)); out=[]
    for k,n in enumerate(snaps):
        wd=plane_wind(cs[:n+1]) if ws_start is None else 0
        fd=np.degrees(math.atan2(cs[n]@EY,cs[n]@EX))+360*wd; fs=np.degrees(np.arctan2(sx[k]@EY,sx[k]@EX))+360*sw[k]
        out.append(dict(x=sx[k],v=sv[k],c=cs[n],u=vs[n],dphi=sg*(fs-fd),phid=fd,sg=sg,t=(n-nst)*dt*TU,fs=fs))
    return (out[0] if ns==1 else out),dict(cs=cs,vs=vs,cl=cl,nst=nst,dt=dt*TU,snaps=snaps,u0=u0,c0=c0,sg=sg)
def arm_bins(r,ph,lo=50.,hi=230.,w=5.,nmin=8,est='mean'):
    k=(ph>lo)&(ph<hi); r,ph=r[k],ph[k]; ib=((ph-lo)/w).astype(int); P_,R_,E_,N_,S_=[],[],[],[],[]
    for i in range(int((hi-lo)/w)):
        q=r[ib==i]
        if len(q)<nmin: continue
        if est=='median': m=np.median(q); s=1.25*1.4826*np.median(np.abs(q-m))+1e-3
        else:
            m,s=q.mean(),q.std()
            for _ in range(3):
                kk=np.abs(q-m)<3*s+1e-9
                if kk.sum()<max(4,0.5*len(q)): break
                m,s=q[kk].mean(),q[kk].std()
        P_.append(lo+w*(i+0.5));R_.append(m);E_.append(max(s/math.sqrt(len(q)),0.05));N_.append(len(q));S_.append(s)
    return tuple(np.array(z) for z in (P_,R_,E_,N_,S_))
def measure_sim(o,est='mean',half=25.,full=False,nmin=8,smooth=True):
    r=np.linalg.norm(o['x'],axis=1); res=[]; B=[]
    for s in (1,-1):
        b=arm_bins(r,s*o['dphi'],est=est,nmin=nmin); B.append(b); t=turn(b[0],b[1],b[2],half=half,smooth=smooth) if len(b[0])>=4 else None; res.append(t)
    if res[0] is None or res[1] is None: ans=(np.nan if res[0] is None else res[0][0],np.nan if res[1] is None else res[1][0],np.nan)
    else: ans=(res[0][0],res[1][0],360-res[0][1]-res[1][1])
    return (np.array(ans),res,B) if full else np.array(ans)
