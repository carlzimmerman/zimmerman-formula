"""HFL5 simulator: one halo of cold dark energy by direct summation on the graphics chip. Rules: FROZEN_CRITERIA.md. Units kpc, km/s, Msun; time in kpc/(km/s). kappa = 1/2, 5.41 and L* are fitted.
python3 -B hfl5_sim.py D seed [n]              -> cache/D_<seed>.npz        ordinary growth without a galaxy, z 49 to 0.3; n = points per box side (128)
python3 -B hfl5_sim.py run kind foot seed [opt] -> cache/<kind>_<foot>_<seed>[_opt].npz   kinds N, B, U from D's snapshot at z 4
Options: dt0.5 eps0.5 n160 early heavy edge0.75 edge1.33 lump0.5 nolimit flat noreact"""
import os,sys,json,time
import numpy as np, mlx.core as mx
HERE=os.path.dirname(os.path.abspath(__file__)); C=os.path.join(HERE,"cache"); G=4.30091e-6; H0=.0674; OM,OL=.315,.685; RHM=OM*3*H0**2/(8*np.pi*G); A0={f:a*3.0856775814913673e13 for f,a in (("canonical",9.3603e-11),("alt",1.1312e-10))}; UG=.9777922
MUT=os.environ.get("HFL5_MUTATE",""); BATCH=int(os.environ.get("HFL5_BATCH","8"))      # steps handed to the graphics chip at a time; changes nothing but the speed
SRC="""
    const device float4* Q=(const device float4*)pos; uint i=thread_position_in_grid.x; uint n=cnt[0]; float e2=par[0]; float3 p=Q[i].xyz; float3 a=float3(0.0f);
    for(uint j=0;j<n;j+=4){ for(uint k=0;k<4;k++){ float4 q=Q[j+k]; float3 d=q.xyz-p; float s=fast::rsqrt(fma(d.x,d.x,fma(d.y,d.y,fma(d.z,d.z,e2)))); float w=q.w*s*s*s; a=fma(float3(w),d,a);} }
    acc[3*i]=a.x; acc[3*i+1]=a.y; acc[3*i+2]=a.z;
"""
KER=mx.fast.metal_kernel(name="hfl5",input_names=["pos","cnt","par"],output_names=["acc"],source=SRC)
def pull(x,m,eps):
    """pull of all points on all points; masses in units of 1e8 Msun keep single precision comfortable"""
    n=x.shape[0]; p=mx.concatenate([x,m[:,None]],axis=1).reshape(-1); assert n%4==0; return 1e8*G*KER(inputs=[p,mx.array([n],dtype=mx.uint32),mx.array([eps*eps],dtype=mx.float32)],grid=(n,1,1),threadgroup=(64,1,1),output_shapes=[(3*n,)],output_dtypes=[mx.float32])[0].reshape(n,3)
# ---- background
K_=1.5*np.sqrt(OL)*H0; a_of=lambda t:(OM/OL)**(1/3)*np.sinh(K_*t)**(2/3); t_of=lambda a:np.arcsinh(a**1.5*np.sqrt(OL/OM))/K_; Hub=lambda a:H0*np.sqrt(OM/a**3+OL)
_a=np.geomspace(1e-4,1.2,6000); _E=np.sqrt(OM/_a**3+OL); _i=np.concatenate([[0],np.cumsum(.5*(1/(_a*_E)[1:]**3+1/(_a*_E)[:-1]**3)*np.diff(_a))])+.4*_a[0]/(OM**1.5)*_a[0]**1.5; _D=_E*_i; _D/=np.interp(1,_a,_D); Dg=lambda a:float(np.interp(a,_a,_D)); dDda=lambda a:(Dg(a*1.002)-Dg(a*.998))/(.004*a)
def start(seed,n=128,L=20.,Rc=3.9,nu=2.6,RT=2.13,RG=1.):
    """peak-constrained random field (Hoffman & Ribak), displacement at the points of a cubic grid inside a sphere, outside tide; comoving Mpc, linear amplitudes of today"""
    from colossus.cosmology import cosmology; co=cosmology.setCosmology("hfl5",dict(flat=True,H0=67.4,Om0=OM,Ob0=.049,sigma8=.811,ns=.965)); h=.674
    dx=L/n; k1=2*np.pi*np.fft.fftfreq(n,dx); k1[n//2]=0; kx,ky,kz=np.meshgrid(k1,k1,k1[:n//2+1],indexing="ij"); k2=kx**2+ky**2+kz**2; k=np.sqrt(k2); k[0,0,0]=1; P=co.matterPowerSpectrum(np.clip(k,1e-4,1e3)/h)/h**3; P[k2==0]=0; P[n//2]=0; P[:,n//2]=0; P[:,:,n//2]=0   # no power in waves at the grid's own frequency
    # one noise field for every resolution: drawn on 128^3, finer grids share the large waves
    rng=np.random.default_rng(1000+seed); w=np.fft.rfftn(rng.standard_normal((128,)*3))
    if n!=128:
        w0=w; w=np.fft.rfftn(np.random.default_rng(5000+seed).standard_normal((n,)*3)); f=np.sqrt(n**3/128**3); q=np.r_[0:60,-60:0]; w[np.ix_(q,q,np.arange(60))]=w0[np.ix_(q,q,np.arange(60))]*f
    d=w*np.sqrt(P/dx**3); c0=n//2; ph=np.exp(1j*(kx+ky+kz)*c0*dx); wt=np.full(k.shape,2.); wt[:,:,0]=1; wt[:,:,-1]=1
    y=k*RT; TH=np.where(y>1e-3,3*(np.sin(y)-y*np.cos(y))/np.maximum(y,1e-3)**3,1.); GA=np.exp(-.5*k2*RG**2); W=[TH.astype(complex),1j*kx*GA,1j*ky*GA,1j*kz*GA]; val=[nu,0,0,0]
    cur=np.array([(wt*(q*d*ph)).sum().real/n**3 for q in W]); Q=np.array([[(wt*(a*np.conj(b)).real*P).sum()/(n**3*dx**3) for b in W] for a in W]); s=np.linalg.solve(Q,np.array(val)-cur); d=d+sum(P/dx**3*np.conj(q)*np.conj(ph)*u for q,u in zip(W,s))
    k2=np.where(k2==0,1.,k2); psi=[np.fft.irfftn(1j*q*d/k2,s=(n,)*3,axes=(0,1,2)) for q in (kx,ky,kz)]; g=(np.arange(n)-c0)*dx; X=np.stack(np.meshgrid(g,g,g,indexing="ij"),-1); r=np.sqrt((X**2).sum(-1)); inn=r<Rc
    de=np.fft.irfftn(d,s=(n,)*3,axes=(0,1,2)); do=np.fft.rfftn(np.where(inn,0,de)); K=(kx,ky,kz); T=np.array([[(wt*(K[i]*K[j]/k2*do*ph)).sum().real/n**3 for j in range(3)] for i in range(3)])
    return X[inn],np.stack([p[inn] for p in psi],-1),RHM*1e9*dx**3,T
# ---- galaxy
def law(gn,a0): return .5*(gn+np.sqrt(gn*gn+4*gn*a0))
class Galaxy:
    """kind N, B or U; mass history, edge, law. Everything as smooth functions of time read from a small table."""
    def __init__(s,kind,foot,mb=10**10.8,ah=4.5/1.815,opt=(),lay=None,quad=None,axis=None,static=None):
        s.k=kind; s.a0=A0[foot]; s.ah=ah; s.rc=1e9 if "nolimit" in opt else 500.; s.early="early" in opt; s.noreact="noreact" in opt; s.mb=mb*(1.7 if "heavy" in opt else 1); s.edge=.75 if "edge0.75" in opt else 1.33 if "edge1.33" in opt else 1.; s.st=static; s.quad=quad; s.ax=axis
        s.lay=None if lay is None else np.array(lay)
    def now(s,a):
        if s.st: return s.mb,s.st,1.
        z=1/a-1; m=s.mb*min(1.,np.exp(-.9*(z-(2. if s.early else .5)))); 
        if s.k!="B": return m,0.,1.
        L=s.lay; return m,s.edge*float(np.interp(z,L[:,0],L[:,2])),float(np.interp(z,L[:,0],L[:,3]))
def forces(x,m,eps,gal,xg,a):
    """acceleration of the points and of the galaxy"""
    if gal is None: return pull(x,m,eps),mx.zeros(3)
    M,R3,t=gal.now(a); d=x-xg; r=mx.sqrt((d*d).sum(1)+1e-6); 
    gn=G*M/(r+gal.ah)**2; glaw=.5*(gn+mx.sqrt(gn*gn+4*gn*gal.a0)); sgn=-1. if MUT=="sign" else 1.
    if gal.k=="B":
        out=r>R3; w=mx.where(out,m*t,0.); acc=pull(x,w,eps); g3=G*M/(R3+gal.ah)**2; g3=float(g3+sgn*(law(g3,gal.a0)-g3)); MU=g3*R3**2/G
        gin=mx.where(out,g3*R3**2/(r*r+eps*eps)**1.5*r,gn+sgn*(glaw-gn)); acc=acc-(gin/r)[:,None]*d; ag=(w[:,None]*1e8*G*d/((r*r+eps*eps)**1.5)[:,None]).sum(0)
    else:
        acc=pull(x,m,eps); g=gn
        if gal.k=="U": gc=G*M/(gal.rc+gal.ah)**2; gc=float(law(gc,gal.a0)-gc); g=gn+sgn*mx.where(r<gal.rc,glaw-gn,gc*gal.rc**2/(r*r))
        acc=acc-(g/r)[:,None]*d; ag=((m*1e8/M*(gn if gal.noreact else g)/r)[:,None]*d).sum(0)                 # noreact: the galaxy feels only Newton's part of the pull back
    if gal.quad is not None:
        q=gal.quad; lr=mx.log(r); u=mx.clip((lr-q["l0"])/q["dl"],0,q["n"]-1.001); i=mx.floor(u).astype(mx.int32); f=u-i; p2=(q["phi"][i]*(1-f)+q["phi"][i+1]*f)*M/gal.mb; dp=(q["dphi"][i]*(1-f)+q["dphi"][i+1]*f)*M/gal.mb; n=gal.ax; e=d/r[:,None]; mu=(e*n).sum(1)
        F=-(dp*(1.5*mu*mu-.5))[:,None]*e-(3*p2*mu/r)[:,None]*(n-mu[:,None]*e); acc=acc+F
        s_=m if gal.k!="B" else mx.where(r>R3,m*t,0.); MT=M if gal.k!="B" else MU; ag=ag-(s_[:,None]*1e8/MT*F).sum(0)
    return acc,ag
def evolve(x,v,m,t0,t1,snaps,eps=lambda a:min(4.,16*a),dtm=.005,gal=None,xg=None,vg=None,tide=None,static=False,eta=.025):
    """leapfrog, kick drift kick; returns the states at the times in snaps"""
    x,v,m=mx.array(x.astype(np.float32)),mx.array(v.astype(np.float32)),mx.array((m/1e8).astype(np.float32)); xg=mx.array(np.asarray(xg if xg is not None else np.zeros(3),np.float32)); vg=mx.array(np.asarray(vg if vg is not None else np.zeros(3),np.float32)); lam=0. if static else H0**2*OL; Td=None if tide is None else mx.array(tide.astype(np.float32)); out=[]; t=t0; snaps=sorted(snaps); dtm=dtm/UG
    def F(x,xg,t):
        a=a_of(t) if not static else 1.; ac,ag=forces(x,m,eps(a),gal,xg,a)
        if not static:
            ac=ac+lam*x; ag=ag+lam*xg
            if Td is not None: c=-1.5*OM*H0**2/a**3*Dg(a); ac=ac+c*(x@Td); ag=ag+c*(xg@Td)
        return ac,ag
    ac,ag=F(x,xg,t); ns=0
    while t<t1*(1-1e-9):
        dt=dtm if static else min(dtm,eta/Hub(a_of(t))); nx=min([s for s in snaps if s>t*(1+1e-9)]+[t1]); k=max(1,int(np.ceil((nx-t)/dt-1e-9))); dt=min(dt,(nx-t)/k) if k<3 else dt
        v=v+ac*(dt/2); vg=vg+ag*(dt/2); x=x+v*dt; xg=xg+vg*dt; t+=dt; ac,ag=F(x,xg,t); v=v+ac*(dt/2); vg=vg+ag*(dt/2); ns+=1
        if ns%BATCH==0: mx.eval(x,v,xg,vg,ac,ag)
        if any(abs(t-s)<1e-6*s for s in snaps): out.append((t,np.array(x),np.array(v),np.array(xg),np.array(vg)))
    return out,ns
def centre(x,c,r0,nmin=100,m=None):
    """shrinking sphere"""
    c=np.array(c,float); r=r0
    while True:
        i=((x-c)**2).sum(1)<r*r
        if i.sum()<nmin: return c
        c=x[i].astype(float).mean(0) if m is None else np.average(x[i].astype(float),axis=0,weights=m[i]); r*=.93
rhoc=lambda z:3*H0**2*(OM*(1+z)**3+OL)/(8*np.pi*G)
def m200(x,c,mp,z,nmin=20):
    r=np.sort(np.sqrt(((x-c)**2).sum(1))); d=np.arange(1,len(r)+1)*mp/(4/3*np.pi*np.maximum(r,1.)**3)/rhoc(z); i=np.where(d[nmin:]<200)[0]; i=(i[0] if len(i) else 0)+nmin; return i*mp,r[i]
ZS=(4.,.7,.5,.3)
def clumps(x,mp,z,near,rad,top=12):
    """heaviest halos with centres among the densest 40 kpc cells of the points in near"""
    g=np.floor(x[near]/40).astype(int); u,k=np.unique(g,axis=0,return_counts=True); H=[]
    for j in np.argsort(-k)[:top]:
        c=centre(x,(u[j]+.5)*40,60.,30)
        if all(((c-h[0])**2).sum()>60**2 for h in H): H.append((c,*m200(x,c,mp,z)))
    return H
def pick(X,V4,lag,mp):
    """central halo = the heaviest one within 1 Mpc of the peak's points (those that started within 1 Mpc of it) at z 0.5; dropped if a heavier one lies within 1 Mpc of that, or if it is too light"""
    c0=np.median(X[2][lag],0); near=((X[2]-c0)**2).sum(1)<1000.**2; H=clumps(X[2],mp,.5,near,1000.,25); c5,M5,r5=max(H,key=lambda h:h[1]); d=np.sqrt(((X[2]-c5)**2).sum(1)); Mn=max([M for c,M,r in clumps(X[2],mp,.5,(d>r5)&(d<1000.),1000.,25) if ((c-c5)**2).sum()>r5**2]+[0])
    ok=bool(Mn<M5 and M5>.5*4/3*np.pi*(2.13e3)**3*RHM); core=np.argsort(d)[:200]; cen=[centre(X[j],np.median(X[j][core],0),r) for j,r in ((0,60.),(1,150.),(2,150.),(3,150.))]; i=((X[0]-cen[0])**2).sum(1)<20.**2; vc=V4[i].mean(0) if i.sum()>5 else V4[core].mean(0)
    return dict(cen=np.array(cen),vc=vc,M5=M5,r5=r5,ok=ok,Mn=Mn,seedpts=int(i.sum()))
def report(seed,tag,R,extra=""): print(f"D {seed}{tag} {extra}| M200(z .5) {R['M5']:.2e} r200 {R['r5']:.0f} heaviest neighbour {R['Mn']:.1e} -> {'accepted' if R['ok'] else 'dropped'} | points within 20 kpc of the seed galaxy at z 4: {R['seedpts']}",flush=True)
def order(q): k=len(q)-len(q)%4; return np.sort(np.argsort((q**2).sum(1),kind="stable")[:k])                                       # outermost one to three points left out: the count must divide by four
def runD(seed,n=128,tag="",**kw):
    q,psi,mp,T=start(seed,n); o=order(q); q,psi=q[o],psi[o]; a=1/50.; D=Dg(a); x=a*(q+D*psi)*1e3; v=Hub(a)*x+a*Hub(a)*a*dDda(a)*psi*1e3; t0=t_of(a); T0=time.time()
    S,ns=evolve(x,v,np.full(len(x),mp),t0,t_of(1/1.3),[t_of(1/(1+z)) for z in ZS],tide=T,**kw); X=np.stack([s[1] for s in S]); V=np.stack([s[2] for s in S]); lag=(q**2).sum(1)<1.; R=pick(X,V[0],lag,mp)
    np.savez(os.path.join(C,f"D_{seed}{tag}.npz"),x=X.astype(np.float32),v4=V[0].astype(np.float32),mp=mp,T=T,lag=lag,**R); report(seed,tag,R,f"points {len(x)} mass {mp:.2e} steps {ns} {time.time()-T0:.0f}s "); return R["ok"]
LAMU=json.load(open(os.path.join(HERE,"hfl5_lump.json"))) if os.path.exists(os.path.join(HERE,"hfl5_lump.json")) else {}
def scale(kind,foot,M5,opt=()):
    """length factor that brings the halo to the mass this reading asks for"""
    J=json.load(open(os.path.join(HERE,"hfl5_layout.json"))); M=J["ref200|0.5"][1] if kind!="U" else LAMU.get(foot,4.5e11)*(.5 if "lump0.5" in opt else 1.); return (M/M5)**(1/3)
def rung(kind,foot,seed,opt=(),quad=None,axis=None):
    tag=next((o for o in opt if o.startswith("n1")),""); D=np.load(os.path.join(C,f"D_{seed}{'_'+tag if tag else ''}.npz")); lam=scale(kind,foot,float(D["M5"]),opt); J=json.load(open(os.path.join(HERE,"hfl5_layout.json"))); T0=time.time()
    lay=J[f"{foot}|{'heavy' if 'heavy' in opt else 'early' if 'early' in opt else 'main'}"]; g=Galaxy(kind,foot,opt=opt,lay=lay,quad=quad,axis=axis); f=.5 if "eps0.5" in opt else 1.; x=D["x"][0]*lam; m=np.full(len(x),float(D["mp"])*lam**3)
    S,ns=evolve(x,D["v4"]*lam,m,t_of(.2),t_of(1/1.3),[t_of(1/(1+z)) for z in ZS[1:]],eps=lambda a:f*lam*min(4.,16*a),dtm=.004 if "dt0.5" in opt else .008,gal=g,xg=D["cen"][0]*lam,vg=D["vc"]*lam,tide=D["T"]); X=np.stack([s[1] for s in S]); XG=np.stack([s[3] for s in S])
    c=[centre(X[j],XG[j],40*lam,60) for j in range(3)]; off=[float(np.sqrt(((c[j]-XG[j])**2).sum())) for j in range(3)]; name=f"{kind}_{foot}_{seed}"+"".join("_"+o for o in opt)
    np.savez(os.path.join(C,name+".npz"),x=X.astype(np.float32),xg=XG,cen=np.array(c),off=off,mp=m[0],lam=lam); print(f"{name} steps {ns} {time.time()-T0:.0f}s scale {lam:.3f} | cold M200 at z .5 {m200(X[1],XG[1],m[0],.5)[0]:.2e} | galaxy off the cold centre by {off[0]:.1f} {off[1]:.1f} {off[2]:.1f} kpc",flush=True)
if __name__=="__main__":
    os.makedirs(C,exist_ok=True)
    if sys.argv[1]=="pick":                                                       # choose the central halo again in saved runs
        for k in sys.argv[2].split(","):
            f=os.path.join(C,f"D_{k}.npz"); D=dict(np.load(f)); q=start(int(k))[0]; D["lag"]=(q[order(q)]**2).sum(1)<1.; D.update(pick(D["x"],D["v4"],D["lag"],float(D["mp"]))); np.savez(f,**D); report(k,"",D)
    if sys.argv[1]=="D":
        n=int(sys.argv[3]) if len(sys.argv)>3 else 128
        for k in sys.argv[2].split(","): runD(int(k),n,tag="" if n==128 else f"_n{n}")
    if sys.argv[1]=="run":                                                       # names like B_canonical_3 or U_canonical_3_nolimit, in one queue
        for nm in sys.argv[2:]:
            if os.path.exists(os.path.join(C,nm+".npz")): continue
            p=nm.split("_"); opt=tuple(p[3:]); quad=axis=None
            if "flat" in opt: import hfl5_flat as FL; quad,axis=FL.field(p[0],p[1]),FL.axis(p[2])
            rung(p[0],p[1],int(p[2]),opt,quad,axis)
