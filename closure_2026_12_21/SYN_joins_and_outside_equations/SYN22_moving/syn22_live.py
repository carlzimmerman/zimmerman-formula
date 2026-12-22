"""SYN22 B, C: live galaxies under the peaks law. python3 -B syn22_live.py check | run <what> <footing> [twin] [quarter] | show -> syn22_live.out
what: B1 (large galaxy), B2 (small one), B3 (ring), C (two small ones meet). Particles on a grid; ordinary gravity by Fourier transform, the extra pull by syn22_grid.c (B1, B2) or its second version syn22_grid2.c (B3, C: several peaks that melt together). twin: extra pull of the start, held fixed.
$SYN22_SCRATCH/grid2.dylib: clang -O3 -ffast-math -mcpu=native -shared -fPIC syn22_grid2.c (holds both). No data. kappa = 1/2 FITTED; footings never pooled."""
import sys,os,json,time,ctypes as ct; arg=sys.argv[1:]
import numpy as np, torch, syn22_few as F, syn20_lib as B0
DEV='mps' if torch.backends.mps.is_available() else 'cpu'
SC=os.environ["SYN22_SCRATCH"]; H=F.HERE; TU=977.7922; lib=ct.CDLL(SC+("/grid2.dylib" if os.path.exists(SC+"/grid2.dylib") else "/grid.dylib")); D=ct.c_double; pD=np.ctypeslib.ndpointer(float,flags="C"); pI=np.ctypeslib.ndpointer(np.int32,flags="C"); pB=np.ctypeslib.ndpointer(np.uint8,flags="C")
lib.extra.restype=D; lib.extra.argtypes=[pD,pI,D,pD,D,D,pD,pD,D,D,ct.c_int,D,D,ct.c_int,D,pD,pD,ct.c_int,ct.POINTER(ct.c_int)]; TWO=hasattr(lib,'extra2')
if TWO: lib.extra2.restype=D; lib.extra2.argtypes=lib.extra.argtypes
lib.deposit.argtypes=[ct.c_long,pD,D,pI,D,pD,pD,pB]; lib.force.argtypes=[ct.c_long,pD,pI,D,pD,pD,pB,pD,pD]
_S=B0.table(1); _lu=np.arange(np.log(1e-15),np.log(1e8),.01); _lE=_S(_lu); _kE=_S(_lu,1)
class Grid:
    def __init__(s,n,h,a0,m1,dl=.25): s.n=np.array(n,np.int32); s.h=h; s.o=-(s.n-1)*h/2.; s.a0,s.m1,s.dl,s.s0=a0,m1,dl,h**2; s.ns=int(2*np.log(60*max(n))/dl); k=[np.minimum(np.arange(2*q),2*q-np.arange(2*q))*h for q in n]; r2=k[0][:,None,None]**2+k[1][None,:,None]**2+k[2][None,None,:]**2; s.K=torch.fft.rfftn(torch.tensor((-F.GN/np.sqrt(r2+h*h)*1e8).astype(np.float32),device=DEV)); s.rho=np.zeros(n); s.pk=np.zeros((4000,6)); s.fix=None; s.two=False
    def ordinary(s,rho): n=s.n; u=float(rho.max()) or 1.; q=torch.tensor((rho/u).astype(np.float32),device=DEV); z=tuple(int(2*i) for i in n); return torch.fft.irfftn(torch.fft.rfftn(q,s=z)*s.K,s=z)[:n[0],:n[1],:n[2]].cpu().numpy().astype(float)*(u/1e8)
    def extra(s,rho):
        phi=np.zeros(s.n); c=ct.c_int(0); U=(lib.extra2 if s.two else lib.extra)(np.ascontiguousarray(rho),s.n,s.h,s.o,F.GN,s.a0,_lE,_kE,_lu[0],.01,len(_lu),s.s0,s.dl,s.ns,s.m1,phi,s.pk,4000,ct.byref(c)); s.np=c.value; return phi,U
    def put(s,x,m): s.x=np.ascontiguousarray(x); s.ins=np.zeros(len(x),np.uint8); lib.deposit(len(x),s.x,m,s.n,s.h,s.o,s.rho,s.ins); return s.rho
    def act(s,x,m):
        """acceleration of every particle, energy of place, particles outside the grid pulled as by one point"""
        rho=s.put(x,m); pN=s.ordinary(rho); UN=.5*(pN*rho).sum()
        if s.fix is None: pE,UE=s.extra(rho)
        else: pE=s.fix; UE=(pE*rho).sum()
        a=np.empty_like(s.x); p=np.empty(len(x)); lib.force(len(x),s.x,s.n,s.h,s.o,pN+pE,s.ins,a,p); out=s.ins==0
        if out.any(): c=np.average(x,0); b=x[out]-c; r=np.sqrt((b*b).sum(1)); M=m*len(x); a[out]=-(F.law(F.GN*M/r**2/s.a0)*s.a0/r)[:,None]*b
        if out.any() and s.two:                                               # second version: those outside pull back on those inside, and their energy of place is counted (grid's own value on a ring, carried on by the law of one point)
            a[~out]-=a[out].sum(0)/(~out).sum(); R0=.42*s.n[0]*s.h; t=np.arange(64)*np.pi/32; Y=np.ascontiguousarray(np.stack([c[0]+R0*np.cos(t),c[1]+R0*np.sin(t),0*t+c[2]],1)); q=np.empty_like(Y); z=np.empty(64); lib.force(64,Y,s.n,s.h,s.o,pN+pE,np.ones(64,np.uint8),q,z); u=np.geomspace(3,3000,3000); w=F.law(F.GN*M/u**2/s.a0)*s.a0; I=np.concatenate([[0],np.cumsum((w[1:]+w[:-1])/2*np.diff(u))]); UE+=m*(z.mean()+np.interp(r,u,I)-np.interp(R0,u,I)).sum()
        s.pN,s.pE=pN,pE; return a,UN+UE
def ring_mean(g,phi,R):
    """mean pull toward the axis at the radii R in the middle plane, over 64 directions, from a potential on the grid"""
    t=np.arange(64)*2*np.pi/64; X=np.stack([np.outer(R,np.cos(t)).ravel(),np.outer(R,np.sin(t)).ravel(),np.zeros(64*len(R))],1); a=np.empty_like(X); p=np.empty(len(X)); lib.force(len(X),np.ascontiguousarray(X),g.n,g.h,g.o,phi,np.ones(len(X),np.uint8),a,p); return -(a*X).sum(1).reshape(len(R),64).mean(1)/R
SET=dict(B1=dict(n=(128,128,48),h=.4,N=200000,parts=[("disc",4.6e10,2.6,.3),("bulge",.9e10,.7,0),("disc",1.2e10,5.,.25)],dt=1.5,T=3000,Rd=2.6),B2=dict(n=(128,128,48),h=.2,N=200000,parts=[("disc",1e9,1.5,.3)],dt=2.5,T=3000,Rd=1.5),B3=dict(n=(128,128,48),h=.2,two=True,rung=.125,N=200000,parts=[("ring",1e9,3.,.8)],dt=2.5,T=1000,Rd=3.),C=dict(n=(160,160,96),h=.5,two=True,rung=.125,N=100000,parts=[("disc",1e9,1.5,.3)],dt=3.,T=3000,Rd=1.5))
def places(P,N,g):
    """places drawn from the parts, equal masses; which part"""
    M=np.array([p[1] for p in P]); n=np.round(M/M.sum()*N).astype(int); X=[]; W=[]
    for i,(k,m,a,z) in enumerate(P):
        if k=="bulge": u=g.uniform(size=n[i])*.93; r=a*np.sqrt(u)/(1-np.sqrt(u)); q=g.normal(size=(n[i],3)); X.append(q/np.sqrt((q*q).sum(1))[:,None]*r[:,None])
        else:
            R=np.linspace(0,8*a if k=="disc" else a+5*z,4000); s=np.exp(-R/a) if k=="disc" else np.exp(-(R-a)**2/2/z**2); c=np.cumsum(s*R); r=np.interp(g.uniform(size=n[i]),c/c[-1],R); t=g.uniform(0,2*np.pi,n[i]); h=z if k=="disc" else .3; X.append(np.stack([r*np.cos(t),r*np.sin(t),h*np.arctanh(np.clip(2*g.uniform(size=n[i])-1,-.9999,.9999))],1))
        W.append(np.full(n[i],i))
    return np.concatenate(X),np.concatenate(W)
def galaxy(c,N,a0,seed,h=None,Q=1.5):
    """a settled start: places, then speeds from the grid's own pull (epicycles in the disc, balance across it, round balance in the bulge)"""
    g=np.random.default_rng(seed); X,W=places(c["parts"],N,g); m=sum(p[1] for p in c["parts"])/len(X); G=Grid((128,128,48),h or c["h"],a0,100*m,c.get("rung",.25)); G.two=c.get("two",False); rho=G.put(X,m).copy(); sy=(rho+rho.transpose(1,0,2)+rho[::-1]+rho[:,::-1]+rho[:,:,::-1]+rho[::-1,::-1])/6; p=G.ordinary(sy)+G.extra(sy)[0]; Rg=np.linspace(.5*G.h,50*G.h,200); gR=np.maximum(ring_mean(G,p,Rg),1e-9); vc=np.sqrt(gR*Rg); Om=vc/Rg; k2=np.maximum(np.gradient(Om**2,Rg)*Rg+4*Om**2,Om**2); R=np.sqrt(X[:,0]**2+X[:,1]**2); V=np.zeros_like(X); er=X[:,:2]/np.maximum(R,1e-9)[:,None]; et=np.stack([-er[:,1],er[:,0]],1)
    cnt=np.histogram(R[W!=1] if len(c["parts"])>1 else R,np.linspace(0,50*G.h,81)); Rm=(cnt[1][1:]+cnt[1][:-1])/2; Sig=np.convolve(np.pad(cnt[0]*m/(np.pi*np.diff(cnt[1]**2)),2,mode="edge"),np.ones(5)/5,"valid")
    for i,(kind,mm,a,z) in enumerate(c["parts"]):
        s=W==i; r=np.clip(R[s],Rg[0],Rg[-1]); w=g.normal(size=(s.sum(),3)); O,K2,v=np.interp(r,Rg,Om),np.interp(r,Rg,k2),np.interp(r,Rg,vc)
        if kind=="bulge":
            rr=np.sqrt((X[s]**2).sum(1)); q=np.geomspace(.05,60,400); gg=np.interp(q,Rg,gR,left=None)*np.minimum(1,q/Rg[0]); d=1/(q*(q+a)**3); I=np.cumsum((d*gg)[::-1]*np.gradient(q)[::-1])[::-1]/d; V[s]=w*np.sqrt(np.interp(rr,q,I))[:,None]; continue
        sr=np.minimum(Q*3.36*F.GN*np.interp(r,Rm,Sig)/np.sqrt(K2),.45*v+2.); hz=z if kind=="disc" else .3; zz=(np.arange(G.n[2])*G.h+G.o[2]); 
        tb=[]
        for q in Rg[::4]:                                                      # balance across the plane
            t=np.arange(16)*np.pi/8; Y=np.array([[q*np.cos(u),q*np.sin(u),y] for y in np.arange(.25,6,.5)*max(hz,G.h) for u in t]); A=np.empty_like(Y); P_=np.empty(len(Y)); lib.force(len(Y),np.ascontiguousarray(Y),G.n,G.h,G.o,p,np.ones(len(Y),np.uint8),A,P_); f=-A[:,2].reshape(-1,16).mean(1); y=np.arange(.25,6,.5)*max(hz,G.h); d=np.cosh(np.minimum(y/hz,300))**-2.; tb.append((f*d).sum()/d.sum()*(y[1]-y[0])*d.sum()/1. if False else (f*d).sum()/d[0]*(y[1]-y[0]))
        sz=np.sqrt(np.maximum(np.interp(r,Rg[::4],tb),1e-6)); sl=-2*r/a if kind=="disc" else -2*(r-a)*r/z**2*1.; vphi=np.sqrt(np.maximum(v**2+sr**2*(1-K2/4/O**2+sl),.04*v**2)); V[s,:2]=er[s]*(sr*w[:,0])[:,None]+et[s]*(vphi+sr*np.sqrt(K2)/2/O*w[:,1])[:,None]; V[s,2]=sz*w[:,2]
    return X-X.mean(0),V-V.mean(0),m,G,W
def look(G,x,m,c,W):
    """state of the galaxy: speed curve against the same matter made round, lumps, thickness, waves"""
    x=x-np.median(x,0); Rd=c["Rd"]; rho=G.put(x,m).copy(); R=np.linspace(1,min(5,.45*G.n[0]*G.h/Rd),25)*Rd; full=G.ordinary(rho)+(G.extra(rho)[0]); v=np.sqrt(np.maximum(ring_mean(G,full,R)*R,0)); g=np.random.default_rng(5); t=g.uniform(0,2*np.pi,len(x)); q=np.sqrt(x[:,0]**2+x[:,1]**2); y=np.stack([q*np.cos(t),q*np.sin(t),x[:,2]],1); r2=G.put(y,m).copy(); pN=G.ordinary(r2); law=np.sqrt(np.maximum(ring_mean(G,pN+G.extra(r2)[0],R)*R,1e-9)); gN=ring_mean(G,pN,R); form=np.sqrt(F.law(np.maximum(gN,1e-9)/G.a0)*G.a0*R)
    S=rho.sum(2); from scipy.ndimage import gaussian_filter; Sb=gaussian_filter(S,2); u=np.arange(G.n[0])*G.h+G.o[0]; rr=np.sqrt(u[:,None]**2+u[None]**2); k=np.minimum((rr/G.h).astype(int),63); mean=np.bincount(k.ravel(),Sb.ravel(),64)/np.maximum(np.bincount(k.ravel(),minlength=64),1); lump=(Sb>3*mean[k])&(rr>1.*Rd)&(rr<8*Rd); disc=q[(q>1.7*Rd)&(q<2.3*Rd)]; z=x[(q>1.7*Rd)&(q<2.3*Rd),2]; ang=np.arctan2(x[:,1],x[:,0]); s=(q>.5*Rd)&(q<3*Rd); wv=[float(abs(np.exp(1j*k_*ang[s]).mean())) for k_ in (1,2,3,4)]
    return dict(R=R.tolist(),v=v.tolist(),law=law.tolist(),form=form.tolist(),rms=float(np.sqrt((np.log(v/law)**2).mean())),lump=float(S[lump].sum()/S.sum()),thick=float(np.median(abs(z))*1.4826 if len(z)>30 else np.nan),waves=wv,centre_waves=[float(abs(np.exp(1j*k_*ang[q<1.5*Rd]).mean())) for k_ in (2,)],peaks=int(G.np),half=float(np.median(q)))
def run(what,ft,twin,quarter,T=None):
    c=SET[what]; a0=F.A0[ft]; N=c["N"]//(4 if quarter else 1); t0=time.time()
    if what=="C":
        X,V,m,g0,W=galaxy(SET["B2"],N,a0,1); X2,V2,_,_,_=galaxy(SET["B2"],N,a0,2); t=np.radians(60); Q=np.array([[1,0,0],[0,np.cos(t),-np.sin(t)],[0,np.sin(t),np.cos(t)]]); X2,V2=X2@Q.T,V2@Q.T; b=F.Bodies([1e9,1e9],[1.,1.],[0,1],a0=a0,far=100.); e=[b.solve(np.array([[0,0,0],[d,0,0]],float))[0] for d in (30.,5.)]; vt=np.sqrt(2*(e[0]-e[1])/5e8)*5/30/np.sqrt(1-1/36); off=np.array([15.,0,0]); vv=np.array([-0.,vt/2,0]); half=len(X); X=np.concatenate([X-off,X2+off]); V=np.concatenate([V-vv,V2+vv]); W=np.repeat([0,1],[half,len(X2)])
    else: X,V,m,g0,W=galaxy(c,N,a0,1)
    new=lambda:(lambda g:(setattr(g,"two",c.get("two",False)),g)[1])(Grid(c["n"],c["h"],a0,100*m,c.get("rung",.25))); G=new(); A,U=G.act(X,m); 
    if twin: G.fix=G.pE.copy(); A,U=G.act(X,m)
    dt=c["dt"]/TU; n=int((T or c["T"])/c["dt"]); E=[]; look0=look(new(),X,m,c,W) if what!="C" else None; sep=[]; hist=[]; P0=m*V.sum(0); K0=.5*m*(V*V).sum(); E.append((0,K0,U)); cm=[X.mean(0)]
    for i in range(1,n+1):
        V+=dt/2*A; X=X+dt*V; A,U=G.act(X,m); V+=dt/2*A
        if i%20==0 or i==n:
            E.append((i*c["dt"],.5*m*(V*V).sum(),U)); cm.append(np.median(X,0) if what!="C" else X.mean(0))
            if what=="C": a,b=[np.median(X[W==j],0) for j in (0,1)]; sep.append(float(np.sqrt(((a-b)**2).sum())))
            if i%200==0 and what!="C": q=look(new(),X,m,c,W); hist.append((i*c["dt"],q["rms"],q["lump"],q["thick"],q["waves"],q["centre_waves"],G.np))
    E=np.array(E); tot=E[:,1]+E[:,2]; p1=m*V.sum(0); cm=np.array(cm); o=dict(what=what,ft=ft,twin=twin,quarter=quarter,N=len(X),T=n*c["dt"],seconds=time.time()-t0,energy=float(abs(tot-tot[0]).max()/E[:,1].max()),energy_end=float((tot[-1]-tot[0])/E[:,1].max()),drift=float(np.sqrt(((cm[-1]-cm[len(cm)//2])**2).sum())/(n*c["dt"]/2/TU)),flat=float((F.GN*m*len(X)*a0)**.25),momentum=float(np.sqrt(((p1-P0)**2).sum())/(m*len(X)/(2 if what=="C" else 1)*(F.GN*m*len(X)*a0)**.25)),out=int((G.ins==0).sum()),sep=sep,start=look0,end=look(new(),X,m,c,W) if what!="C" else None,hist=hist,E=E[::5].tolist()); tag=f"{what}_{ft}{'_twin' if twin else ''}{'_quarter' if quarter else ''}"; json.dump(o,open(f"{H}/parts/live_{tag}{'' if T is None else '_short'}.json","w"),default=float); np.savez_compressed(f"{SC}/live_{tag}.npz",X=X.astype(np.float32),V=V.astype(np.float32),W=W); return o
if __name__=="__main__" and arg[0]=="check":
    for a0,name in ((F.A0["canonical"],"canonical"),):
        G=Grid((128,128,48),.2,a0,1.); M=1e9; r0=np.zeros(G.n); c=np.array([64,64,24]); r0[tuple(c)]=M; t=time.time(); e,U=G.extra(r0); t=time.time()-t; x0=G.o+c*G.h; i=np.arange(4,60,8); g=-(e[64+i+1,64,24]-e[64+i-1,64,24])/2/G.h; r=i*G.h; w=B0.xlaw(F.GN*M/r**2/a0)*a0; print("one point: extra pull over the law at",r.round(1),(-g/w).round(4),f"{t:.2f} s, peaks {G.np}")
        g=np.random.default_rng(1); x=g.normal(size=(60000,3))*[1.5,1.5,.4]; x[:20000]+=[4,1,0]; m=M/60000; rho=G.put(x,m).copy(); G.m1=100*m; e,U=G.extra(rho); print("two blobs: peaks",G.np)
        for q in ((66,70,24),(84,69,25),(75,60,26)): d=2e-3*M; rho[q]+=d; up=G.extra(rho)[1]; rho[q]-=2*d; dn=G.extra(rho)[1]; rho[q]+=d; print("   potential at a node",round(e[q],3),"from the energy",round((up-dn)/2/d,3))
        M_=1e9; z=np.zeros(G.n); z[64,64,24]=M_; p=G.ordinary(z); print("ordinary potential of one point over -GM/sqrt(r^2+h^2)",[round(p[64+k,64,24]/(-F.GN*M_/np.hypot(k*G.h,G.h)),6) for k in (0,1,5,50)]); t,c=time.time(),time.process_time(); [G.act(x,m) for _ in range(5)]; print("one step",round((time.time()-t)/5,2),"s, of the processor",round((time.process_time()-c)/5,2)); c=time.process_time(); G.extra(rho); print("extra pull alone",round(time.process_time()-c,2))
if __name__=="__main__" and arg[0]=="run": o=run(arg[1],arg[2],"twin" in arg,"quarter" in arg,float(arg[-1]) if arg[-1].isdigit() else None); print({k:v for k,v in o.items() if k not in ("E","hist","sep")})
