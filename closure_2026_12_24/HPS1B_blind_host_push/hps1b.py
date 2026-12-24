"""HPS1B: joint push of host and satellite on a 3-D mesh; kappa=1/2, 5.41 FITTED; footings never pooled."""
import numpy as np, ctypes as ct, scipy.fft as sf, os, csv, sys
np.seterr(all="ignore")
HERE=os.path.dirname(os.path.abspath(__file__)); EXT=os.path.join(HERE,'../../_external_data')
L=ct.CDLL(os.path.join(EXT,'hps1b/hps1b.so'))
G=4.30091e-6; GYR=0.977792; EPS=.003; D0=.0741; E0=D0/(1-D0)
A0={'canonical':9.3603e-11*3.0857e13,'alt':1.1312e-10*3.0857e13}   # (km/s)^2/kpc
f4=np.float32
P=lambda a:a.ctypes.data_as(ct.c_void_p); d=ct.c_double; fl=ct.c_float
def Dof(e): return np.maximum(D0,e/(1+e))+EPS*e
def solve_e(gN):          # e - D(e) = gN  (law at rest)
    gN=np.asarray(gN,float); lo=np.zeros_like(gN); hi=gN+np.sqrt(gN)*2+1
    for _ in range(60):
        m=.5*(lo+hi); s=m-Dof(m)<gN; lo=np.where(s,m,lo); hi=np.where(s,hi,m)
    return .5*(lo+hi)
# ---------------- host
class Host:
    def __init__(s,foot,Mb=6.6e10):
        s.a0=A0[foot]; r=np.exp(np.linspace(np.log(.5),np.log(3000),6000)); s.lr0=np.log(.5); s.dl=np.log(r[1]/r[0])
        gN=G*Mb/(r+3)**2; e=solve_e(gN/s.a0); s.edge=np.interp(-E0,-e,r)
        gc=s.a0*Dof(e); Mce=np.interp(s.edge,r,gc*r*r/G)
        Mo=Mce+np.maximum(0,20*Mb-Mce)*np.clip(np.log(r/s.edge)/np.log(300/s.edge),0,1)
        g=np.where(r<s.edge,s.a0*e,gN+G*Mo/r**2); s.r=r; s.g=g; s.tab=np.ascontiguousarray(g/r); s.Mc=np.where(r<s.edge,gc*r*r/G,Mo)
        s.rho=np.gradient(s.Mc,r)/(4*np.pi*r*r); s.phi=np.concatenate([[0],np.cumsum(.5*(g[1:]+g[:-1])*np.diff(r))])
    def add(s,x,a,fin=1.,fout=1.): L.host(len(x),P(x),P(a),len(s.r),d(s.lr0),d(s.dl),P(s.tab),d(s.edge),d(fin),d(fout))
    def acc(s,x): a=np.zeros((1,3)); s.add(x.reshape(1,3).copy(),a); return a[0]
def orbit(H,x,v,T,dt=2e-4,back=False,stop=False,frac=1.):
    """leapfrog; returns t,x,v arrays; stop: at last time outside edge going backward"""
    sg=-1 if back else 1; x=x.copy();v=v.copy();X=[x.copy()];V=[v.copy()];n=int(T/dt)+1;dt=T/n
    a=H.acc(x)*frac
    for i in range(n):
        v=v+sg*.5*dt*a; x=x+sg*dt*v; a=H.acc(x)*frac; v=v+sg*.5*dt*a; X.append(x);V.append(v)
        if stop and np.linalg.norm(x)>H.edge: break
    return np.arange(len(X))*dt,np.array(X),np.array(V)
def satellites():
    want={}
    for l in open(os.path.join(HERE,'../SDR1_satellites_under_the_drag/sdr1_list.out')):
        if ' Rh ' in l:
            k=l.split()[0]; q=l.replace(',',' ').split(); want[k]=dict(kind=q[1],Rh=float(q[3]),sig=float(q[6]),Ms=float(q[10]))
    out=[]
    for r in csv.DictReader(open(os.path.join(EXT,'sdr1/lvdb_dwarf_mw.csv'))):
        if r['key'] not in want: continue
        F=lambda k:float(r[k]); ra,de=np.radians(F('ra')),np.radians(F('dec')); D=F('distance')
        p=np.array([np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]); ea=np.array([-np.sin(ra),np.cos(ra),0]); ed=np.array([-np.sin(de)*np.cos(ra),-np.sin(de)*np.sin(ra),np.cos(de)])
        R=np.array([[-.0548755604,-.8734370902,-.4838350155],[.4941094279,-.4448296300,.7469822445],[-.8676661490,-.1980763734,.4559837762]])
        v=F('vlos_systemic')*p+4.740470*D*(F('pmra')*ea+F('pmdec')*ed)
        x=R@p*D+np.array([-8.18,0,.0208]); vv=R@v+np.array([12.9,245.6,7.8])
        out.append(dict(name=r['key'],x=x,v=vv,**want[r['key']]))
    return out
# ---------------- body
class Body: pass
def spread(r,g,a,R):      # Plummer stars, isotropic Jeans, spread seen inside R
    n=(r*r+a*a)**-2.5; q=n*g; dr=np.diff(r); I=np.concatenate([np.cumsum((.5*(q[1:]+q[:-1])*dr)[::-1])[::-1],[0]])
    fr=np.where(r<=R,1,1-np.sqrt(np.clip(1-(R/np.maximum(r,R))**2,0,1))); w=fr*r*r
    return np.sqrt(np.trapz(I*w,r)/np.trapz(n*w,r))
def body(foot,Rh,sig,Ms,kind='H',a=None):
    a=a or Rh; r=np.exp(np.linspace(np.log(a*1e-3),np.log(a*3000),5000)); a00=A0[foot]
    def mk(w,cut=None,a0=a00,rmin=0):
        gN=G*w*Ms*r/(r*r+a*a)**1.5; e=solve_e(gN/a0); gc=a0*Dof(e)
        re=max(np.sqrt(12.5*G*w*Ms/(D0*a0)),rmin)
        o=np.where((e>E0))[0]
        if len(o) and not rmin: re=max(r[o[-1]],re*.5)
        if cut: re=min(re,cut)
        Mc=gc*r*r/G; M0=np.interp(re,r,Mc); Mc=np.minimum(np.where(r<re,Mc,M0),M0)
        b=Body(); b.r=r;b.g=gN+G*Mc/r**2;b.re=re;b.Mc=Mc;b.Mctot=M0;b.w=w;b.GMb=G*w*Ms;b.a=a;b.a0=a0;b.s=spread(r,b.g,a,Rh if a==Rh else a);return b
    def bis(fn,lo,hi):
        for _ in range(45):
            m=np.sqrt(lo*hi)
            if fn(m).s<sig: lo=m
            else: hi=m
        return fn(np.sqrt(lo*hi))
    if kind=='L': return mk(1.)
    if kind=='G':     # gift as a0 of the box
        rm=3*a; b=mk(1.,None,a00,rm); return bis(lambda q:mk(1.,None,q,rm),a00*1e-2,a00*1e4) 
    if mk(1.).s<sig: return bis(lambda w:mk(w),1.,1e6)
    return bis(lambda c:mk(1.,c),a*1e-2,a*1e3)
def fib(n,rng):
    i=np.arange(n)+.5; ph=np.pi*(1+5**.5)*i; z=1-2*i/n; z=rng.permutation(z) if 0 else z
    return np.c_[np.sqrt(1-z*z)*np.cos(ph),np.sqrt(1-z*z)*np.sin(ph),z]
def charge(b,n):          # quiet start: shells, each a rotated even net
    rng=np.random.default_rng(1); per=100; ns=n//per; f=(np.arange(ns)+.5)/ns*b.Mctot; k=b.r<=b.re*1.001; R=np.interp(f,b.Mc[k],b.r[k])
    x=np.zeros((ns*per,3)); u=fib(per,rng)
    for i in range(ns):
        Q,_=np.linalg.qr(rng.normal(size=(3,3))); x[i*per:(i+1)*per]=R[i]*u@Q
    return x,np.full(ns*per,b.Mctot/(ns*per))
def stars(b,n,seed=2):
    rng=np.random.default_rng(seed); r,g,a=b.r,b.g,b.a
    psi=np.concatenate([np.cumsum((.5*(g[1:]+g[:-1])*np.diff(r))[::-1])[::-1],[0]])+g[-1]*r[-1]
    nu=(1+(r/a)**2)**-2.5; dn=np.gradient(nu,r)/(-g)       # dnu/dpsi
    E=psi[::-1][1:][::12]; s=np.linspace(0,1,400)          # int_0^E dn/dpsi/sqrt(E-psi) dpsi, psi=E(1-u^2)
    I=np.array([np.trapz(np.interp(e*(1-s*s),psi[::-1],dn[::-1])*2*np.sqrt(e),s) for e in E]); f=np.maximum(np.gradient(I,E),0)
    m=rng.random(n)*.985; R=a/np.sqrt(np.maximum(m,1e-9)**(-2/3.)-1); ps=np.interp(R,r,psi); u=np.linspace(0,1,300)
    v=np.zeros(n)
    for i in range(n):
        c=np.cumsum(u*u*np.interp(ps[i]*(1-u*u),E,f)); v[i]=np.sqrt(2*ps[i])*np.interp(rng.random()*c[-1],c,u)
    def iso(): q=rng.normal(size=(n,3)); return q/np.linalg.norm(q,axis=1)[:,None]
    x=iso()*R[:,None]; w=iso()*v[:,None]; return x-0,w-w.mean(0)
# ---------------- mesh
class Mesh:
    def __init__(s,N,W,a0,rr=.7,sign=1.):
        s.N=N;s.M=N+2;s.C=N+1;s.W=W;s.h=W/(N+1);s.ih=1/s.h;s.a0=a0;s.rr=rr;s.sign=sign
        t=np.pi*np.arange(1,N+1)/(N+1);S=np.sin(t/2)**2;K=np.cos(t/2)**2
        A=4*s.ih**2*(S[:,None,None]*K[None,:,None]*K+K[:,None,None]*S[None,:,None]*K+K[:,None,None]*K[None,:,None]*S)
        s.iA=(1/A/(2*(N+1))**3).astype(f4); c=s.C; s.lam=np.zeros((3,c,c,c),f4); s.q=np.zeros((3,c,c,c),f4)
        g=np.arange(s.M)*s.h-W/2; X=np.array(np.meshgrid(g,g,g,indexing='ij')); wl=np.zeros((s.M,)*3,bool)
        for k in range(3): sl=[slice(None)]*3; sl[k]=[0,-1]; wl[tuple(sl)]=1
        s.wl=wl; s.Xw=X[:,wl]; s.fresh=True
    def lap(s,r): return sf.dstn(sf.dstn(r,type=1,overwrite_x=True)*s.iA,type=1,overwrite_x=True)
    def grad(s,p):
        o=np.empty((3,)+(s.C,)*3,f4); L.grad(s.M,fl(s.ih),P(p),P(o[0]),P(o[1]),P(o[2])); return o
    def gradT(s,v):
        o=np.empty((s.N,)*3,f4); L.gradT(s.M,fl(s.ih),P(v[0]),P(v[1]),P(v[2]),P(o)); return o
    def pad(s,p,wall=None):
        o=np.zeros((s.M,)*3,f4); o[1:-1,1:-1,1:-1]=p
        if wall is not None: o[s.wl]=wall
        return o
    def nodes(s,c):
        o=np.empty((3,)+(s.M,)*3,f4)
        for k in range(3): L.c2n(s.M,P(np.ascontiguousarray(c[k])),P(o[k]))
        return o
    def grav(s,rho,wall):    # wall: potential there
        z=np.zeros((s.N,)*3,f4); l=s.pad(z,wall); p=s.lap(-4*np.pi*G*rho[1:-1,1:-1,1:-1]-s.gradT(s.grad(l))); return -s.grad(s.pad(p,wall))
    def push(s,rho,wall,he,tol=4e-3,itmax=60,itmin=2):
        """he: even field h_ext/a0; wall: y/a0 there without the even part. returns h/a0 in cells"""
        z=np.zeros((s.N,)*3,f4); H0=-s.grad(s.pad(z,wall)); he=np.asarray(he,f4)
        H0+=he[:,None,None,None]; S=(s.sign*4*np.pi*G/s.a0*rho[1:-1,1:-1,1:-1]).astype(f4); n=s.C**3
        if s.fresh:
            m=np.linalg.norm(he)
            for k in range(3): s.q[k]=he[k]; s.lam[k]=he[k]/m*Dof(m) if m>0 else 0
            s.fresh=False; itmin=max(itmin,40); itmax=max(itmax,150)
        res=d()
        for it in range(itmax):
            v=s.lam+s.rr*(H0-s.q); p=s.lap((s.gradT(v)+S)/f4(s.rr)); h=H0-s.grad(s.pad(p))
            L.split(n,fl(s.rr),fl(D0),fl(EPS),*[P(h[k]) for k in range(3)],*[P(s.lam[k]) for k in range(3)],*[P(s.q[k]) for k in range(3)],ct.byref(res))
            dh=h-he[:,None,None,None]; nn=float((dh*dh).sum())+1e-12
            s.err=np.sqrt(res.value/nn)
            if it+1>=itmin and s.err<tol: break
        s.it=it+1; return h
    def ywall(s,Mq,c,he):    # far field of charge Mq at c (box coords) in the medium set by the host
        e=np.linalg.norm(he)
        if e<=0: return np.zeros(s.Xw.shape[1])
        Kt=Dof(e)/e; Kp=(1/(1+e)**2 if e>E0 else 0)+EPS; n=he/e; X=s.Xw-c[:,None]; pl=n@X; r2=(X**2).sum(0)-pl**2
        return s.sign*4*np.pi*G*Mq/s.a0/(4*np.pi*Kt*np.sqrt(Kp))/np.sqrt(r2/Kt+pl**2/Kp)
    def phiwall(s,Mq,c): return -G*Mq/np.sqrt(((s.Xw-c[:,None])**2).sum(0))
    def dep(s,x,m,o,rho=None):
        rho=np.zeros((s.M,)*3,f4) if rho is None else rho; ins=np.zeros(len(x),np.uint8); L.dep(s.M,d(s.ih),P(o),len(x),P(x),P(np.ascontiguousarray(m*s.ih**3)),P(rho),P(ins)); return rho,ins.astype(bool)
    def gath(s,F,x,o):
        a=np.empty_like(x); ins=np.zeros(len(x),np.uint8); L.gath(s.M,d(s.ih),P(o),len(x),P(x),P(F[0]),P(F[1]),P(F[2]),P(a),P(ins)); return a,ins.astype(bool)
def plum(x,a,c,GM,b2): L.plum(len(x),P(x),P(a),P(np.ascontiguousarray(c)),d(GM),d(b2))
def middle(x):
    c=np.median(x,axis=0)
    for _ in range(3): r=((x-c)**2).sum(1); c=np.median(x[r<=np.median(r)*4],axis=0)
    return c
def readout(xs,vs,Rh):
    c=middle(xs); y=xs-c; R=[];S=[]
    for k in range(3):
        q=np.delete(y,k,1); rp=np.sqrt((q**2).sum(1)); R.append(np.median(rp)); i=rp<Rh
        S.append(vs[i,k].std() if i.sum()>4 else 0.)
    return c,np.mean(R),np.mean(S)
KM=500*2.0891e-10
def run(sat,foot,kind='H',lam=1.,Mb=6.6e10,N=63,nc=40000,ns=4000,dtf=.1,Tcap=2.,host=True,small=False,meet=False,half=False,Talone=1.,seed=2,sign=1.,verbose=0,box=5.):
    Rh=sat['Rh']; H=Host(foot,Mb); a0=A0[foot]; b=body(foot,Rh,sat['sig'],sat['Ms'],kind,a=Rh/2 if small else None)
    if host:
        t,X,V=orbit(H,sat['x'],sat['v'],10/GYR,back=True,stop=True); T=t[-1]
        if half: T/=2
        i=np.searchsorted(t,T); i=min(i,len(t)-1); x0,v0=X[i],-V[i]*-1
        x0=x0.copy(); v0=v0.copy()
        if np.linalg.norm(x0)>=H.edge: x0=x0*(H.edge*.9999/np.linalg.norm(x0))
        never=t[-1]*GYR>9.99
    else: T=Talone/GYR; x0=np.zeros(3); v0=np.zeros(3); never=False
    xc,mc=charge(b,nc); vc=np.zeros_like(xc)+v0; xs,vs=stars(b,ns,seed); xs=np.ascontiguousarray(xs+x0); vs=np.ascontiguousarray(vs+v0); xc=np.ascontiguousarray(xc+x0)
    xb=x0.copy(); vb=v0.copy(); W=max(8*b.a,min(box*b.re,max(20*b.a,2.5*b.re))); m=Mesh(N,W,b.a0,sign=sign); gh=np.interp(b.a,b.r,b.g); dt=dtf*np.sqrt(b.a/gh)
    off=stars(b,200,9)[0]; off=off-off.mean(0); b2=b.a**2; rng=np.random.default_rng(5)
    nst=int(np.ceil(T/dt)); dt=T/nst; xo,vo=x0.copy(),v0.copy(); Mt=b.Mctot
    out=dict(name=sat['name'],foot=foot,kind=kind,lam=lam,T=T*GYR,never=never,w=b.w,re=b.re,Mc=b.Mctot,dt=dt*GYR,a0r=b.a0/a0,gself=float(np.max(b.g[(b.r<3*b.a)])),ghost=float(np.linalg.norm(H.acc(x0))) if host else 0)
    cin0=(((xc-x0)**2).sum(1)<Rh**2).sum(); thalf=None;tb=None;end='today'; its=[]
    _,R0,S0=readout(xs,vs,Rh); out.update(R0=R0,S0=S0)
    def forces():
        o=np.ascontiguousarray(xb-W/2); rho,ins=m.dep(xc,mc,o); Mi=mc[ins].sum(); ci=xc[ins].mean(0)-xb if ins.any() else np.zeros(3)
        ac=np.zeros_like(xc); as_=np.zeros_like(xs); ab=np.zeros((200,3)); xo_=np.ascontiguousarray(xb+off)
        g=m.nodes(m.grav(rho,m.phiwall(Mi,ci))) if Mi>0 else None
        rb=np.linalg.norm(xb); he=np.zeros(3)
        if host and rb<H.edge and lam>0: he=-lam*H.acc(xb)/b.a0
        if Mi>0:
            hh=m.push(rho,m.ywall(Mi,ci,he),he); its.append(m.it); hh=m.nodes(hh-he.astype(f4)[:,None,None,None])*f4(b.a0)
            a1,_=m.gath(g+hh,xc,o); ac+=a1; a2,i2=m.gath(g,xs,o); as_+=a2
            if (~i2).any(): z=np.ascontiguousarray(xs[~i2]); a=np.zeros_like(z); plum(z,a,xb+ci,G*Mi,1e-4*W*W); as_[~i2]+=a
            a3,_=m.gath(g,xo_,o); ab+=a3
        if (~ins).any():
            Mo=mc[~ins].sum(); co=xc[~ins].mean(0); sp=((xc[~ins]-co)**2).sum(1).mean()+(.3*W)**2; plum(xs,as_,co,G*Mo,sp); plum(xo_,ab,co,G*Mo,sp)
        plum(xc,ac,xb,b.GMb,b2); plum(xs,as_,xb,b.GMb,b2)
        if host: H.add(xc,ac,1-lam,1.); H.add(xs,as_); H.add(xo_,ab)
        return ac,as_,ab.mean(0),ins
    ac,as_,ab,ins=forces(); a_o=H.acc(xo) if host else np.zeros(3)
    ncap=int(min(nst,np.ceil(Tcap/GYR/dt))); hist=[]
    for k in range(nst):
        vc+=.5*dt*ac; vs+=.5*dt*as_; vb=vb+.5*dt*ab; vo=vo+.5*dt*a_o
        xc+=dt*vc; xs+=dt*vs; xb=xb+dt*vb; xo=xo+dt*vo
        if meet and host:
            r=np.sqrt((xc**2).sum(1)); rh=np.where(r<H.edge,np.interp(r,H.r,H.rho),0); hit=rng.random(len(xc))<-np.expm1(-KM*200*rh*dt); vc[hit]*=1-.075
            ce=np.floor((xc-xb+W/2)/m.h).astype(np.int64); key=ce[:,0]*1000003+ce[:,1]*1009+ce[:,2]; od=np.lexsort((rng.random(len(key)),key)); ks=key[od]
            u,inv,cn=np.unique(ks,return_inverse=True,return_counts=True); st=np.r_[0,np.cumsum(cn)[:-1]]; pos=np.arange(len(ks))-st[inv]
            i1=np.where((pos%2==0)&(pos+1<cn[inv]))[0]; p=-np.expm1(-KM*200*cn[inv[i1]]*mc[0]/m.h**3*dt); i1=i1[rng.random(len(i1))<p]; A,B=od[i1],od[i1+1]; dv=.075*(vc[A]-vc[B]); vc[A]-=dv; vc[B]+=dv
        ac,as_,ab,ins=forces(); a_o=H.acc(xo) if host else a_o
        vc+=.5*dt*ac; vs+=.5*dt*as_; vb=vb+.5*dt*ab; vo=vo+.5*dt*a_o; t=(k+1)*dt*GYR
        if k%4==0 or k==nst-1 or k+1==ncap:
            c,R,S=readout(xs,vs,Rh); r2=((xc-c)**2).sum(1); left=(r2<b.re**2).mean(); off_=np.linalg.norm(c-xo)
            if thalf is None and (r2<Rh**2).sum()<.5*cin0: thalf=t
            bad=R>2*Rh or S<.6*sat['sig'] or off_>10
            if bad and tb is None: tb=t
            if verbose and k%(4*verbose)==0: print(f"{t:.4f} R {R/Rh:.2f} S {S/sat['sig']:.2f} left {left:.3f} off {off_:.2f} it {m.it} err {m.err:.4f}",flush=True)
            if left<.02: end='bare';break
            if off_>10: end='lump';break
        if k+1>=ncap and k+1<nst: end='cut';break
    k1=k+1; out.update(R=R,S=S,left=left,off=off_,tmesh=t,thalf=thalf,end=end,its=float(np.mean(its)),leftRh=float((r2<Rh**2).sum()/max(cin0,1)))
    if end=='bare':          # stars alone in the host to today
        gb=b.GMb/(3*b2)**1.5 if b.GMb else 0; dt2=min(.1/np.sqrt(b.GMb/b.a**3)*2,1e-3); n2=int(np.ceil((T-k1*dt)/dt2)); n2=min(n2,12000)
        if n2>0:
            dt2=(T-k1*dt)/n2; xb_=xb.reshape(1,3).copy()
            def F():
                a=np.zeros_like(xs); H.add(xs,a); plum(xs,a,xb_[0],b.GMb,b2); q=np.zeros((1,3)); H.add(xb_,q); return a,q[0]
            a,q=F(); nx=max(1,n2//150)
            for j in range(n2):
                vs+=.5*dt2*a; xs+=dt2*vs; vb=vb+.5*dt2*q; xb_[0]+=dt2*vb; a,q=F(); vs+=.5*dt2*a; vb=vb+.5*dt2*q
                if tb is None and j%nx==0:
                    _,R,S=readout(xs,vs,Rh)
                    if R>2*Rh or S<.6*sat['sig']: tb=(k1*dt+(j+1)*dt2)*GYR
            _,xx,_=orbit(H,xo,vo,n2*dt2); xo=xx[-1]; c,R,S=readout(xs,vs,Rh); out.update(R=R,S=S,off=float(np.linalg.norm(c-xo)))
    if end=='lump':
        f=(b.GMb/G)/(b.GMb/G+left*b.Mctot); x=c.copy(); v=vs.mean(0); r=0; n2=int((T-k1*dt)/3e-4)+1; dt2=(T-k1*dt)/n2
        for j in range(n2):
            fr=1-lam*(1-f) if np.linalg.norm(x)<H.edge else 1.
            v=v+dt2*H.acc(x)*fr; x=x+dt2*v
        _,xx,_=orbit(H,xo,vo,T-k1*dt); out.update(off=float(np.linalg.norm(x-xx[-1])))
    if host and 'xx' not in dir() and end=='today': pass
    out['tbroken']=tb; out['broken']=bool(out['R']>2*Rh or out['S']<.6*sat['sig'] or out['off']>10); out['why']=('R' if out['R']>2*Rh else '')+('S' if out['S']<.6*sat['sig'] else '')+('P' if out['off']>10 else '')
    return out
