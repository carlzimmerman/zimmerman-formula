import numpy as np
from numpy.random import default_rng
K=4.74047; GM=1.32712440018e20; AU=1.495978707e11
A0={'can':9.3603e-11,'alt':1.1303e-10}
EDGE=np.array([-1.5,-1.1,-.8,-.5,-.2,.1,.5,1.,2.2]); GG=np.arange(.7,1.61,.1)
B='WORK/wbaudit/blind/'
def ye(a0):
    go=1.778e-10; return (-a0+np.sqrt(a0*a0+4*go*go))/2/a0
# --- masses
_x=np.linspace(np.log(.2101),np.log(2.75),4000)
_m=4.887-5.693*_x+.4164*_x**2+.9611*_x**3
def mass_b(MG):
    m=np.exp(np.interp(MG,_m[::-1],_x[::-1])); return np.where((MG>.6)&(MG<11.1),m,np.nan)
TM=np.array([2.75,2.18,1.86,1.61,1.33,1.18,1.08,1.0,.94,.88,.82,.78,.70,.64,.59,.50,.44,.37,.30,.23,.18,.16,.12,.10,.08])
TG=np.array([.2,1.0,1.8,2.5,3.4,3.95,4.35,4.67,5.05,5.5,5.95,6.35,7.0,7.6,8.1,8.95,9.55,10.25,11.0,11.85,12.8,13.4,14.5,15.3,17.])
def mass_a(MG): return np.exp(np.interp(MG,TG,np.log(TM)))
def mag_of(m): return np.interp(np.log(m),np.log(TM[::-1]),TG[::-1])
RC=np.array([-.2,0,.2,.4,.6,.8,1.,1.2,1.5,1.8,2.,2.2,2.5,2.8,3.,3.3])
RG=np.array([.3,1.1,1.9,2.6,3.6,4.7,5.8,6.6,7.5,8.2,8.75,9.3,10.1,10.9,11.4,12.2])
def ridge(bp,MG):
    r=RG.copy()
    for _ in range(3):
        d=MG-np.interp(bp,RC,r); q=np.abs(d)<1.2
        for i,c in enumerate(RC):
            w=q&(np.abs(bp-c)<.1)
            if w.sum()>30: r[i]+=np.median(d[w])
    return r
def unit(ra,de):
    ra,de=np.radians(ra),np.radians(de); cr,sr,cd,sd=np.cos(ra),np.sin(ra),np.cos(de),np.sin(de)
    return (np.stack([cd*cr,cd*sr,sd],-1),np.stack([-sr,cr,0*cr],-1),np.stack([-sd*cr,-sd*sr,cd],-1))
def prep(z,offset=True,mass='b',ms=True):
    g=lambda k:np.asarray(z[k],float)
    p={}; r1,e1,n1=unit(g('ra1'),g('dec1')); r2,e2,n2=unit(g('ra2'),g('dec2'))
    th=2*np.arcsin(np.linalg.norm(r1-r2,axis=1)/2)*206264.806
    o1,o2=(g('parallax_offset1'),g('parallax_offset2')) if offset else (0,0)
    P1,P2=g('parallax1')-o1,g('parallax2')-o2; s1,s2=g('parallax_error1'),g('parallax_error2')
    p0=(P1/s1**2+P2/s2**2)/(1/s1**2+1/s2**2)
    d=(1/P1+1/P2)/2; s=th*1e3/P1  # th arcsec, plx mas -> AU
    MG1=g('phot_g_mean_mag1')+5*np.log10(P1/100); MG2=g('phot_g_mean_mag2')+5*np.log10(P2/100)
    f=mass_b if mass=='b' else mass_a
    M1,M2=f(MG1),f(MG2)
    ok=(MG1>.6)&(MG1<11.1)&(MG2>.6)&(MG2<11.1)
    if ms:
        c1,c2=g('bp_rp1'),g('bp_rp2'); r=ridge(np.r_[c1,c2],np.r_[MG1,MG2])
        ok&=(np.abs(MG1-np.interp(c1,RC,r))<1)&(np.abs(MG2-np.interp(c2,RC,r))<1)
    ok&=np.isfinite(M1+M2)
    dm=np.stack([g('pmra1')-g('pmra2'),g('pmdec1')-g('pmdec2')],-1)
    Cxx=g('pmra_error1')**2+g('pmra_error2')**2; Cyy=g('pmdec_error1')**2+g('pmdec_error2')**2
    Cxy=g('pmra_pmdec_corr1')*g('pmra_error1')*g('pmdec_error1')+g('pmra_pmdec_corr2')*g('pmra_error2')*g('pmdec_error2')
    mu=np.hypot(dm[:,0],dm[:,1])
    # space motion of the pair
    rv1,rv2,re1,re2=g('radial_velocity1'),g('radial_velocity2'),g('radial_velocity_error1'),g('radial_velocity_error2')
    b1=np.isfinite(rv1)&(~np.isfinite(rv2)|(re1<=np.nan_to_num(re2,nan=1e9)))
    rv=np.nan_to_num(np.where(b1,rv1,rv2))
    v1=K*(g('pmra1')[:,None]*e1+g('pmdec1')[:,None]*n1)/p0[:,None]+rv[:,None]*r1
    v2=K*(g('pmra2')[:,None]*e2+g('pmdec2')[:,None]*n2)/p0[:,None]+rv[:,None]*r2
    V=(v1+v2)/2
    D=lambda a,b:(a*b).sum(1)
    per=np.stack([D(V,e1)-D(V,e2),D(V,n1)-D(V,n2)],-1)*(p0/K)[:,None]
    vt=np.stack([(g('pmra1')+g('pmra2'))/2,(g('pmdec1')+g('pmdec2'))/2],-1)
    M=M1+M2; vc=np.sqrt(GM*M/(s*AU))/1e3
    p.update(th=th,P1=P1,P2=P2,s1=s1,s2=s2,p0=p0,off1=(P1*0+o1),s=s,d=d,M1=M1,M2=M2,M=M,MG1=MG1,MG2=MG2,G1=g('phot_g_mean_mag1'),G2=g('phot_g_mean_mag2'),
      bp1=g('bp_rp1'),bp2=g('bp_rp2'),
      dm=dm,Cxx=Cxx,Cyy=Cyy,Cxy=Cxy,mu=mu,per=per,vt=vt,vc=vc,u=K*mu*d/vc,uc=K*np.hypot(dm[:,0]-per[:,0],dm[:,1]-per[:,1])*d/vc,gN=GM*M/(s*AU)**2,
      drv=rv1-rv2,srv=np.hypot(re1,re2),pe1=np.sqrt(g('pmra_error1')*g('pmdec_error1')),pe2=np.sqrt(g('pmra_error2')*g('pmdec_error2')),ok=ok)
    p['su']=np.sqrt((Cxx+Cyy)/2)*K*d/vc
    return p
def cut(p,q): return {k:v[q] for k,v in p.items()}
# --- orbits: bank in units a=1, GM=1
def bank(n,ecc,slope,rng):
    x=rng.random(n)
    e={'thermal':np.sqrt(x),'flat':x,'e1.3':x**(1/2.3)}[ecc]*.9999
    m=rng.random(n)*2*np.pi; E=np.where(e>.8,np.pi,m+e*np.sin(m)*.5)
    for _ in range(60):
        E=E-np.clip((E-e*np.sin(E)-m)/(1-e*np.cos(E)),-1,1)
    c,s=np.cos(E),np.sin(E); r=1-e*c; q=np.sqrt(1-e*e)
    X=np.stack([c-e,q*s],-1); W=np.stack([-s,q*c],-1)/r[:,None]
    a,b=axes(n,rng)
    P=X[:,:1]*a+X[:,1:]*b; U=W[:,:1]*a+W[:,1:]*b
    rho=np.hypot(P[:,0],P[:,1])
    w=rho**slope; idx=rng.random(n)*w.max()<w
    P,U,rho,e=P[idx],U[idx],rho[idx],e[idx]
    return dict(u=U*np.sqrt(rho)[:,None],z=P[:,2]/rho,rho=rho,e=e)
def axes(n,rng):
    a=rng.normal(size=(n,3)); a/=np.linalg.norm(a,axis=1)[:,None]
    b=rng.normal(size=(n,3)); b-=(a*b).sum(1)[:,None]*a; b/=np.linalg.norm(b,axis=1)[:,None]
    return a,b
def mock(p,rng,ncopy=60,ecc='thermal',slope=.6,a0=None,gammas=(1.,),speedcut=True,geom=True,errscale=1.,ucut=None,f3=0.,mscat=.05,corr=False,extracut=True):
    """returns idx (real pair), list of u arrays per gamma, weights per gamma"""
    n=len(p['s']); I=np.tile(np.arange(n),ncopy); N=len(I)
    bk=bank(1500000,ecc,slope,rng)
    j=rng.integers(len(bk['rho']),size=N); g=lambda k:p[k][I]
    M1,M2=g('M1'),g('M2'); T1,T2=M1*(1+mscat*rng.normal(size=N)),M2*(1+mscat*rng.normal(size=N)); Mt=T1+T2
    p0=g('p0'); th=g('th'); s0=th*1e3/p0
    extra=np.zeros((N,2)); erv=np.zeros(N)
    if f3>0:
        from thirds import thirds
        Mt,extra,erv=thirds(p,I,T1,T2,s0,p0,bk,j,rng,f3)
    vc0=np.sqrt(GM*Mt/(s0*AU))/1e3; Ov=bk['u'][j]
    y=g('gN')/a0; ff=ye(a0)/(ye(a0)+y)
    cxx,cyy,cxy=g('Cxx'),g('Cyy'),g('Cxy')
    L11=np.sqrt(cxx); L21=cxy/L11; L22=np.sqrt(np.maximum(cyy-L21**2,0)); a,b=rng.normal(size=N)*errscale,rng.normal(size=N)*errscale
    base=np.stack([L11*a,L21*a+L22*b],-1)+extra*(p0/K)[:,None]
    per=g('per')
    if geom:
        base+=-g('vt')*(bk['z'][j]*s0/206264.806*p0*1e-3)[:,None]
        if not corr: base+=per
    P1=p0+g('s1')*rng.normal(size=N); P2=p0+g('s2')*rng.normal(size=N); s_=th*1e3/P1; d_=(1/P1+1/P2)/2
    sd=np.hypot(g('s1')/P1**2,g('s2')/P2**2)*1e3
    keep0=np.abs(1/P1-1/P2)*1e3<np.minimum(4*sd,8.)
    if not extracut: keep0[:]=True
    drv=g('drv'); hr=np.isfinite(drv); srv=np.nan_to_num(g('srv'))
    res=[];wt=[]
    vc_=np.sqrt(GM*g('M')/(s_*AU))/1e3
    nrv=rng.normal(size=N); raw=P1+g('off1')
    for G in gammas:
        B_=1+(G-1)*ff
        dm=Ov[:,:2]*(vc0*B_*p0/K)[:,None]+base; mu=np.hypot(dm[:,0],dm[:,1]); u=K*mu*d_/vc_
        k=keep0.copy()
        if extracut: k&=~hr|(np.abs(Ov[:,2]*vc0*B_+erv+nrv*srv)<np.maximum(3*srv,3*vc_))
        if speedcut:
            mu2=np.hypot(dm[:,0]+per[:,0],dm[:,1]+per[:,1]) if corr else mu
            sig=np.sqrt(np.maximum(dm[:,0]**2*cxx+dm[:,1]**2*cyy+2*dm[:,0]*dm[:,1]*cxy,0))/mu
            k&=mu2<.44428*raw**1.5*th**-.5+2*sig
        if ucut: k&=u<ucut
        c=np.bincount(I[k],minlength=n); w=np.where(k,1/np.maximum(c[I],1),0.)
        res.append(u);wt.append(w)
    return I,res,wt
def wmed(x,w):
    o=np.argsort(x); c=np.cumsum(w[o]); return x[o][min(np.searchsorted(c,.5*c[-1]),len(x)-1)]
def binof(p,a0): return np.digitize(np.log10(p['gN']/a0),EDGE)-1
def model(p,a0,rng,**kw):
    I,R,W=mock(p,rng,a0=a0,gammas=GG,**kw); b=binof(p,a0)[I]
    return np.array([[wmed(u[b==i],w[b==i]) if (b==i).any() else np.nan for i in range(8)] for u,w in zip(R,W)])
def boot(p,a0,rng,nb=200,u=None,w=None):
    u=p['u'] if u is None else u; b=binof(p,a0); w=np.ones(len(u)) if w is None else w
    m=np.full(8,np.nan); S=np.full((nb,8),np.nan)
    for i in range(8):
        q=np.where(b==i)[0]
        if len(q)<8: continue
        m[i]=wmed(u[q],w[q])
        for t in range(nb):
            r=q[rng.integers(len(q),size=len(q))]; S[t,i]=wmed(u[r],w[r])
    return m,S,np.array([(b==i).sum() for i in range(8)])
FG=np.arange(.7,1.6001,.002)
def fit(m,sg,mod):
    F=np.stack([np.interp(FG,GG,mod[:,i]) for i in range(8)],1)
    t=np.zeros(8,bool); t[6:]=True; v=np.isfinite(m)&np.isfinite(sg)&(sg>0)&np.isfinite(F).all(0); T=t&v; L=~t&v
    iv=F[:,T]**2/sg[T]**2; k=((m[T]*F[:,T]/sg[T]**2).sum(1))/iv.sum(1); vk=1/iv.sum(1)
    r=m[None]-k[:,None]*F; x=(r[:,L]/sg[L]); a=F[:,L]/sg[L]
    c=(x**2).sum(1)-vk*(x*a).sum(1)**2/(1+vk*(a**2).sum(1)); c=c+((r[:,T]/sg[T])**2).sum(1)
    i=np.argmin(c); z=np.full(8,np.nan); z[v]=r[i][v]/sg[v]; return FG[i],k[i],c[i],z
def measure(p,a0,mod,rng,u=None,w=None,nb=200):
    m,S,n=boot(p,a0,rng,nb,u,w); sg=np.nanstd(S,0); g,k,c,r=fit(m,sg,mod)
    gs=[fit(s,sg,mod)[:2] for s in S]; e=np.std(gs,0)
    return dict(gamma=g,err=e[0],k=k,kerr=e[1],chi2=c,res=r,n=n,med=m,sg=sg)
def show(tag,o): print(f"{tag:44s} gamma {o['gamma']:.3f} +- {o['err']:.3f}  k {o['k']:.3f} +- {o['kerr']:.3f}  chi2 {o['chi2']:5.1f}  N {o['n'].sum()}  chi2/bin",np.round(o['res']**2,1),flush=True)
