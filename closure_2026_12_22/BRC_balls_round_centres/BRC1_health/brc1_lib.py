"""BRC1: the ball energy on lumpy matter, exactly. Matter = Gaussian lumps, so blurred density, its slopes and the mass in a sharp ball are closed forms.
Energy U = Newton - T1 - T2 (../FROZEN_CRITERIA.md, CANDIDATES.md section 1). kpc, km/s, Msun, or any units with G and a0 given.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os,sys
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v,"1")
sys.dont_write_bytecode=True; HERE=os.path.dirname(os.path.abspath(__file__))
import numpy as np
from scipy.special import gamma,loggamma,erf
from scipy.interpolate import CubicSpline
np.seterr(all="ignore")
FOOT={"canonical":9.3603e-11,"alt":1.1312e-10}; Gk=4.30091e-6; KP=3.0857e19; AK={f:a*KP/1e6 for f,a in FOOT.items()}
Q=.5; SIG=.05; RB=6.7; RA=43.; XB,XA=100.,1.; L0=.03
law=lambda b:(b+np.sqrt(b*b+4*b))/2                 # a0 = 1
extra=lambda b:2*b/(b+np.sqrt(b*b+4*b))              # law(b) - b without cancellation
def Pa(a,q=Q): return 1+q*np.sqrt(6)*np.exp(a*np.log(2/3)+loggamma(a+.5))*(.5-a)/(1+a)
# ---------- H by one Mellin integral, as a function of y = G m/(r^2 a0)
LY=np.arange(np.log(1e-14),np.log(1e12),.02)
def _mell(LYv,mut=False,q=Q):
    a=.25+1j*np.arange(-40,40.01,.04); w=np.exp(((a-1)+.5)*np.log(.25)+loggamma(a-1)+loggamma(.5-a))/gamma(-.5); w=w/(1 if mut else Pa(a,q)); return np.array([(w*np.exp(a*l)).sum().real for l in LYv])*.04/2/np.pi
class Tab:
    """a bracket K(y) >= 0 (a0 = 1): K, its integral I from 0, and for T1 the inverse of H"""
    def __init__(s,K): s.K=np.maximum(K,0); s.S=CubicSpline(LY,s.K); y=np.exp(LY); f=CubicSpline(LY,s.K*y); s.I_=f.antiderivative()(LY)+s.K[0]*y[0]/1.5; s.IS=CubicSpline(LY,s.I_)
    def k(s,y): ly=np.log(np.maximum(y,1e-300)); return np.where(ly<LY[0],s.K[0]*np.exp(.5*(ly-LY[0])),s.S(np.clip(ly,LY[0],LY[-1])))
    def i(s,y): ly=np.log(np.maximum(y,1e-300)); return np.where(ly<LY[0],s.I_[0]*np.exp(1.5*(ly-LY[0])),s.IS(np.clip(ly,LY[0],LY[-1])))
    def seg(s):
        """stretches of ln y on which H rises or falls (the solved H overshoots and rings, so it is not rising everywhere)"""
        if not hasattr(s,"_g"):
            sg=np.sign(np.diff(s.K)); big=np.abs(np.diff(s.K))>1e-9; cut=[0]; last=1
            for i in range(len(sg)):
                if big[i] and sg[i]!=last: cut.append(i); last=sg[i]
            s._g=cut+[len(LY)-1]
        return s._g
    def open_(s,yb,c):
        """Int_0^yb [H - c]_+ dy and the length of the part of (0, yb) where H > c"""
        yb,c=np.broadcast_arrays(np.asarray(yb,float),np.asarray(c,float)); tot=np.zeros(yb.shape); len_=np.zeros(yb.shape); g=s.seg(); neg=c<=0
        for j in range(len(g)-1):
            a,b=g[j],g[j+1]; ya=0. if j==0 else np.exp(LY[a]); ye=np.exp(LY[b]); up=j%2==0; k=s.K[a:b+1]; l=LY[a:b+1]
            x=np.exp(np.interp(c,k,l) if up else np.interp(c,k[::-1],l[::-1]))
            if j==0: x=np.where(c<s.K[0],np.exp(LY[0])*(np.maximum(c,1e-300)/s.K[0])**2,x)
            if up: lo,hi=np.where(c>=k[-1],ye,np.where(c<=k[0],np.where(j==0,x,ya),x)),ye
            else: lo,hi=ya,np.where(c>=k[0],ya,np.where(c<=k[-1],ye,x))
            hi=np.minimum(hi,yb); op=hi>lo; lo=np.where(op,lo,1e-30); hi=np.where(op,hi,1e-30); tot+=np.where(op,s.i(hi)-s.i(lo)-c*(hi-lo),0); len_+=np.where(op,hi-lo,0)
        return np.where(neg,s.i(yb)-c*yb,tot),np.where(neg,yb,len_)
def pushmat(ly,q=Q):
    """matrix of the centre factor's own pull on a lone point: pull(y) = K + M K, by a direct sum in ln r (second route; used for T2)"""
    n=len(ly); d=ly[1]-ly[0]; y=np.exp(ly); C=np.tril(np.ones((n,n)))*d*y[None,:]; i=np.arange(n); C[i,i]*=.5; C[:,0]=y[0]/1.5; C[0,0]=y[0]/1.5   # Int_0^y K dy by trapezoid
    W=C/y[:,None]; r=y**-.5; x=r[:,None]; t=1.5*x*x/r[None,:]**2; B=q*(d/2)*(6*x/r[None,:])*(1-t)*np.exp(-t); return B@W
_T={}
def tab1(mut=False):
    if ("1",mut) not in _T: _T["1",mut]=Tab(_mell(LY,mut))
    return _T["1",mut]
def tab2(sig=SIG,full=False):
    if ("2",sig) not in _T:
        ly=np.arange(np.log(1e-13),np.log(3e2),.02); y=np.exp(ly); tau=np.maximum(law(sig*y)-y,0); M=pushmat(ly); K=tau.copy()
        for k in range(4000):
            n=np.maximum(tau-M@K,0); e=np.abs(n-K).max(); K=.6*K+.4*n
            if e<1e-13: break
        pull=K+M@K; KK=np.where(LY<ly[0],np.sqrt(sig*np.exp(LY)),np.interp(LY,ly,K,right=0)); KK[np.exp(LY)>1]=0; t=Tab(KK); t.info=(y,tau,K,pull,k,e); t.S=lambda v:np.interp(v,LY,t.K); t.IS=lambda v:np.interp(v,LY,t.I_); _T["2",sig]=t
    return _T["2",sig]
# ---------- mass of a Gaussian lump (variance v) at distance d inside a sharp ball of radius r, and its slope in d
def ballf(r,d,v):
    sg=np.sqrt(v); d_=np.maximum(d,1e-3*sg); Em=np.exp(-(r-d_)**2/2/v); Ep=np.exp(-(r+d_)**2/2/v); c=1/np.sqrt(2*np.pi)
    F=.5*(erf((r+d_)/np.sqrt(2)/sg)+erf((r-d_)/np.sqrt(2)/sg))-sg*c/d_*(Em-Ep); Fd=c/sg*(Ep-Em)+sg*c/d_**2*(Em-Ep)-c/sg/d_*((r-d_)*Em+(r+d_)*Ep)
    g0=(2*np.pi*v)**-1.5*np.exp(-r*r/2/v); F1=-4*np.pi/3*r**3*g0/v; sm=d<1e-3*sg; F0=erf(r/np.sqrt(2)/sg)-2*c*r/sg*np.exp(-r*r/2/v)
    return np.where(sm,F0+F1*d*d/2,F),np.where(sm,F1*d,Fd)
def jets(p,s,M,X,V,order=3):
    """per lump, at points p (n,3) with blur s (n): density g, slope, Hessian, third slopes"""
    z=p[:,None,:]-X[None]; vt=V[None]+s[:,None]; g=M*(2*np.pi*vt)**-1.5*np.exp(-(z*z).sum(-1)/2/vt); a=z/vt[...,None]; I=np.eye(3)
    h=g[...,None,None]*(a[...,:,None]*a[...,None,:]-I/vt[...,None,None])
    if order<3: return g,-a*g[...,None],h
    e=1/vt[...,None,None,None]; aI=a[...,:,None,None]*I[None,None,None]; t=g[...,None,None,None]*(-a[...,:,None,None]*a[...,None,:,None]*a[...,None,None,:]+e*(a[...,None,None,:]*I[None,None,:,:,None]+a[...,None,:,None]*I[None,None,:,None,:]+aI)); return g,-a*g[...,None],h,t
def newton(p,s,M,X,V,it=40):
    """polish many peaks at once; returns places and a flag (converged and a true maximum)"""
    p=p.copy(); sv=np.sqrt(s+V.min()); ok=np.zeros(len(p),bool)
    for k in range(it):
        g,d,h=jets(p,s,M,X,V,2); r=g.sum(1); G=d.sum(1)/r[:,None]; Hs=h.sum(1)/r[:,None,None]-G[:,:,None]*G[:,None,:]; w=np.linalg.eigvalsh(Hs*sv[:,None,None]**2); neg=w[:,-1]<0
        st=np.where(neg[:,None],-np.linalg.solve(Hs-np.eye(3)*np.where(neg,0,1)[:,None,None]*(w[:,-1]+1)[:,None,None]/sv[:,None,None]**2,G[...,None])[...,0],0); n=np.sqrt((st**2).sum(1)); st*=np.minimum(1,.5*sv/np.maximum(n,1e-300))[:,None]; p=p+st; ok=neg&(np.sqrt((G**2).sum(1))*sv<1e-11)
        if (ok|~neg).all() and k>0: break
    return p,ok,w[:,-1]
def climb(s,M,X,V,extra_=None,it=60):
    """all maxima found by climbing from every lump, for each blur in s"""
    n=len(s); st=X if extra_ is None else np.concatenate([X,extra_]); k=len(st); p=np.repeat(st[None],n,0).reshape(-1,3); S=np.repeat(s,k)
    for _ in range(it): z=p[:,None]-X[None]; vt=V[None]+S[:,None]; lw=np.log(M)-1.5*np.log(vt)-(z*z).sum(-1)/2/vt; lw-=lw.max(1,keepdims=True); w=np.exp(lw)/vt; p=(w@X)/w.sum(1)[:,None]
    q,ok,_=newton(p,S,M,X,V); out=[]
    for i in range(n):
        l=[]
        for j in range(i*k,i*k+k):
            if ok[j] and not any(((q[j]-a)**2).sum()<1e-10*(s[i]+V.min()) for a in l): l.append(q[j])
        out.append(l)
    return out
_x8,_w8=np.polynomial.legendre.leggauss(8); _x20,_w20=np.polynomial.legendre.leggauss(20)
class Term:
    """one of the two terms. reads: masses that make the peaks and the first ball; other: cold matter that competes (T1 only)"""
    def __init__(s,which,G,a0,sig=SIG,mean=None,X=None,L=L0,rmax=None,step=.12,lessb=False,mut=False,noshift=False):
        s.w=which; s.G=G; s.a0=a0; s.tab=tab1(mut) if which==1 else tab2(sig); s.rb=(mean or (0.,0.))[0]; s.rc=(mean or (0.,0.))[1]; s.X=(XB if which==1 else XA) if X is None else X; s.L=L; s.rmax=rmax; s.step=step; s.lessb=lessb; s.noshift=noshift
    def V(s,Mb,C,r):
        """V, dV/dMb, dV/dC; Mb, C already less the mean where asked"""
        G,a0=s.G,s.a0; u=a0*r*r/G; yb=np.maximum(Mb,0)/u
        if s.w==2: return a0*u*s.tab.i(yb),a0*s.tab.k(yb),0*r
        c=C/u; v,le=s.tab.open_(yb,c); return a0*u*v,a0*np.maximum(s.tab.k(yb)-c,0)*(yb>0),-a0*le
    def branches(s,M,X,V,breaks=()):
        L=s.L; rm=s.rmax; e=np.exp(np.arange(np.log(L),np.log(rm)+s.step,s.step)); e[-1]=rm; e=np.unique(np.concatenate([e[e<=rm],[b for b in breaks if L<b<rm]])); e=e[np.concatenate([[True],np.diff(e)>1e-9*e[1:]])]
        al=climb(e*e/3,M,X,V); one=lambda p,r:newton(p[None],np.array([r*r/3]),M,X,V)
        def go(p,r0,r1):
            """follow a peak from r0 to r1; returns (reached?, place, end)"""
            r=r0; h=r1-r0; end=None
            for _ in range(400):
                rn=r+h; rn=r1 if (r1-rn)*np.sign(r1-r0)<=0 else rn; q,ok,_w=one(p,rn); good=ok[0]
                if good:
                    b,okb,_w=one(q[0],r); good=okb[0] and ((b[0]-p)**2).sum()<1e-6*(r*r/3+V.min())
                if good:
                    p=q[0]; r=rn
                    if r==r1: return True,p,r
                    if abs(h)<1e-13*r: return False,p,r
                    if end is None: h=min(h*2,r1-r,key=abs)
                    else: h=min(h,(end-r)/2,key=abs)
                else:
                    end=rn; h=(rn-r)/2
                    if abs(h)<1e-14*r: return False,p,r
            return False,p,r
        B=[]; live=[dict(r=[e[0]],p=[a],a=(e[0],0),b=None) for a in al[0]]
        for k in range(len(e)-1):
            used=[]; nx=[]
            for b in live:
                ok,p,r=go(b["p"][-1],e[k],e[k+1])
                if ok: b["r"].append(r); b["p"].append(p); used.append(p); nx.append(b)
                else: b["b"]=(r,1); b["pe"]=p; B.append(b)
            for q in al[k+1]:
                if not any(((q-u)**2).sum()<1e-8*(e[k+1]**2/3+V.min()) for u in used): ok,p,r=go(q,e[k+1],e[k]); nx.append(dict(r=[e[k+1]],p=[q],a=(r,0 if ok else 1),pa=p,b=None)); used.append(q)
            live=nx
        for b in live: b["b"]=(b["r"][-1],0); B.append(b)
        return B
    def nodes(s,b):
        """r, weight, first guess of the place, along one branch; ends that die get r = r* -+ D w^4"""
        R,W,PP=[],[],[]; r=list(b["r"]); p=[np.asarray(x) for x in b["p"]]
        for i in range(len(r)-1): la,lb=np.log(r[i]),np.log(r[i+1]); u=(la+lb)/2+(lb-la)/2*_x8; q=np.exp(u); f=((q-r[i])/(r[i+1]-r[i]))[:,None]; R.append(q); W.append(_w8*(lb-la)/2*q); PP.append(p[i]*(1-f)+p[i+1]*f)
        w=(_x20+1)/2; ww=_w20/2
        for end,r0,p0,pe in ((b["b"],r[-1],p[-1],b.get("pe")),(b["a"],r[0],p[0],b.get("pa"))):
            if end[1] and abs(end[0]-r0)>1e-13*r0: D=end[0]-r0; R.append(end[0]-D*w**4); W.append(4*w**3*ww*abs(D)); PP.append(pe+(p0-pe)*(w**2)[:,None])
        if not R: return np.zeros(0),np.zeros(0),np.zeros((0,3))
        return np.concatenate(R),np.concatenate(W),np.concatenate(PP)
    def value(s,m,x,v,kind,force=True,breaks=(),parts=False,field=None):
        """T and minus-energy slopes dT/dx_i for every lump; field = points where the added potential on ordinary and on cold matter is wanted"""
        rd=(kind==0) if s.w==1 else np.ones(len(m),bool); M,X,V=m[rd],x[rd],v[rd]; T=0.; F=np.zeros((3,len(m),3)); info=[]; phi=None if field is None else np.zeros((2,len(field)))
        mean=s.rb if s.w==1 else s.rb+s.rc
        for b in s.branches(M,X,V,breaks):
            r,w,p=s.nodes(b)
            if not len(r): continue
            S=r*r/3; p,ok,_=newton(p,S,M,X,V); g,d,h,t=jets(p,S,M,X,V); rho=g.sum(1); H=h.sum(1); Hi=np.linalg.inv(H); A=-S[:,None,None]*H/rho[:,None,None]; dt=np.linalg.det(A); f=rho/(rho+s.X*mean); D=np.where(ok&(dt>0),np.maximum(dt,0)**Q*f**(3*Q),0)
            z=x[None]-p[:,None]; dd=np.sqrt((z*z).sum(-1)); Fr,Fd=ballf(r[:,None],dd,v[None]); vol=4*np.pi/3*r**3; nn=z/np.maximum(dd,1e-300)[...,None]
            if s.w==1: Mb=(Fr*m)[:,kind==0].sum(1)-(vol*s.rb if s.lessb else 0); C=(Fr*m)[:,kind==1].sum(1)-vol*s.rc
            else: Mb=(Fr*m).sum(1)-vol*mean; C=0*r
            v_,vM,vC=s.V(Mb,C,r); T+=(w*D*v_).sum(); info.append((b["a"],b["b"],r,D,v_,p,w))
            if not force and phi is None: continue
            coef=np.where((kind==0)[None] if s.w==1 else True,vM[:,None],vC[:,None])*m[None]*Fd                       # dV/d(distance) per lump
            F1=(w*D)[:,None,None]*coef[...,None]*nn; F2=np.zeros_like(F1); F3=np.zeros_like(F1); th=t.sum(1); wd=w*D
            dlnD=Q*np.einsum("nij,nijk->nk",Hi,th); J=wd[:,None]*(v_[:,None]*dlnD-(coef[...,None]*nn).sum(1))
            F2[:,rd]=(wd*v_)[:,None,None]*(-Q*np.einsum("nij,nlijk->nlk",Hi,t)+(3*Q-3*Q*(1-f))[:,None,None]*d/rho[:,None,None])
            K=np.einsum("nij,nj->ni",Hi,J); F3[:,rd]=np.einsum("nlij,nj->nli",h,K)
            if s.noshift: F3[:]=0
            F+=np.stack([np.where(np.isfinite(a),a,0).sum(0) for a in (F1,F2,F3)])
            if phi is not None:
                xi=field[None]-p[:,None]; q2=(xi*xi).sum(-1); Gs=(2*np.pi*S)[:,None]**-1.5*np.exp(-q2/2/S[:,None]); Ai=np.linalg.inv(A); inn=(q2<(r*r)[:,None])
                u=Ai@np.ones((3,1)); trA=np.trace(Ai,axis1=1,axis2=2); xA=np.einsum("nfi,nij->nfj",xi,Ai); br=trA[:,None]-(xA*xi).sum(-1)/S[:,None]-3+3*(1-f)[:,None]
                a=(wd*vM)[:,None]*inn+(wd*v_*Q/rho)[:,None]*Gs*br+(0 if s.noshift else 1)*Gs/rho[:,None]*np.einsum("nfj,nj->nf",xA,J); a=np.where(np.isfinite(a),a,0); phi[0]-=a.sum(0); phi[1]-=((wd*vC)[:,None]*inn).sum(0) if s.w==1 else a.sum(0)
        return (T,F if parts else F.sum(0),info) if phi is None else (T,F.sum(0),info,phi)
def newtonU(m,x,v,G):
    z=x[:,None]-x[None]; d=np.maximum(np.sqrt((z*z).sum(-1)),1e-7); w=np.sqrt(2*(v[:,None]+v[None])); u=d/w; o=1-np.eye(len(m)); mm=G*m[:,None]*m[None]*o; E=erf(u); U=-(mm*E/d).sum()/2; fr=mm*(E/d**2-2/np.sqrt(np.pi)*np.exp(-u*u)/w/d); return U,-(fr[...,None]*z/d[...,None]).sum(1)
class System:
    def __init__(s,m,v,kind,G=Gk,terms=()): s.m,s.v,s.k,s.G,s.t=np.asarray(m,float),np.asarray(v,float),np.asarray(kind),G,terms
    def UF(s,x,force=True,breaks=()):
        U,F=newtonU(s.m,x,s.v,s.G)
        for t in s.t: a,f,_=t.value(s.m,x,s.v,s.k,force,breaks); U-=a; F=F+f
        return U,F
class Out:
    def __init__(s,name,tag=""): s.f=open(os.path.join(HERE,name+tag+".out"),"w"); s.bad=[]; s.miss=[]
    def P(s,t=""): print(t,flush=True); print(t,file=s.f,flush=True)
    def ck(s,n,ok,t):
        s.P(("PASS " if ok else "FAIL ")+n+": "+t)
        if not ok: s.bad.append(n)
        return bool(ok)
    def row(s,n,ok,t):
        s.P(("HOLDS " if ok else "MISSED ")+n+": "+t)
        if not ok: s.miss.append(n)
        return bool(ok)
    def end(s): s.P(f"checks failed: {s.bad} ; rows missed: {s.miss}"); s.f.close(); sys.exit(len(s.bad)>0)
