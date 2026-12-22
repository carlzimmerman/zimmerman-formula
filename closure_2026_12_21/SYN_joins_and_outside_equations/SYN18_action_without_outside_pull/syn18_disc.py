"""SYN18 core: form Q for flattened matter. In-plane and vertical extra pull of thin discs with their true vertical profile, plus a round bulge. Any length unit; a0 = 1 inside pull(), so matter is given as 4 pi G rho / a0.
P_l g_N = -4 pi G N l^2 grad(rho smoothed over l), so no Poisson solve is needed. Information only."""
import os,sys,numpy as np
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v,"1")
sys.dont_write_bytecode=True
from scipy.special import ive,erf
from syn18_point import HERE,NF,LX,value,law,law_extra
FUNC={k:np.load(f"{HERE}/func_{k}.npz")["F"] for k in ("Q1","A1","Q2","A2") if os.path.exists(f"{HERE}/func_{k}.npz")}
def boost(x,f=1): x=np.maximum(x,1e-30); return value("Q",FUNC[f"Q{f}"],x)/x           # nu_s - 1
def rker(A,S,t):
    """2D gaussian kernel (weight S dS not included): K, dK/dR, -dK/dS, -d2K/dRdS"""
    x=A*S/t; e=np.exp(-(A-S)**2/2/t)/t; i0,i1=ive(0,x)*e,ive(1,x)*e; return i0,(-A*i0+S*i1)/t,(S*i0-A*i1)/t,-(2*A*S*i0-(A*A+S*S)*i1)/t**2
def zprof(kind,h,z,l,n=81):
    """vertical profile (unit area) smoothed by l, and its slope. kind: exp, sech2, gauss (h = scale)"""
    if kind=="gauss": q2=h*h+l*l; p=np.exp(-z*z/2/q2)/np.sqrt(2*np.pi*q2); return p,-z/q2*p
    m=(np.arange(n)+.5)/n; zz=-h*np.log(1-m) if kind=="exp" else h*np.arctanh(m)          # equal-mass sheets of the upper half
    if l<.3*h:                                                                            # smoothing much below the thickness: profile itself, second-order corrected at the plane by the sheets
        n2=801; m=(np.arange(n2)+.5)/n2; zz=-h*np.log(1-m) if kind=="exp" else h*np.arctanh(m)
    a,b=z[:,None]-zz[None],z[:,None]+zz[None]; ea,eb=np.exp(-a*a/2/l/l),np.exp(-b*b/2/l/l); c=.5/len(zz)/np.sqrt(2*np.pi)/l; return c*(ea+eb).sum(1),-c*(a*ea+b*eb).sum(1)/l/l
def ball(r,b,l):
    """uniform ball of density 1 and radius b, smoothed by l: value and d/dr divided by r"""
    r=np.maximum(r,1e-2*l); s2=2**.5*l; em,ep=np.exp(-((r-b)/s2)**2),np.exp(-((r+b)/s2)**2); c=l/np.sqrt(2*np.pi)
    v=.5*(erf((r+b)/s2)-erf((r-b)/s2))-c/r*(em-ep); d=(ep-em)/np.sqrt(2*np.pi)/l+c/r**2*(em-ep)-c/r*(-(r-b)*em+(r+b)*ep)/l**2; return v,d/r
class Matter:
    """parts: list of (Sigma function on R, break radii, Smax, profile kind, thickness, group); bulge: (radii, densities inside each shell, group). Values are 4 pi G Sigma/a0 and 4 pi G rho/a0. group = index of the amplitude that multiplies it"""
    def __init__(s,parts,bulge=None): s.parts=parts; s.bulge=bulge
class Pull:
    """extra pull at (R,z) points, one z for all. Everything that does not depend on amplitudes is stored, so many mass-to-light ratios and a0 are cheap"""
    def __init__(s,m,R,z0=0.,ngrp=3,dl=.25,lmin=None,lmax=None,step=.4,nz=36,f=1,lcut=0.,local=70):
        s.R=np.asarray(R,float); s.f=f; s.dl=dl; s.z0=z0; s.L=[]; hs=min(p[4] for p in m.parts); smax=max(p[2] for p in m.parts) if m.parts else m.bulge[0][-1]; lmin=lmin or .3*min(hs,s.R[0]); lmax=lmax or 20*max(s.R[-1],smax); eps=.02
        for l in np.exp(np.arange(np.log(max(lmin,lcut)),np.log(lmax)+dl,dl)+(dl/2 if lcut>=lmin else 0)):
            far=smax+5*l; loc=far/(step*l)>local*9
            if loc: S=(np.floor(s.R[:,None]/(step*l))+np.arange(-14,15)[None]+.5)*step*l; wS=np.where(S>0,step*l,0.); S=np.maximum(S,1e-6*l)
            else: n=int(np.ceil(far/(step*l))); S=((np.arange(n)+.5)*step*l)[None]; wS=np.full(S.shape,step*l)
            wS=np.where(S<.6*step*l,wS*11/12,wS)                                              # end correction of the midpoint sum of S dS
            zm=5*l+max([8*p[4] for p in m.parts]+[z0 if z0<5*l else z0,0])+(z0 if z0>0 else 0); n1=max(nz,int(np.ceil(5.2*l/(step*l)))); 
            if zm>9*l:                                                                       # only heights the output kernel can see
                lo,hi=max(z0-5.2*l,0),z0+5.2*l; z=np.linspace(lo,hi,nz); wz=np.full(nz,z[1]-z[0]); wz[0]*=.5; wz[-1]*=.5
            else: q=(np.arange(nz+8)+.5)/(nz+8); z=zm*q**1.5; wz=zm*1.5*q**.5/(nz+8)
            G=np.zeros((ngrp,2)+S.shape+(len(z),))                                           # P_l g_N as (R,z) components per amplitude
            ls=[(l,1.)] if f==1 else [(l,2*NF[2]/NF[1]),(l*np.exp(eps),-NF[2]/NF[1]/2/eps),(l*np.exp(-eps),NF[2]/NF[1]/2/eps)]
            for lq,cq in ls:
                C=-NF[1]*lq*lq*cq
                for Sig,brk,sm,kind,h,g in m.parts:
                    pz,dz=zprof(kind,h,z,lq)
                    if loc:
                        v=np.arange(-28,29)*.2*lq; X=S[...,None]+v; w=np.where(X>0,.2*lq,0.); X=np.abs(X); k0,k1,_,_=rker(S[...,None],np.maximum(X,1e-9*l),lq*lq); q=Sig(X)*X*w; a,b=(k0*q).sum(-1),(k1*q).sum(-1)
                    else:
                        e=np.unique(np.concatenate([[0.],np.asarray(brk)[np.asarray(brk)<sm],[sm]])); k=np.maximum(np.ceil(np.diff(e)/min(.5*lq,sm/120)),2).astype(int); X=np.concatenate([a_+(np.arange(k_)+.5)*(b_-a_)/k_ for a_,b_,k_ in zip(e[:-1],e[1:],k)]); w=np.repeat(np.diff(e)/k,k); w[0]*=11/12
                        q=Sig(X)*X*w; k0,k1,_,_=rker(S[0][:,None],X[None],lq*lq); a,b=(k0@q)[None],(k1@q)[None]
                    G[g,0]+=C*b[...,None]*pz; G[g,1]+=C*a[...,None]*dz
                if m.bulge is not None:
                    rr,rho,g=m.bulge; r=np.sqrt(S[...,None]**2+z**2); d=0
                    for b_,dr in zip(rr,rho-np.append(rho[1:],0)):
                        if dr!=0: d=d+dr*ball(r,b_,lq)[1]
                    G[g,0]+=C*d*S[...,None]; G[g,1]+=C*d*z
            K=[]                                                                             # output kernels: extra pull toward the axis and toward the plane
            for lq,cq in ls:
                t=lq*lq; k0,k1,k2,k3=rker(s.R[:,None],S,t); w=S*wS; em,ep=np.exp(-(z0-z)**2/2/t),np.exp(-(z0+z)**2/2/t); c=1/np.sqrt(2*np.pi)/lq*wz
                g0=c*(em+ep); gd=c*(-(z0-z)*em+(z0+z)*ep)/t; ge=c*(-(z0-z)*em-(z0+z)*ep)/t; g2=c*(((z0-z)**2/t-1)*em-((z0+z)**2/t-1)*ep)/t     # even G, odd G' (for V_z), even G' (for V_R), odd G''
                K.append((-NF[1]*t*cq*dl,k3*w,k1*w,k2*w,k0*w,g0,gd,ge,g2))
            s.L.append((l,G,K,loc))
    def pull(s,amp,a0=1.,per=False):
        """amp: amplitudes per group (4 pi G rho in units of the a0 used here must be multiplied in by the caller through a0)"""
        aR=np.zeros(len(s.R)); az=np.zeros(len(s.R)); o=[]
        for l,G,K,loc in s.L:
            g=np.tensordot(amp,G,1); V=g*boost(np.hypot(g[0],g[1])/a0,s.f); p=0
            for c,k3,k1,k2,k0,g0,gd,ge,g2 in K:
                A,B,C,D=V[0]@g0,V[1]@gd,V[0]@ge,V[1]@g2
                p=p+c*np.stack([(k3*A).sum(1)+(k1*B).sum(1),(k2*C).sum(1)+(k0*D).sum(1)])
            aR+=p[0]; az+=p[1]; o.append(p)
        return (aR,az,np.array(o)) if per else (aR,az)
