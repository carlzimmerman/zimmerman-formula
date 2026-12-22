"""'Peaked window' law, quick look. rho_s = matter smoothed by the heat flow (variance s per axis), c = -s Lap(rho_s)/(3 rho_s): 1 at a lone lump, 1/3 in a sheet, 0 in an even medium.
Energy = Newton + extra, extra = -Int ds Int d3z 2 pi G rho_s^2 e(u) w(c), u = G rho_s sqrt(s)/a0, w = max(c,0)^m. e(u) is solved so that one point mass gives g^2/(a0+g) = g_N. m = 0 is the plain heat-window law."""
import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
import math,sys,numpy as np
from scipy.interpolate import BSpline
from scipy.special import ive
KN=np.linspace(math.log(1e-13),math.log(1e8),96); HK=KN[1]-KN[0]; T=np.concatenate([KN[0]-HK*np.arange(3,0,-1),KN,KN[-1]+HK*np.arange(1,4)]); NB=len(T)-4
def W(c,m): cp=np.maximum(c,0.); return (np.ones_like(c),np.zeros_like(c)) if m==0 else (cp**m,m*cp**(m-1))
def solve(m,verbose=True):
    y=np.exp(np.linspace(math.log(1e-6),math.log(3e4),150)); D=y**-.5; ex=(np.sqrt(.25+1/y)-.5)*y             # G=M=a0=1
    ls=np.linspace(math.log(1e-9),math.log(1e11),520); s=np.exp(ls); dl=ls[1]-ls[0]; q=np.linspace(0,7,121)[1:]; dq=q[1]-q[0]
    rho=(2*math.pi*s)[:,None]**-1.5*np.exp(-q*q/2)[None,:]; u=rho*np.sqrt(s)[:,None]; c=(1-q*q/3)[None,:]*np.ones_like(u); w,wp=W(c,m); L=np.log(u); ok=L>KN[0]
    # e(u)=exp(-L/2)*S(L), S a spline: e=E*S, u e' = E*(S'-S/2)
    Bm=[BSpline.basis_element(T[j:j+5],extrapolate=False) for j in range(NB)]
    A=np.zeros((len(D),NB)); P=D[:,None,None]/np.sqrt(s)[None,:,None]; 
    a=q*P; e1=np.exp(-(q-P)**2/2); e2=np.exp(-(q+P)**2/2); num=e1-e2; A0=num/(2*a); d0=((q-P)*e1+(q+P)*e2)/(2*a)-A0/P
    n2=((q-P)**2-1)*e1-((q+P)**2-1)*e2; d2=((q-P)*((q-P)**2-3)*e1+(q+P)*((q+P)**2-3)*e2)/(2*a)-n2/(2*a)/P
    vol=(2*math.pi)**-1.5*4*math.pi*q*q*dq; pre=-(vol*(1/np.sqrt(s))[:,None]*(s*dl)[:,None])                  # Int ds Int d3z K_s, force = d/dd
    E=np.exp(-L/2)*ok
    for j in range(NB):
        S=np.nan_to_num(Bm[j](L)); S1=np.nan_to_num(Bm[j].derivative()(L)) if np.any(S) else 0*S
        if not np.any(S): continue
        e=E*S; ue=E*(S1-S/2); Fr=2*math.pi*rho*((2*e+ue)*w-c*e*wp); Fq=-2*math.pi*rho*e*wp/3                  # W_rho ; W_q/s
        A[:,j]=(pre*(d0*Fr+d2*Fq)).sum((1,2))
    tot=y+ex; R=np.diff(np.eye(NB),3,axis=0)*3e-4; X=np.linalg.lstsq(np.vstack([A/tot[:,None],R]),np.concatenate([ex/tot,np.zeros(len(R))]),rcond=None)[0]
    miss=np.abs(A@X-ex)/tot
    if verbose: print("m=%d: point mass gives the law within %.1e; deep constant e*sqrt(u) = %.4f"%(m,miss.max(),float(BSpline(T,X,3)(math.log(1e-6)))))
    return X
class Law:
    def __init__(s,m,X): s.m=m; g=np.linspace(KN[0]+1e-9,KN[-1]-1e-9,40000); b=BSpline(T,X,3); s.g0=g[0]; s.dg=g[1]-g[0]; s.S=b(g); s.S1=b.derivative()(g)
    def fields(s,rho,q,ss,G,a0):
        """returns W_rho, W_q (without Newton) on arrays"""
        r=np.maximum(rho,1e-300); u=G*r*math.sqrt(ss)/a0; L=np.log(np.maximum(u,1e-300)); i=np.clip((L-s.g0)/s.dg,0,len(s.S)-1.001); j=i.astype(int); f=i-j
        S=(1-f)*s.S[j]+f*s.S[j+1]; S1=(1-f)*s.S1[j]+f*s.S1[j+1]; E=np.where(L>s.g0,np.exp(-np.maximum(L,s.g0)/2),0.); e=E*S; ue=E*(S1-S/2); c=-ss*q/(3*r); w,wp=W(c,s.m)
        return 2*math.pi*G*r*((2*e+ue)*w-c*e*wp),-2*math.pi*G*r*(ss/3)*e*wp
def k2(a,b,s):
    """2-D ring kernel k(a,b) (per unit b db) and its Laplacian in a"""
    x=a[:,None]*b[None,:]/s; i0=ive(0,x); K=np.exp(-(a[:,None]-b[None,:])**2/(2*s))*i0/s; r=ive(1,x)/i0
    return K,K*((a[:,None]**2+b[None,:]**2)/s**2-2/s-2*a[:,None]*b[None,:]*r/s**2)
def nz(z,v): N=np.exp(-z*z/(2*v))/math.sqrt(2*math.pi*v); return N,N*(z*z/v-1)/v
def shells(r,ri,mi,s):
    rs=math.sqrt(s); p=np.maximum(r,1e-6*rs)[...,None]/rs; q=ri/rs; a=p*q; e1=np.exp(-(q-p)**2/2); e2=np.exp(-(q+p)**2/2); sm=a<1e-4
    A0=np.where(sm,np.exp(-(q*q+p*p)/2),(e1-e2)/(2*np.maximum(a,1e-30))); A2=np.where(sm,(q*q+p*p-3)*np.exp(-(q*q+p*p)/2),(((q-p)**2-1)*e1-((q+p)**2-1)*e2)/(2*np.maximum(a,1e-30)))
    n=(2*math.pi*s)**-1.5; return n*(A0*mi).sum(-1),n*(A2*mi).sum(-1)/s
def pulls(comps,wts,laws,x0,z0,G,a0s,smin,smax,dls=.09,step=.3):
    """comps: list of ('disc',r,m,h) or ('ball',r,m). wts: list of weight vectors. laws: list. Extra inward radial pull at (x0,z0=0) or downward pull at (x0,z0).
    Returns array [law][weight][a0][point]"""
    x0=np.asarray(x0,float); vert=z0>0; eps=.02; out=np.zeros((len(laws),len(wts),len(a0s),len(x0))); l=np.arange(math.log(smin),math.log(smax),dls)
    pts=np.concatenate([x0*(1-eps),x0*(1+eps)]) if not vert else x0
    Rout=max(c[1].max() for c in comps)
    for rs in np.exp(l):
        s=rs*rs; st=step*rs; hi=min(pts.max()+7*rs,Rout+9*rs); rho=(np.arange(int(hi/st)+1)+.5)*st
        keep=(np.abs(rho[:,None]-pts[None,:]).min(1)<7*rs); rho=rho[keep]
        zz=np.arange(-7*rs+z0,7*rs+z0+1e-9,st) if vert else (np.arange(int(7/step)+1)+.5)*st
        comp=[]
        for c in comps:
            if c[0]=='disc':
                K,KL=k2(rho,c[1],s); Sg=K@c[2]/(2*math.pi); Sl=KL@c[2]/(2*math.pi); N,N2=nz(zz,s+c[3]**2); comp.append((Sg[:,None]*N,Sl[:,None]*N+Sg[:,None]*N2))
            else: comp.append(shells(np.sqrt(rho[:,None]**2+zz[None,:]**2),c[1],c[2],s))
        K,KL=k2(pts,rho,s); K=K*rho*st; KL=KL*rho*st
        if vert:
            e=eps*z0; Na,Na2=nz(zz-z0-e,s); Nb,Nb2=nz(zz-z0+e,s); N=(Na-Nb)*st/(2*e); N2=(Na2-Nb2)*st/(2*e)
        else: N,N2=nz(zz,s); N=2*N*st; N2=2*N2*st
        for iw,w in enumerate(wts):
            R=sum(a*c[0] for a,c in zip(w,comp)); Q=sum(a*c[1] for a,c in zip(w,comp))
            for ia,a0 in enumerate(a0s):
                for il,law in enumerate(laws):
                    F,Fq=law.fields(R,Q,s,G,a0); phi=-(K@(F@N)+KL@(Fq@N)+K@(Fq@N2))*2*s*dls              # ds = 2 s dln(rs)
                    out[il,iw,ia]+=phi if vert else (phi[len(x0):]-phi[:len(x0)])/(2*eps*x0)
    return out
if __name__=="__main__":
    ms=[int(a) for a in sys.argv[1:]] or [0,2,3]; X={m:solve(m) for m in ms}; np.savez("laws.npz",**{str(m):X[m] for m in ms})
