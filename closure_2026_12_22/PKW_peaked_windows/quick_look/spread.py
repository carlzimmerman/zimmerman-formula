"""'Spread window' law, quick look. Weight c' = 1 - Var/(3s), Var = spread of the matter a Gaussian window sees about its own mean; exactly c' = -s Lap(ln rho_s)/3.
c' = 1 for one lump WHEREVER the window sits, 2/3 thread, 1/3 sheet, 0 even; never above 1 for positive matter. Extra energy density 2 pi G rho_s^2 e(u) max(c',0)^m; e(u) solved so that one point gives the law."""
from peak import *
def solve2(m,verbose=True):
    y=np.exp(np.linspace(math.log(1e-6),math.log(3e4),150)); D=y**-.5; ex=(np.sqrt(.25+1/y)-.5)*y
    ls=np.linspace(math.log(1e-9),math.log(1e11),520); s=np.exp(ls); dl=ls[1]-ls[0]; q=np.linspace(0,7,121)[1:]; dq=q[1]-q[0]
    rho=(2*math.pi*s)[:,None]**-1.5*np.exp(-q*q/2)[None,:]; u=rho*np.sqrt(s)[:,None]; L=np.log(u); ok=L>KN[0]
    Bm=[BSpline.basis_element(T[j:j+5],extrapolate=False) for j in range(NB)]; A=np.zeros((len(D),NB)); P=D[:,None,None]/np.sqrt(s)[None,:,None]
    a=q*P; e1=np.exp(-(q-P)**2/2); e2=np.exp(-(q+P)**2/2); num=e1-e2; A0=num/(2*a); d0=((q-P)*e1+(q+P)*e2)/(2*a)-A0/P                      # shell average of K, d/dP
    n2=((q-P)**2-1)*e1-((q+P)**2-1)*e2; d2=((q-P)*((q-P)**2-3)*e1+(q+P)*((q+P)**2-3)*e2)/(2*a)-n2/(2*a)/P                                    # shell average of s Lap K, d/dP
    # average over the shell of rs * dK/dr at radius q: B1=dA0/dq ; its d/dP
    B0=(-(q-P)*e1+(q+P)*e2)/(2*a)-A0/q; h=1e-4
    def b1(PP): aa=q*PP; f1=np.exp(-(q-PP)**2/2); f2=np.exp(-(q+PP)**2/2); return (-(q-PP)*f1+(q+PP)*f2)/(2*aa)-(f1-f2)/(2*aa)/q
    dB=(b1(P*(1+h))-b1(P*(1-h)))/(2*h*P)
    vol=(2*math.pi)**-1.5*4*math.pi*q*q*dq; pre=-(vol*(1/np.sqrt(s))[:,None]*(s*dl)[:,None]); E=np.exp(-L/2)*ok; lap=(q*q-3)[None,:]; gr=(-q)[None,:]          # s Lap rho/rho, rs grad rho/rho
    for j in range(NB):
        S=np.nan_to_num(Bm[j](L))
        if not np.any(S): continue
        S1=np.nan_to_num(Bm[j].derivative()(L)); e=E*S; ue=E*(S1-S/2)
        # W=2pi rho^2 e w(c'), c'=-(1/3)(lap - gr^2)=1 ; dc'/drho=-(1/(3rho))(-lap+2gr^2); dc'/dq=-s/(3rho); dc'/dp=s/(3rho^2), p=|grad rho|^2
        Fr=2*math.pi*rho*(2*e+ue+e*m*(lap-2*gr**2)/3); Fq=-2*math.pi*rho*e*m/3; Fg=2*math.pi*rho*e*m*2*gr/3                                 # Fg multiplies rs dK/dr
        A[:,j]=(pre*(d0*Fr+d2*Fq+dB*Fg)).sum((1,2))
    tot=y+ex; R=np.diff(np.eye(NB),3,axis=0)*3e-4; X=np.linalg.lstsq(np.vstack([A/tot[:,None],R]),np.concatenate([ex/tot,np.zeros(len(R))]),rcond=None)[0]; miss=np.abs(A@X-ex)/tot
    b=BSpline(T,X,3); uu=(1e-6,1e-4,1e-2,1.,100.)
    if verbose: print("m=%d: one point gives the law within %.1e; e(u) at 1e-6..100: %s"%(m,miss.max(),["%.4g"%(float(b(math.log(x)))/math.sqrt(x)) for x in uu]),flush=True)
    return X
class Law2(Law):
    def fields(s,rho,q,p,ss,G,a0):
        """W_rho, W_q, 2 W_p (to multiply grad rho . grad K); p = |grad rho|^2"""
        r=np.maximum(rho,1e-300); L=np.log(np.maximum(G*r*math.sqrt(ss)/a0,1e-300)); i=np.clip((L-s.g0)/s.dg,0,len(s.S)-1.001); j=i.astype(int); f=i-j
        S=(1-f)*s.S[j]+f*s.S[j+1]; S1=(1-f)*s.S1[j]+f*s.S1[j+1]; E=np.where(L>s.g0,np.exp(-np.maximum(L,s.g0)/2),0.); e=E*S; ue=E*(S1-S/2)
        g=L>s.g0+1e-6; q=np.where(g,q,0.); p=np.where(g,p,0.); R1=np.where(g,r,1.); a=ss*q/R1; b=ss*(p/R1)/R1; c=np.clip(-(a-b)/3,-50.,1.); w,wp=W(c,s.m); k=2*math.pi*G*r
        return k*((2*e+ue)*w+e*wp*(a-2*b)/3),-k*(ss/3)*e*wp,2*(2*math.pi*G)*(ss/3)*e*wp
def k2g(a,b,s):
    """ring kernel, Laplacian in a, derivative in a"""
    x=a[:,None]*b[None,:]/s; i0=ive(0,x); r=ive(1,x)/i0; K=np.exp(-(a[:,None]-b[None,:])**2/(2*s))*i0/s
    return K,K*((a[:,None]**2+b[None,:]**2)/s**2-2/s-2*a[:,None]*b[None,:]*r/s**2),K*(b[None,:]*r-a[:,None])/s
def ballg(R,z,ri,mi,s):
    r=np.sqrt(R*R+z*z); f,l=shells(r,ri,mi,s); h=1e-3*math.sqrt(s); d=(shells(r+h,ri,mi,s)[0]-shells(np.abs(r-h),ri,mi,s)[0])/(2*h); r=np.maximum(r,1e-9); return f,l,d*R/r,d*z/r
def phi(comps,law,pts,G,a0,smin,smax,dls=.09,step=.3):
    """extra potential at points (R,z), axisymmetric matter symmetric or not in z. comps: ('disc',r,m,h) | ('ball',r,m) | ('gauss',M,vR,vz)"""
    pts=np.asarray(pts,float); out=np.zeros(len(pts))
    for rs in np.exp(np.arange(math.log(smin),math.log(smax),dls)):
        s=rs*rs; st=step*rs; rho=(np.arange(int((pts[:,0].max()+7*rs)/st)+1)+.5)*st; rho=rho[np.abs(rho[:,None]-pts[None,:,0]).min(1)<7*rs]; lo,hi=pts[:,1].min()-7*rs,pts[:,1].max()+7*rs; z=np.arange(lo,hi,st); z=z[np.abs(z[:,None]-pts[None,:,1]).min(1)<7*rs]
        F=np.zeros((4,len(rho),len(z)))                       # rho_s, Lap, d/dR, d/dz
        for c in comps:
            if c[0]=='disc': K,KL,KD=k2g(rho,c[1],s); m=c[2]/(2*math.pi); v=s+c[3]**2; N,N2=nz(z,v); Sg=K@m; F+=np.array([Sg[:,None]*N,(KL@m)[:,None]*N+Sg[:,None]*N2,(KD@m)[:,None]*N,Sg[:,None]*(-z/v*N)])
            elif c[0]=='gauss': vR,vz=s+c[2],s+c[3]; g=c[1]/(2*math.pi*vR)*np.exp(-rho**2/(2*vR))[:,None]*nz(z,vz)[0]; F+=np.array([g,g*((rho**2/vR-2)/vR)[:,None]+g*(z*z/vz-1)/vz,-g*(rho/vR)[:,None],-g*z/vz])
            else: F+=np.array(ballg(rho[:,None],z[None,:],c[1],c[2],s))
        Fr,Fq,Fp=law.fields(F[0],F[1],F[2]**2+F[3]**2,s,G,a0); a=pts[:,0]; K,KL,_=k2g(a,rho,s); _,_,KD=k2g(rho,a,s); KD=KD.T; dz=z[None,:]-pts[:,1][:,None]; N,N2=nz(dz,s); w=rho*st*st
        out-=(np.einsum('pr,rz,pz->p',K*w,Fr,N)+np.einsum('pr,rz,pz->p',KL*w,Fq,N)+np.einsum('pr,rz,pz->p',K*w,Fq,N2)+np.einsum('pr,rz,pz->p',KD*w,Fp*F[2],N)+np.einsum('pr,rz,pz->p',K*w,Fp*F[3],-dz/s*N))*2*s*dls
    return out
if __name__=="__main__": X={m:solve2(m) for m in (0,1,2,3,4)}; np.savez("laws2.npz",**{str(m):X[m] for m in X})
