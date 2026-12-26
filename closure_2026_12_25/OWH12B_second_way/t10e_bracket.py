"""R4: the lumpy moving box of t6, form A, with the helper.  Conditions: energy condition H[N] (one per place, multiplier the lapse N)
and C[l] = Int 2 l h_ij pi^ij (multiplier l = div L, mean zero).  All brackets, on a flat box, waves up to |k| <= 3:
  metric part: Int (dH[N]/dh_ij dH[M]/dpi^ij - N<->M), matter part: Sum (d_x H[N] d_p H[M] - N<->M), push part through y_N (lap y_N = div(N W' n)).
The flow's momentum is balanced by a shear of the slices (K_ij, trace-free) and an even counter-flow of ordinary dust, so the momentum condition holds."""
import numpy as np
n=24; x,z=np.meshgrid(np.arange(n)/n*2*np.pi,np.arange(n)/n*2*np.pi,indexing="ij"); k=np.fft.fftfreq(n,1/n); k[n//2]=0; kx,kz=np.meshgrid(k,k,indexing="ij")
k2=kx**2+kz**2; ik2=np.where(k2>0,1/np.where(k2>0,k2,1),0); ft=np.fft.fft2; ift=lambda a:np.fft.ifft2(a).real
O=0*x; g=lambda a:np.array([ift(1j*kx*ft(a)),O,ift(1j*kz*ft(a))]); il=lambda a:ift(-ik2*ft(a)); av=lambda a:a.mean(); dv=lambda v:ift(1j*kx*ft(v[0])+1j*kz*ft(v[2]))
eps=.003; I=np.eye(3)[:,:,None,None]; kap=4.
def E_(D): B=1+eps-D; return (-B+np.sqrt(B*B+4*eps*D))/(2*eps)
def w_(D): e=E_(D); return np.log(1+e)+1/(1+e)-1+eps*e*e/2
modes=[(a,b) for a in range(-3,4) for b in range(-3,4) if (a>0 or (a==0 and b>0))]
Bas=[O+1]+[f(a*x+b*z)*2**.5 for a,b in modes for f in (np.cos,np.sin)]; kn=np.array([1.]+[np.hypot(a,b) for a,b in modes for _ in (0,1)])
shape=1+.5*np.cos(x+.3)*np.cos(z)+.4*np.sin(2*z-x)+.3*np.cos(2*x+z); flow=np.array([.3*np.sin(z)+.2*np.cos(x+z),O,.25*np.cos(x)-.2*np.sin(2*x+z)])
def box(R,a,V,bg,label,push=1.,K0=0.,energy=True,rho_o=1.):
    rho=R*shape; v=V*flow; u=v/np.sqrt(1-(v**2).sum(0)); En=np.sqrt(1+(u**2).sum(0)); J=rho*u; Jm=J.mean((1,2)); uo=-Jm/(rho_o*R); Eo=np.sqrt(1+uo@uo); vo=uo/Eo
    Jk=[ft(J[i]-Jm[i]) for i in range(3)]; kk=[kx,0*kx,kz]; kV=1.5*sum(kk[i]*Jk[i] for i in range(3))*ik2; Vf=[(2*Jk[i]-kk[i]*kV/3)*ik2 for i in range(3)]
    K=np.array([[ift(1j*kk[i]*Vf[j]+1j*kk[j]*Vf[i])-(2/3 if i==j else 0)*ift(1j*kV) for j in range(3)] for i in range(3)])+K0/3*I
    trK=np.einsum("iiab->ab",K); pi=(K-I*trK)/kap; tp=np.einsum("iiab->ab",pi); pp=np.einsum("ijab,ijab->ab",pi,pi); pik=np.einsum("ikab,kjab->ijab",pi,pi)
    chi=il(-(rho-av(rho))); P=g(chi)+a*np.array(bg)[:,None,None]; Pm=np.sqrt((P**2).sum(0))+1e-300; D=Pm/a; W=push*a*a*w_(D); W1=push*a*E_(D); nh=P/Pm; nu=av(rho)
    Rk=(rho*En+rho_o*R*Eo+kap*(pp-tp**2/2)+W) if energy else O          # R3/kappa when the energy condition is met
    def Y(N): q=N*W1*nh; y=il(dv(q)); return y,g(y)+q.mean((1,2))[:,None,None]
    def AW(N,y,gy): return -(I*(.5*(P*gy).sum(0)+.5*nu*y)-.5*(np.einsum("iab,jab->ijab",P,gy)+np.einsum("jab,iab->ijab",P,gy)))+N*(.5*I*W-W1*np.einsum("iab,jab->ijab",P,nh)/2)
    A,B,fx,Ys=[],[],[],[]
    for N in Bas:
        y,gy=Y(N); dN=g(N); dd=np.array([g(dN[i]) for i in range(3)]); lap=dd[0,0]+dd[2,2]
        A.append((-dd+I*lap)/kap+kap*N*(2*pik-tp*pi-.5*I*(pp-tp**2/2))-N*(rho*np.einsum("iab,jab->ijab",u,u)/(2*En)+(rho_o*R*np.outer(uo,uo)/(2*Eo))[:,:,None,None])-I*N*Rk/6+AW(N,y,gy))
        B.append(2*N*K); fx.append((dN,gy)); Ys.append(y)
    m=len(Bas); Om=np.zeros((m,m)); X=np.zeros((m,m-1))
    for i in range(m):
        for j in range(m):
            Om[i,j]=av((A[i]*B[j]-B[i]*A[j]).sum((0,1)))+av(rho*((En*fx[i][0]+fx[i][1])*v).sum(0)*Bas[j]-rho*((En*fx[j][0]+fx[j][1])*v).sum(0)*Bas[i])+rho_o*R*Eo*av((fx[i][0]*vo[:,None,None]).sum(0)*Bas[j]-(fx[j][0]*vo[:,None,None]).sum(0)*Bas[i])
        for j in range(1,m): X[i,j-1]=av(2*Bas[j]*(np.einsum("iiab->ab",A[i])-np.einsum("ijab,ijab->ab",B[i],pi)))
    S=np.block([[Om,X],[-X.T,np.zeros((m-1,m-1))]]); d=np.append(1/kn,1/kn[1:]); Sn=d[:,None]*S*d
    s1=np.linalg.svd(S,compute_uv=False); U,s2,Vt=np.linalg.svd(Sn); nul=Vt[-1]*d; Nz=sum(c*b for c,b in zip(nul[:m],Bas)); q=av(Nz); Nz=Nz/q; lz=sum(c*b for c,b in zip(nul[m:],Bas[1:]))/q
    so=np.linalg.svd(Om,compute_uv=False)
    print(f"{label}\n   lapse bracket alone: largest {so[0]:.2e}, waves above 1e-9 of the largest: {(so>1e-9*so[0]).sum() if so[0]>0 else 0} of {m}")
    print(f"   whole set, {len(s1)} conditions: zero directions {(s2<1e-12).sum()}; next smallest / largest: plain {s1[-2]/s1[0]:.3f}, each wave measured in its own k {s2[-2]/s2[0]:.3f} (smallest {s2[-2]:.3f}, largest {s2[0]:.3f}; value 1 = pure gravity on empty space)")
    print(f"   the zero direction: lapse between {Nz.min():.6f} and {Nz.max():.6f} of its mean, helper div L rms {np.sqrt(av(lz**2)):.2e}; energy part alone: smallest of X (own k) {np.linalg.svd(X/kn[:,None]/kn[1:],compute_uv=False)[-1]:.3f}",flush=True)
    return dict(W=W,W1=W1,P=P,chi=chi,rho=rho,nu=nu,AW=AW,Y=Y,a=a)
if __name__=="__main__":
    box(1,2,1,(.5,0,.3),"check: no push (W=0): the lapse bracket must vanish",push=0.)
    r=box(1,2,1,(.5,0,.3),"t6 box (order-one numbers, flux .5,.3)")
    # check of the push's own answer to a change of size of space, by moving the metric: h -> (1+2 e f) h
    N=1+.3*np.cos(x-z); f_=np.sin(x+2*z)+.4*np.cos(z); y,gy=r["Y"](N); a=r["a"]
    def WN(e): c1=il(-dv(f_*r["P"])+r["nu"]*3*(f_-av(f_))); P=r["P"]+e*g(c1); return av(N*(1+3*e*f_)*a*a*w_((1-e*f_)*np.sqrt((P**2).sum(0))/a))
    print(f"   check of dW/dh: moved {(WN(1e-4)-WN(-1e-4))/2e-4:.8f}   formula {av(2*f_*np.einsum('iiab->ab',r['AW'](N,y,gy))):.8f}")
    box(1,2,1,(.5,0,.3),"t6 box, energy condition not met (flat space by hand)",energy=False)
    box(1,2,1,(0,0,0),"same lumps, no even flux (closed box)")
    box(1,2,1,(.5,0,.3),"t6 box in an expanding universe, k = 1",K0=1.)
    box(1,2,1,(.5,0,.3),"t6 box, push 5 times too strong",push=5.)
    box(6.1e-9,5.1e-8,3.3e-3,(.5,0,.3),"check: sizes of patch i, no push",push=0.)
    box(6.1e-9,5.1e-8,3.3e-3,(.5,0,.3),"sizes of patch i (10 kpc, flow about 300 km/s)")
    box(2e-11,5.1e-8,3.3e-3,(.5,0,.3),"sizes of patch iii (10 kpc, thin)")
    box(6.1e-9,5.1e-8,0,(.5,0,.3),"sizes of patch i, at rest")
