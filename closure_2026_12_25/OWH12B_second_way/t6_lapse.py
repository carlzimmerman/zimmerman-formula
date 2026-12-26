"""Q5.  (a) second derivative of the action in the lapse once chi, y (form A) or P, y (form B) are solved and put back: exact, plane ripple.
(b) the same at full size in a two-dimensional periodic box with lumps.
(c) form A: do the lapse equations at two places agree with each other in time (their Poisson bracket), when lumpy calm charge moves?"""
from fieldeq import *
from t1_count import kind,angles
import numpy as np
from scipy.optimize import minimize
print("(a) d2S/dN2 after the push is put back (0 = N is a multiplier)")
for form in "AB":
    for a,n in angles.items():
        act,M,_,_=build(Exact,form,F(1,1000),[kind(n)],[dict(rho=F(1,9))],"h"); A=at(Exact,M,0)
        el=[i for i,x in enumerate(act) if x[0] in "YXP"]; i0=act.index("N")
        m=[[A[r][c] for c in el]+[A[r][i0]] for r in el]; top=[A[i0][c] for c in el]+[A[i0][i0]]
        print(f"   form {form} {a:8s}:",(det(Exact,m+[top])/det(Exact,[r[:-1] for r in m])).r)
print("(b) box with lumps: S[N] = -Int N W, N = 1 + e f(x,z); second difference in e over e^2")
n=24; x,z=np.meshgrid(np.arange(n)/n*2*np.pi,np.arange(n)/n*2*np.pi,indexing="ij"); k=np.fft.fftfreq(n,1/n); k[n//2]=0; kx,kz=np.meshgrid(k,k,indexing="ij")
k2=kx**2+kz**2; ik2=np.where(k2>0,1/np.where(k2>0,k2,1),0)
ft,ift=np.fft.fft2,lambda a:np.fft.ifft2(a).real
gx=lambda a:ift(1j*kx*ft(a)); gz=lambda a:ift(1j*kz*ft(a)); il=lambda a:ift(-ik2*ft(a))
eps=.003
def E(D): B=1+eps-D; return (-B+np.sqrt(B*B+4*eps*D))/(2*eps)
def W(D): e=E(D); return np.log(1+e)+1/(1+e)-1+eps*e*e/2          # Int E dD
rho=1+.5*np.cos(x+.3)*np.cos(z)+.4*np.sin(2*z-x)+.3*np.cos(2*x+z); chi=il(-(rho-rho.mean()))*0.5
PA=(0.5+gx(chi),0.3+gz(chi))
def SA(N): return -(N*W(np.hypot(*PA))).mean()
def SB(N):
    def fg(p):
        p=p.reshape(n,n); px,pz=PA[0]-gz(p),PA[1]+gx(p); D=np.hypot(px,pz); q=N*E(D)/D
        return (N*W(D)).mean()*1e3,((gz(q*px)-gx(q*pz))/n**2*1e3).ravel()
    r=minimize(fg,np.zeros(n*n),jac=True,method="L-BFGS-B",options=dict(maxiter=4000,ftol=1e-16,gtol=1e-12,maxcor=40)); return -r.fun/1e3
fN=np.cos(x-z)+.5*np.sin(z)
for e in (.2,.1): print(f"   e={e}: form A {(SA(1+e*fN)-2*SA(1+0*fN)+SA(1-e*fN))/e**2:+.2e}    form B {(SB(1+e*fN)-2*SB(1+0*fN)+SB(1-e*fN))/e**2:+.6f}")
f1=np.cos(z)                                          # everything depends on z alone, flux along z
rho1=1+.5*np.cos(z)+.4*np.sin(2*z); c1=il(-(rho1-1))*.5; PA=(0*x,0.6+gz(c1)); print(f"   all along one line: form A {(SA(1+.1*f1)-2*SA(1+0*f1)+SA(1-.1*f1))/.01:+.1e}  form B {(SB(1+.1*f1)-2*SB(1+0*f1)+SB(1-.1*f1))/.01:+.1e}")
print("(c) bracket of the lapse equations of form A, between slow waves up to |k|<=3; flow of calm charge given")
modes=[(a,b) for a in range(-3,4) for b in range(-3,4) if (a>0 or (a==0 and b>0))]
def basis(): 
    out=[np.ones((n,n))]
    for a,b in modes: out+=[np.cos(a*x+b*z)*2**.5,np.sin(a*x+b*z)*2**.5]
    return out
def bracket(rho,v,bg,label,line=False):
    c=il(-(rho-rho.mean()))*.5; P=(bg[0]+gx(c),bg[1]+gz(c)); D=np.hypot(*P); s=E(D)/D; w=(s*P[0],s*P[1])
    J=(rho*v[0],rho*v[1])
    def gY(N):                                   # gradient part of N W' n, its mean kept (space without a box)
        y=il(gx(N*w[0])+gz(N*w[1])); return gx(y)+(N*w[0]).mean(),gz(y)+(N*w[1]).mean()
    B=[N for N in basis() if not line or np.abs(gx(N)).max()<1e-9]; g=[gY(N) for N in B]; dB=[(gx(N),gz(N)) for N in B]; m=len(B)
    T=np.array([[ (B[j]*(J[0]*g[i][0]+J[1]*g[i][1])).mean() for j in range(m)] for i in range(m)]); Om=T-T.T
    # the clock's own expansion must answer: V = grad th with bracket(1,M)=0 for every M
    y=gY(np.ones((n,n))); u=il(gx(J[0])+gz(J[1])); pw=J[0]*y[0]+J[1]*y[1]-(w[0]*(gx(u)+J[0].mean())+w[1]*(gz(u)+J[1].mean()))
    th=il(pw); V=(gx(th),gz(th))
    U=np.array([[ (B[i]*(V[0]*dB[j][0]+V[1]*dB[j][1])).mean() for j in range(m)] for i in range(m)]); OV=U-U.T
    sv=np.linalg.svd(Om+OV,compute_uv=False); sw=np.linalg.svd(Om,compute_uv=False)
    print(f"   {label}: {m} waves; |bracket(1,M)| after the clock answers {np.abs((Om+OV)[0]).max():.1e}; singular values largest {sv[0]:.2e} median {np.median(sv):.2e} smallest three {sv[-3:]}; not zero (>1e-10): {(sv>1e-10).sum()}; clock's own expansion needed (rms) {np.sqrt((V[0]**2+V[1]**2).mean()):.2e}")
v=(.3*np.sin(z)+.2*np.cos(x+z),.25*np.cos(x)-.2*np.sin(2*x+z))
bracket(rho,v,(.5,.3),"lumps, moving         ")
bracket(rho,(0*x,0*x),(.5,.3),"lumps, at rest        ")
bracket(rho1,(0*x,.3*np.sin(z)),(0,.6),"all along one line, waves along it",True)
bracket(1+0*x,(.3+0*x,.2+0*x),(.5,.3),"uniform, moving       ")
