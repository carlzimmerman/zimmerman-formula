"""a_box3d.py : is the averaged clump energy right when clumps are close together? Explicit clumps at random places in a periodic 3-D box (FFT), uniform mean pull X, key live:
U(X) = < 2 W_Q(|X z + g|) >, g = clumps' own pull through the filter l(X). lambda along the pull = U''/4 (long waves). Beside it a_homog.py's formula (sum over single clumps). Usage: foot M size rho box N"""
import sys, numpy as np
import a_homog as Hm
from a_homog import *
foot=sys.argv[1]; M,a,rho,L=map(float,sys.argv[2:6]); N=int(sys.argv[6]); nd=int(sys.argv[7]) if len(sys.argv)>7 else 2
Nc=max(int(round(rho*L**3/M)),1); rho=Nc*M/L**3; k1=2*np.pi*np.fft.fftfreq(N,L/N); kz=2*np.pi*np.fft.rfftfreq(N,L/N); KX,KY,KZ=np.meshgrid(k1,k1,kz,indexing="ij"); k2=KX**2+KY**2+KZ**2; k2[0,0,0]=1.; lo=LO[foot]
Xs=np.arange(0.10,0.421,0.02); med=Med(M,a,foot); Lh=[float(med.lam(x,rho)[0]) for x in Xs]; print(f"[{foot}] {Nc} clumps of {M:.0e} Msun, {a:g} pc, in a box of {L:g} pc (cell {L/N:.2f} pc): mean density in clumps {rho:.3f} Msun/pc^3",flush=True)
print("   X                 "+" ".join(f"{x:6.2f}" for x in Xs)); print("   sum over singles  "+" ".join(f"{q:+6.2f}" for q in Lh),flush=True)
c=4*np.pi*G*M*MS/PC**2/A0[foot]/L**3*N**3                                   # pull in a0
for d in range(nd):
    rng=np.random.default_rng(100+d); p=rng.uniform(0,L,(Nc,3)); S=np.zeros(k2.shape,complex)
    for q in p: S+=np.exp(-1j*k1*q[0])[:,None,None]*np.exp(-1j*k1*q[1])[None,:,None]*np.exp(-1j*kz*q[2])[None,None,:]
    S[0,0,0]=0; Xf=np.concatenate([[Xs[0]-0.02],Xs,[Xs[-1]+0.02]]); h=0.004; out=[]
    def U(X):
        l2=key(X,lo)[0]+a*a; F=-1j*S*np.exp(-0.5*l2*k2)/k2*c; gx,gy,gz=(np.fft.irfftn(F*K,s=(N,N,N)) for K in (KX,KY,KZ)); T=np.sqrt(gx**2+gy**2+(X+gz)**2); return float(np.mean(2*W(np.maximum(T,1e-12)))),float(np.sqrt(np.mean(gx**2+gy**2+gz**2)))
    for x in Xs[::2]:
        u=[U(x+i*h*2) for i in (-1,0,1)]; out.append((u[0][0]-2*u[1][0]+u[2][0])/(2*h)**2/4)
    print(f"   explicit, draw {d+1}  "+" ".join(f"{q:+6.2f}       " for q in out)+f"  (rms clump pull {u[1][1]:.2f} a0)",flush=True)
