"""a_box3d_u.py : the regime of the galaxies that show two fields: local pull u of 1 to 5 a0, pull over 1 kpc X of 0.1 to 0.5, clumps close together.
Energy per volume that the clumps add, U(u, l(X)) - 2 W_Q(u), from explicit clumps in a periodic 3-D box, against the sum over single clumps used in a_galaxy.py (with its neighbour term). Usage: foot M size rho box N"""
import sys, numpy as np
from a_galaxy import *
foot=sys.argv[1]; M,a,rho,L=map(float,sys.argv[2:6]); N=int(sys.argv[6]); tab=Tab(M,a,foot); Nc=int(round(rho*L**3/M)); n=Nc/L**3
k1=2*np.pi*np.fft.fftfreq(N,L/N); kz=2*np.pi*np.fft.rfftfreq(N,L/N); KX,KY,KZ=np.meshgrid(k1,k1,kz,indexing="ij"); k2=KX**2+KY**2+KZ**2; k2[0,0,0]=1.; c=4*np.pi*G*M*MS/PC**2/A0[foot]/L**3*N**3; rM2=G*M*MS/A0[foot]/PC**2
print(f"[{foot}] {Nc} clumps of {M:.0e} Msun, {a:g} pc, box {L:g} pc, cell {L/N:.2f} pc, density in clumps {n*M:.2f} Msun/pc^3; energy added by the clumps in a0^2, explicit (mean of 3 draws) / formula",flush=True)
Xs=(0.10,0.20,0.25,0.30,0.40,0.50); us=(1.,2.,3.5,5.); R=np.zeros((3,len(us),len(Xs)))
for d in range(3):
    p=np.random.default_rng(200+d).uniform(0,L,(Nc,3)); S=np.zeros(k2.shape,complex)
    for q in p: S+=np.exp(-1j*k1*q[0])[:,None,None]*np.exp(-1j*k1*q[1])[None,:,None]*np.exp(-1j*kz*q[2])[None,None,:]
    S[0,0,0]=0
    for j,X in enumerate(Xs):
        F=-1j*S*np.exp(-0.5*(key(X,LO[foot])[0]+a*a)*k2)/k2*c; g=[np.fft.irfftn(F*K,s=(N,N,N)) for K in (KX,KY,KZ)]
        for i,u in enumerate(us): R[d,i,j]=np.mean(2*W(np.maximum(np.sqrt(g[0]**2+g[1]**2+(u+g[2])**2),1e-12)))-2*W(u)
print("  X            "+"".join(f"{x:>16.2f}" for x in Xs))
for i,u in enumerate(us):
    ue=np.sqrt(u*u+(2.6*n**(2/3)*rM2)**2); f=[n*float(tab.all(np.array([ue]),np.array([x]))[0][0]) for x in Xs]; m=R[:,i].mean(0); print(f"  pull {u:3.1f} a0  "+"".join(f"{p:8.3f}/{q:7.3f}" for p,q in zip(m,f))+f"   | step from X 0.2 to 0.4: {m[4]-m[1]:.3f} / {f[4]-f[1]:.3f}, scatter of the draws {np.std(R[:,i,4]-R[:,i,1]):.3f}",flush=True)
