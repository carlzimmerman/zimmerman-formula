"""a_two.py : are there really two static fields? For one galaxy: follow the answer up and down in redshift on three grids; print both answers, energies, residuals, lowest eigenvalue;
where they differ, find the third (unstable) one between them by a nudged string of fields, then Newton on the gradient. Usage: foot Mb h f n Mclump size z1 z2"""
import sys, numpy as np
from a_galaxy import *
foot=sys.argv[1]; Mb,h,f=map(float,sys.argv[2:5]); n=int(sys.argv[5]); Mc,ac=map(float,sys.argv[6:8]); z1,z2=map(float,sys.argv[8:10]); tab=Tab(Mc,ac,foot)
print(f"[{foot}] {Mb:.0e} Msun, scale {h:g} pc (half the mass inside {2.67*h/1000:.1f} kpc), share in clumps {f}, clumps {Mc:.0e} Msun {ac:g} pc, n {n}",flush=True)
def G_(z,N): return Gal(Mb,h,f,tab,foot,n,z,N=N,Rmax=max(10*h,8000.))
def resid(g,u):
    E,gr,Hs,X=g.parts(u); return np.max(np.abs(gr/g.Vf))/8.          # gradient per volume, in units of a0 (the law's own force is of order W' ~ 1)
def extra(g,u):
    """the law's extra pull on ordinary matter, eta' in a0 = (law part of the gradient)/4"""
    g.parts(u); X,sX,e,eu,eX,euu,eXX,euX,y=g.keep; return ((2*Wp(y)+g.n*eu)*np.sign(u)+(g.K.T@(g.Vf*g.n*eX*sX))/g.Vf)/4
for N in ((160,240,320) if len(sys.argv)<11 else (160,240)):
    zs=np.round(np.arange(z1,z2+1e-9,0.05),2); A={}; B={}
    for road,S in ((zs,A),(zs[::-1],B)):
        u=None
        for z in road:
            g=G_(z,N); u,E,w,X,q,i,dc=g.solve(g.uN.copy() if u is None else u); S[z]=(u.copy(),E,w,X.max(),dc,resid(g,u))
    d=[(z,np.max(np.abs(A[z][0]-B[z][0]))/np.max(np.abs(A[z][0]))) for z in zs]; two=[z for z,q in d if q>1e-2]
    print(f" grid {N}: two answers at z {two[0] if two else '-'} to {two[-1] if two else '-'}",flush=True)
    if two:
        z=two[len(two)//2]; g=G_(z,N); a,b=A[z],B[z]
        for nm,s in (("coming from late times ",a),("coming from early times",b)): print(f"   z {z}: {nm}: energy {s[1]:.6e}, largest pull {s[0].max():.3f} a0, at the scale radius {np.interp(h,g.f,s[0]):.3f}, largest X {s[3]:.3f}, extra pull at one and two scale radii {np.interp(h,g.f,extra(g,s[0])):.2f}, {np.interp(2*h,g.f,extra(g,s[0])):.2f} a0 beside Newton of the ordinary matter {np.interp(h,g.f,g.uN):.2f}, {np.interp(2*h,g.f,g.uN):.2f}, lowest (lambda+2k^2/V) {s[2]:+.3f}, step left {s[4]:.0e}, residual {s[5]:.0e}")
        # third answer: string between the two minima
        M=21; P=np.array([a[0]+(b[0]-a[0])*t for t in np.linspace(0,1,M)]); D=np.sqrt(g.Vf)
        for it in range(400):
            for m in range(1,M-1):
                E,gr,Hs,X=g.parts(P[m]); t=(P[m+1]-P[m-1])*D; t/=np.linalg.norm(t); gg=gr/D; gg-=t*(gg@t); Hd=np.diag(Hs)/D**2; P[m]-=0.3*(gg/(np.abs(Hd)+1.))/D
            L=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(P,axis=0)*D,axis=1))]); L/=L[-1]; P=np.array([np.interp(np.linspace(0,1,M),L,P[:,j]) for j in range(P.shape[1])]).T
        Es=np.array([g.parts(p)[0] for p in P]); m=int(Es.argmax()); u=P[m].copy(); print(f"   along the road between them the energy rises to {Es.max():.6e} (point {m} of {M-1}), above the higher end by {Es.max()-max(a[1],b[1]):.3e}")
        for it in range(60):
            E,gr,Hs,X=g.parts(u); st=np.linalg.solve(Hs+0*np.eye(len(u)),-gr); r0=np.linalg.norm(gr/D); t=1.
            while t>1e-6 and np.linalg.norm(g.parts(u+t*st)[1]/D)>r0*(1-1e-4*t): t/=2
            if t<=1e-6: break
            u=u+t*st
            if np.linalg.norm(g.parts(u)[1]/D)<1e-9*np.linalg.norm(g.s*D): break
        E,gr,Hs,X=g.parts(u); Hh=Hs/D[:,None]/D[None]/4; w=np.linalg.eigvalsh(0.5*(Hh+Hh.T)); print(f"   third answer: energy {E:.6e}, largest pull {u.max():.3f}, largest X {X.max():.3f}, two lowest eigenvalues {w[0]:+.3f} {w[1]:+.3f}, residual {resid(g,u):.0e}",flush=True)
