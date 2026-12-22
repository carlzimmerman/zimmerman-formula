"""a_layer_two.py : is the second answer of the layered draw real? Same field, one V, both roads, on different settings (grid, shortest free wave, smoothing of W at zero pull, contour nodes);
then the third answer between them (string, then Newton on the slope). Usage: size pull count X seed V  (pack draws of a_compare.py)"""
import sys, time, numpy as np
import a_layer_solve as S, a_layer as AL
from a_compare import pack
from a_zcrit import LO, zof
size,pull,cnt,X,seed,V=[float(q) for q in sys.argv[1:7]]; t0=time.time()
def nodes(NQ):
    th=(-np.pi+(np.arange(NQ)+0.5)*2*np.pi/NQ); th=th[th>0]; AL.ZK=NQ*(0.1309-0.1194*th**2+0.2500j*th); AL.CK=2*(-1j/NQ)*np.exp(AL.ZK)*NQ*(-0.2388*th+0.2500j)
print(f"pack {size:g} pc {pull:g} a0 x{cnt:g}, mean pull {X}, draw {seed:g}, V {V:.2e}/pc^2 (n 8: z {zof(V,'canonical',8)[1]:.1f}; n 10: z {zof(V,'canonical',10)[1]:.1f})",flush=True)
for N,kmin,eps,NQ in ((1200,60,1e-3,16),(2400,60,1e-3,16),(1200,40,1e-4,24)):
    nodes(NQ); S.EPS=eps; s=S.Sol(pack(size,pull,int(cnt),int(seed),N,X),llo=LO["canonical"]); s.setup(kmin); w=np.zeros(len(s.k))
    for v in (1e-5,3e-5,6e-5,V): a=s.solve(w,v); w=a[0]
    w=-s.B.T@(s.uN-s.uN.mean())
    for v in (1e-3,4e-4,2e-4,V): b=s.solve(w,v); w=b[0]
    ua,ub=s.uN+s.B@a[0],s.uN+s.B@b[0]; Xa,Xb=s.C(ua),s.C(ub); i=int(np.argmax(np.abs(Xa-Xb)))
    ext=lambda w: s.C((s.B@(s.ev(w,V,False)[1]-8/V*s.k**2*w)))/4
    print(f" N {N}, waves over {kmin} pc, smoothing {eps:g}, {NQ} nodes: V rising: energy {a[1]*s.dx:.5f}, lowest {a[2]:+.3f} | V falling: energy {b[1]*s.dx:.5f}, lowest {b[2]:+.3f} | X at one place {abs(Xa[i]):.3f} against {abs(Xb[i]):.3f}; law's extra pull there, over 1 kpc, differs by {abs(ext(a[0])[i]-ext(b[0])[i]):.3f} a0; steps left {a[5]:.0e} {b[5]:.0e} [{time.time()-t0:.0f} s]",flush=True)
    if N==1200 and kmin==60:
        M=13; P=np.array([a[0]+(b[0]-a[0])*t for t in np.linspace(0,1,M)]); pre=2*s.k**2/V*4+4.
        for it in range(60):
            for m in range(1,M-1):
                g=s.ev(P[m],V,False)[1]; t=P[m+1]-P[m-1]; t=t/np.linalg.norm(t); st=g/pre; P[m]-=0.7*(st-t*(st@t))
            L=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(P,axis=0),axis=1))]); L/=L[-1]; P=np.array([np.interp(np.linspace(0,1,M),L,P[:,j]) for j in range(P.shape[1])]).T
        Es=np.array([s.ev(p,V,False)[0] for p in P])*s.dx; m=int(Es.argmax()); w=P[m].copy(); D=2*s.k**2/V
        for it in range(40):
            E,g,H,U=s.ev(w,V); r0=np.linalg.norm(g); 
            if r0<1e-10: break
            st=-np.linalg.solve(H+np.diag(D),g)/4; t=1.
            while t>1e-6 and np.linalg.norm(s.ev(w+t*st,V,False)[1])>r0*(1-1e-4*t): t/=2
            if t<=1e-6: break
            w=w+t*st
        E,g,H,U=s.ev(w,V); lam=np.linalg.eigvalsh(H+np.diag(D)); print(f"   between them the energy rises to {Es.max():.5f} (point {m} of {M-1}); third answer: energy {E*s.dx:.5f}, two lowest eigenvalues {lam[0]:+.3f} {lam[1]:+.3f}, slope left {np.linalg.norm(g):.0e} [{time.time()-t0:.0f} s]",flush=True)
