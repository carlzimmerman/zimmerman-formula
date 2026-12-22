"""a_layer_solve.py : the field that is really there. For a layered draw the ordinary matter is held (its Newton pull uN = the drawn pull) and the pull u = phi' is SOLVED at every V:
F = Int [ (4/V)(u' - uN')^2 + 2 W_Q(|filtered u|) ] dx, full filter, key live, mean pull held. V is followed up, then down. At every step: lowest eigenvalue of
(lambda + 2 k^2/V) at the solved field, and beside it at the held field uN. Two roads that differ = two answers. Own code (a_layer.py), waves longer than kmin pc free, shorter ones stay Newtonian.
kind wave: the same sheets on one smooth wave of the box, 6 kpc long, of strength X, no mean pull. Usage: kind(pack|mix|wave) size pull count X seed Vlow Vhigh steps shortest_wave N"""
import sys, time, numpy as np
import a_layer as AL
from a_layer import *
from a_compare import pack, mix, KAU
from a_zcrit import zof, LO
NQ=16; th=(-np.pi+(np.arange(NQ)+0.5)*2*np.pi/NQ); th=th[th>0]; AL.ZK=NQ*(0.1309-0.1194*th**2+0.2500j*th); AL.CK=2*(-1j/NQ)*np.exp(AL.ZK)*NQ*(-0.2388*th+0.2500j); AL.NQ=NQ
EPS=1e-3
class Sol(Layer):
    def setup(s,kmin):
        N=s.N; x=(np.arange(N)+0.5)*s.dx; m=np.arange(1,N//2); k=2*np.pi*m/s.L; k=k[k<2*np.pi/kmin]; s.B=np.concatenate([np.cos(np.outer(x,k)),np.sin(np.outer(x,k))],1)*np.sqrt(2/N); s.k=np.concatenate([k,k]); s.uN=s.u.copy()
    def ev(s,w,V,hess=True):
        """energy per cell, slope, curvature/4 in the waves; W smoothed below EPS a0; pointwise, so all three belong together"""
        s.u=s.uN+s.B@w; U=s.C(s.u); ex=s.b2*np.exp(-(U/s.Xc)**2); l2=s.a+ex; F1=-2*U/s.Xc**2*ex; F2=ex*(4*U**2/s.Xc**4-2/s.Xc**2); LU=s.lus(l2); q=[M.solve(s.u.astype(complex)) for M in LU]; v=sum(c*a for c,a in zip(AL.CK,q)).real
        r=np.sqrt(v*v+EPS**2); p=Wp(r)*v/r; m=Wpp(r)*v*v/r**2+Wp(r)*EPS**2/r**3; E=np.sum(4/V*s.k**2*w*w)+2*np.sum(W(r))
        t=[M.solve(p.astype(complex),'T') for M in LU]; h=[s.D2@a for a in t]; g=2*(sum(c*a for c,a in zip(AL.CK,t)).real+s.C(F1*sum(c*a*b for c,a,b in zip(AL.CK,h,q)).real)); gr=8/V*s.k**2*w+s.B.T@g
        if not hess: return E,gr,None,U
        Cb=np.fft.irfft(np.fft.rfft(s.B,axis=0)*s.Ck[:,None],n=s.N,axis=0); dl=F1[:,None]*Cb; d2=sum(c*a*b for c,a,b in zip(AL.CK,h,q)).real*F2; z=[M.solve(np.asfortranarray(s.B+s.D2@(dl*a[:,None]))) for M,a in zip(LU,q)]; y=m[:,None]*sum(c*a for c,a in zip(AL.CK,z)).real
        o1=np.zeros_like(y,dtype=complex); o2=np.zeros_like(o1)
        for c,M,a,b,xx in zip(AL.CK,LU,q,h,z):
            tt=M.solve(np.asfortranarray(y+b[:,None]*dl),'T'); o1+=c*tt; o2+=c*(a[:,None]*(s.D2@tt)+b[:,None]*xx)
        o=o2.real*F1[:,None]+d2[:,None]*Cb; o=np.fft.irfft(np.fft.rfft(o,axis=0)*s.Ck[:,None],n=s.N,axis=0); H=0.5*s.B.T@(o1.real+o); return E,gr,0.5*(H+H.T),U
    def solve(s,w,V,it=40):
        E,g,H,U=s.ev(w,V); D=2*s.k**2/V
        for i in range(it):
            A=H+np.diag(D); lam,Q=np.linalg.eigh(A); st=-(Q@((Q.T@g)/np.maximum(np.abs(lam),1e-3)))/4; t=1.; dec=-(g@st)
            if dec<1e-13*abs(E): break
            while t>1e-9:
                En,gn,_,_=s.ev(w+t*st,V,False)
                if En<=E+1e-4*t*(g@st)+1e-15*abs(E): break
                t/=2
            if t<=1e-9: break
            w=w+t*st; E,g,H,U=s.ev(w,V)
        lam=np.linalg.eigvalsh(H+np.diag(D)); return w,E,float(lam[0]),float(np.abs(U).max()),float(np.sqrt(np.mean((s.uN-s.uN.mean()+s.B@w)**2)/np.mean((s.uN-s.uN.mean())**2))),dec/abs(E),i,H
if __name__=="__main__":
    t0=time.time(); kind=sys.argv[1]; size,pull,cnt,X,seed,V1,V2=[float(q) for q in sys.argv[2:9]]; ns,kmin,N=int(sys.argv[9]),float(sys.argv[10]),int(sys.argv[11])
    u=pack(size,pull,int(cnt),int(seed),N,X) if kind=="pack" else (pack(size,pull,int(cnt),int(seed),N,0.)+X*np.cos(2*np.pi*np.arange(N)/N) if kind=="wave" else mix(int(cnt),pull,int(seed),N,X)); s=Sol(u,llo=LO["canonical"]); s.setup(kmin); w0=np.zeros(len(s.k)); H0=s.ev(w0,1.)[2]
    rng=np.random.default_rng(0); d=rng.normal(size=len(w0))*1e-2; e=1e-4; a=s.ev(e*d,1e-5)
    print(f"{kind} {size:g} pc {pull:g} a0 x{cnt:g}, mean pull {X}, draw {seed:g}; N {N}, {len(w0)} free waves. Check: slope by differences {(s.ev(e*d,1e-5,False)[0]-s.ev(-e*d,1e-5,False)[0])/(2*e):.6e}, own {s.ev(w0,1e-5,False)[1]@d:.6e}; curvature {(s.ev(e*d,1e-5,False)[1]-s.ev(-e*d,1e-5,False)[1])@d/(8*e):.6e}, own {d@(H0+np.diag(2*s.k**2/1e-5))@d:.6e}",flush=True)
    Vs=np.geomspace(V1,V2,ns); up=[]; w=w0
    for V in Vs: o=s.solve(w,V); w=o[0]; up.append(o)
    dn=[None]*ns; w=-s.B.T@(s.uN-s.uN.mean())
    for j in range(ns-1,-1,-1): o=s.solve(w,Vs[j]); w=o[0]; dn[j]=o
    held=[float(np.linalg.eigvalsh(H0+np.diag(2*s.k**2/V))[0]) for V in Vs]; df=[np.linalg.norm(a[0]-b[0])/max(np.linalg.norm(s.B.T@(s.uN-s.uN.mean())),1e-9) for a,b in zip(up,dn)]
    for V,a,b,hh,q in zip(Vs,up,dn,held,df): print(f"  V {V:8.2e}/pc^2  z(n 8) {zof(V,'canonical',8)[1]:5.2f} z(n 10) {zof(V,'canonical',10)[1]:5.2f}: held field {hh:+8.3f} | solved, V rising {a[2]:+7.3f} (largest X {a[3]:.2f}, {100*a[4]:3.0f} per cent of the pull left) | V falling {b[2]:+7.3f} | roads differ {q:.0e}, steps left {a[5]:.0e} {b[5]:.0e}"+("   TWO ANSWERS" if q>1e-3 and max(a[5],b[5])<1e-9 else ""),flush=True)
    print(f"  lowest on the solved field: {min(a[2] for a in up):+.3f} rising, {min(b[2] for b in dn):+.3f} falling; steps with two answers {sum(q>1e-3 and max(a[5],b[5])<1e-9 for q,a,b in zip(df,up,dn))} of {ns} [{time.time()-t0:.0f} s]")
