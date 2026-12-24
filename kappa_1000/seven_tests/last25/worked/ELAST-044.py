"""ELAST-044: Lindemann share of a bcc crystal with 1/r repulsion, self-consistent phonons; then the shaking of space."""
import numpy as np, itertools
np.seterr(all="ignore")
END="Adopts nothing. kappa = 1/2 FITTED; not theory closed."
# lengths in Wigner-Seitz radius a; cubic cell A0 with 2 sites
A0=(8*np.pi/3)**(1/3); dnn=A0*np.sqrt(3)/2; b=2*np.pi/A0
def Gs(n):
    r=range(-n,n+1); return b*np.array([g for g in itertools.product(r,r,r) if sum(g)%2==0],float)
def moment(sig2,nq=8):
    n=int(np.ceil(5/np.sqrt(sig2)/b))+1; G=Gs(n)
    G0=G[np.any(G!=0,1)]; g2=(G0**2).sum(1)
    self_=np.einsum('i,ij,ik',np.exp(-g2*sig2)/g2,G0,G0)
    x=(np.arange(nq)+.5)/nq
    B=b*np.array([[0,1,1],[1,0,1],[1,1,0]],float); tot=0; c=0; mn=9
    for p in itertools.product(x,x,x):
        if p[0]>p[1] or p[1]>p[2]: continue
        w=len(set(itertools.permutations(p)))
        K=np.array(p)@B+G; k2=(K**2).sum(1)
        e=np.linalg.eigvalsh(np.einsum('i,ij,ik',np.exp(-k2*sig2)/k2,K,K)-self_)  # omega^2/omega_p^2
        mn=min(mn,e[0]); tot+=w*(1/e).sum()/3; c+=w
    return tot/c,mn
# zero-width limit: small sig2
m8,_=moment(.004,8); m12,_=moment(.004,12); m16,_=moment(.004,16)
ext=lambda a,b_,n1,n2:(b_*n2-a*n1)/(n2-n1)
u2=ext(m12,m16,12,16)
print(f"<omega_p^2/omega^2>: mesh 8 {m8:.3f}, 12 {m12:.3f}, 16 {m16:.3f}, extrapolated {u2:.2f}  (literature 12.97, from memory)")
def share(G): return np.sqrt(u2/G)/dnn
print(f"harmonic share at the measured melting point Gamma=175 (from memory): {share(175):.3f} of the nearest spacing")
print("self-consistent phonons: Gamma needed to hold a given share (mesh 8)")
best=(1e9,0)
for d in (.05,.1,.15,.2,.25,.28,.3,.32,.34,.36,.4,.42,.44,.46,.5):
    s2=(d*dnn)**2/3; m,mn=moment(s2)
    if mn<=0: print(f"  share {d:.2f}: unstable"); continue
    g=m/(3*s2); best=min(best,(g,d)); print(f"  share {d:.2f}: Gamma {g:8.1f}")
print(f"  (mesh 8 gives Gamma about {100*(1-m8/u2):.0f} per cent too low)")
print(f"  the crystal is lost in this equation only at share about {best[1]:.2f}, Gamma about {best[0]:.0f}")
c,Gn,hb=2.998e8,6.674e-11,1.0546e-34
a0=9.36e-11; rho=(a0/(.5*c))**2/Gn; H=np.sqrt(8*np.pi*Gn*rho/3)
print(f"H_L {H:.3e} 1/s; rho_DE {rho:.3e} kg/m3 (kappa=1/2 only used for sizes)")
print(f"energy of horizon-long waves of space, hbar H^4/c^3, over rho_DE c^2: {hb*H**4/c**3/(rho*c*c):.1e}")
print(f"strain of such waves, H l_P/c: {H*np.sqrt(hb*Gn/c**3)/c:.1e}")
print("granting waves that carry rho_DE c^2: a0 = (sqrt(3)/share) H_L^2 d;  d = spacing")
for d in (.05,.155,best[1]):
    q=np.sqrt(3)/d; print(f"  share {d:.3f}: d=c/H_L gives kappa {np.sqrt(8*np.pi/3)*q:.1f}/{np.sqrt(8*np.pi/3)*q/1.21:.1f};  kappa=1/2 asks d = {0.5/(np.sqrt(8*np.pi/3)*q):.4f} c/H_L")
print("by hand, rho_DE c^2 = U/share^2, kappa = sqrt(4 pi) share:")
for d in (.05,.1,.155,.2,best[1]): print(f"  share {d:.3f}: kappa {np.sqrt(4*np.pi)*d:.3f}/{np.sqrt(4*np.pi)*d/1.21:.3f}")
print(END)
