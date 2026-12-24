import os; os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
pi=np.pi; K=lambda s:np.sqrt(4*pi/s)
M=2**18; th=2*pi*np.arange(M)/M
def V(t,z): return -np.sqrt(1-4*z/(1+z)**2*np.sin(t/2)**2)   # chiral axion shape, units m^2 f^2
def tot(f,N,alt=False):
    t=th[:2048]/1.0*(M/2048)                                   # 2048 angles over the full circle
    return sum(((-1)**k if alt else 1)*f(t+2*pi*k/N) for k in range(N))
z=0.48
f=lambda t:V(t,z)
v=f(th); c=np.fft.rfft(v)/M; c[1:]*=2; c=c.real
S=np.max(np.abs(np.gradient(v,th[1])[1:-1]))
print("chiral shape, z=0.48; mean of one copy c0 = %.5f; largest slope of one copy S = %.5f"%(c[0],S))
print("A) plain sum over N copies: spread about the mean, by direct sum and by the harmonics; ratio r = height/S; kappa if s = r")
for N in (2,3,4,6,8,10):
    w=tot(f,N); mean=w.mean(); up=w.max()-mean
    t=th[:2048]*(M/2048)
    har=sum(N*c[m*N]*np.cos(m*N*t) for m in range(1,60)); up2=har.max()
    print("  N=%2d mean/N=%.5f height=%.4e (harmonics %.4e) lowest=%.4e r=%.3e kappa=%.3g / %.3g"%(N,mean/N,up,up2,w.min()-mean,up/S,K(up/S),K(up/S)/1.21))
print("B) copies with alternating sign (N even): mean goes, leading harmonic is N/2, not N")
for N in (2,4,6,8,10,12):
    w=tot(f,N,True); t=th[:2048]*(M/2048)
    har=sum(N*c[n]*np.cos(n*t) for n in range(N//2,3000,N))
    print("  N=%2d mean=%.1e height=%.4e (harmonics %.4e) r=%.3e kappa=%.3g / %.3g"%(N,w.mean(),w.max(),har.max(),w.max()/S,K(w.max()/S),K(w.max()/S)/1.21))
print("C) a pure cosine: plain N=5 sum, largest size %.1e; alternating N=2 gives height %.3f, N=4 %.1e"%(np.abs(tot(np.cos,5)).max(),tot(np.cos,2,True).max(),np.abs(tot(np.cos,4,True)).max()))
print("D) ceilings for ANY shape of largest slope S: plain r <= pi/2, alternating r <= pi; reached by a triangle wave")
def tri(p): return lambda t: 2/pi*np.arcsin(np.sin(2*pi*t/p))*p/4
for N in (4,8):
    a=tot(tri(2*pi/N),N).max(); b=tot(tri(4*pi/N),N,True).max()
    print("  N=%d triangle: plain %.4f alternating %.4f ; pi/2=%.4f pi=%.4f"%(N,a,b,pi/2,pi))
rng=np.random.default_rng(1); worst=[0,0]
for _ in range(300):
    N=int(rng.choice([2,4,6])); q=rng.normal(size=12)/np.arange(1,13); ph=rng.uniform(0,2*pi,12)
    g=lambda t:sum(q[j]*np.cos((j+1)*t+ph[j]) for j in range(12))
    t=th[:2048]*(M/2048); s=np.abs(sum(-(j+1)*q[j]*np.sin((j+1)*t+ph[j]) for j in range(12))).max()
    worst=[max(worst[0],np.abs(tot(g,N)).max()/s),max(worst[1],np.abs(tot(g,N,True)).max()/s)]
print("  300 random shapes: largest r plain %.3f, alternating %.3f"%tuple(worst))
print("  so kappa >= %.3f / %.3f (plain), >= %.3f / %.3f (alternating)"%(K(pi/2),K(pi/2)/1.21,K(pi),K(pi)/1.21))
print("E) kappa = 1/2 needs s = %.2f: at the alternating ceiling the slope must be cut by a hand-set asymmetry of 1/%.1f"%(4*pi/.25,4*pi/.25/pi))
print("\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.")
