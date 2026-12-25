"""Numbers for pack P06. Standard library plus numpy; one thread; deterministic."""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
from math import pi,sqrt,log,exp,tan,tanh
import numpy as np
R=sqrt(8*pi/3)
def root(f,a,b):
    fa=f(a)
    for _ in range(200):
        m=.5*(a+b); fm=f(m)
        if (fm>0)==(fa>0): a,fa=m,fm
        else: b=m
    return .5*(a+b)
z=root(lambda z:z/2-1+exp(-z),.5,3)
print("T126 z = %.10f  kappa (D=c^3/a0) = %.6f  (D=c^3/3a0) = %.6f"%(z,z*R,z/sqrt(3)*R))
# T129: triangular barrier flickering between height V and 0 (in units of the noise), L=D=1.
# T1''-V T1'+g(T2-T1)=-1 ; T2''+g(T1-T2)=-1 ; reflecting at 0, absorbing at 1.
def mean_time(V,g,n=400):
    h=1/n; A=np.zeros((2*n,2*n)); b=-np.ones(2*n)   # finite volume, exact exponential fluxes
    # detailed-balance rates for potential V x on nodes 0..n-1, node n absorbing
    for s,v in ((0,V),(1,0.0)):
        u=v*h; up=(u/(exp(u)-1) if u else 1.)/h**2; dn=(u/(1-exp(-u)) if u else 1.)/h**2
        for i in range(n):
            k=s*n+i; A[k,k]-=up+g; A[k,(1-s)*n+i]+=g
            if i<n-1: A[k,k+1]+=up
            if i>0: A[k,k-1]+=dn; A[k,k]-=dn
    T=np.linalg.solve(A,b); return .5*(T[0]+T[n])
print("T129 check: no barrier, exact mean time 0.5, program %.5f"%mean_time(1e-9,1.))
for V in (4.,8.,16.):
    gs=np.exp(np.linspace(log(.3),log(3000),30)); t=[mean_time(V,g,120) for g in gs]; j=int(np.argmin(t))
    lo,hi=log(gs[max(j-1,0)]),log(gs[min(j+1,29)]); fine=np.exp(np.linspace(lo,hi,11)); tt=[mean_time(V,g,120) for g in fine]
    i=int(np.argmin(tt)); print("T129 barrier/noise %4.0f: best flicker rate %.3g, least mean time %.4f, q=3*rate*time=%.3g, kappa=%.3g"%(V,fine[i],tt[i],3*fine[i]*tt[i],3*fine[i]*tt[i]*R))
# T139: load at radius r of the static patch is x r (r in c/H_L), x=1/q; need s=1.5 x^2
xs=np.linspace(.001,.99999,20001); f=-np.log(1-xs)/xs**2; j=int(np.argmin(f))
print("T139 least value of -ln(1-x)/x^2 = %.4f at x=%.4f (needed: 1.5, so no solution)"%(f[j],xs[j]))
r=(np.arange(20000)+.5)/20000
for name,e in (("-ln(1-D)",lambda D:-np.log(1-D)),("W",lambda D:-np.log(1-D)-D)):
    m=[float(np.mean(3*r*r*e(x*r)))/x**2 for x in np.linspace(.01,1,100)]
    print("T139 patch mean of %s over x^2: from %.4f to %.4f, least %.4f"%(name,m[0],m[-1],min(m)))
x=root(lambda x:-log(1-x)-x-1.5*x*x,.3,.99); print("T139 W at the edge: x=%.8f q=%.6f kappa=%.6f"%(x,1/x,R/x))
# T134: steadily pumped crowd, per-emitter power w(1-w/G)/2, G = N*Gamma
w=np.linspace(0,1,100001); p=w*(1-w)/2; j=int(np.argmax(p)); print("T134 best pump/G=%.3f, power %.4f N G, excited share %.3f"%(w[j],p[j],(1+w[j])/2))
# T149: the Barato-Seifert bound for many states
for N in (10,100,1000,10000): print("T149 N=%5d A=50: cot(pi/N)tanh(A/2N)=%.5f; A/2pi=%.5f"%(N,tanh(50/(2*N))/tan(pi/N),50/(2*pi)))
# T143: size with a round weak pull of 1e-10 m/s^2
c,G,hb=2.998e8,6.674e-11,1.0546e-34; print("T143 kappa of order %.0e"%(sqrt(8*pi**2*c**7/(3*G*hb))/1e-10))
