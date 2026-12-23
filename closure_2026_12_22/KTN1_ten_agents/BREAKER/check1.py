"""BREAKER's own numbers for WILD and OFFSET. Bisection only. CHECK_MUTATE=1 spoils one integral: must exit 1."""
import math, os, sys
C,G=299792458.,6.6743e-11; A={'can':(9.3603e-11,1.),'alt':(1.1312e-10,.685)}
MUT=os.environ.get('CHECK_MUTATE')=='1'
def root(f,a,b):
    fa=f(a)
    for _ in range(200):
        m=(a+b)/2
        if (f(m)>0)==(fa>0): a=m
        else: b=m
    return a
ok=True
# LOCK: g_N at weak and strong pull by direct sum, s=1
def lock(g,n=200000):
    t=0.
    for i in range(n):
        th=(i+.5)/n*math.pi/2; k=g*math.sin(th)
        t+=math.exp(-k*k/2)*(1 if MUT else math.cos(th)**2)
    return 2/math.sqrt(2*math.pi)*g*g*t*math.pi/2/n
a=1e-6/lock(1e-3); print('LOCK a0/s',a,'want',4/math.sqrt(2*math.pi),'kappa',a*math.sqrt(4*math.pi))
ok&=abs(a*math.sqrt(4*math.pi)-4*math.sqrt(2))<1e-3
print('LOCK extra at g=30:',30-lock(30),'want',1/60)
for f,(a0,_) in A.items():
    rho=(2*a0/C)**2/G; s=C*math.sqrt(4*math.pi*G*rho)
    print(f,'own s',s,'Sun extra/limit own',s*s/2/2.06e-7/3.19e-15,'with measured a0',(a0/1.5958)**2/2/2.06e-7/3.19e-15)
F={'W':lambda y:math.log1p(y)-y/(1+y),'dual':lambda y:y-math.log1p(y),'AQUAL':lambda y:y*y/2-y+math.log1p(y),
   'QUMOND':lambda y:y**3/(1+y)-(y*y/2-y+math.log1p(y))}
for n,f in F.items():
    print(n,'below y^2/2:',all(f(10**(k/20))<=10**(k/10)/2 for k in range(-40,80)))
    h=lambda y:f(y)-1.5*(y/2)**2
    y=root(h,1e-2,1e3); s=f(y); print('   horizon q=2: y',y,'s',s,'kappa can',math.sqrt(4*math.pi/s))
    if n in('AQUAL','QUMOND'):
        for s in (40,103):
            y=root(lambda y:f(y)-s,1,1e3); print('   s',s,'q',y*math.sqrt(1.5/s))
print('checks failed:',0 if ok else 1); sys.exit(0 if ok else 1)
