"""KTN1 EDGE: numbers of RESULT.md. SI units. python3 edge.py [CONTROL]"""
import math, sys
G,c=6.6743e-11,2.99792458e8
yr=3.15576e7; Myr=1e6*yr; pc=3.0857e16; Msun=1.98841e30
CONTROL='CONTROL' in sys.argv
pi=math.pi; ok=True
def chk(name,cond):
    global ok; ok&=bool(cond); print(('PASS ' if cond else 'FAIL ')+name)
def bis(f,a,b):
    fa=f(a)
    for _ in range(200):
        m=.5*(a+b)
        if (f(m)>0)==(fa>0): a=m
        else: b=m
    return .5*(a+b)
def simpson(f,a,b,n=2000):
    h=(b-a)/n
    return h/3*sum((1 if i in(0,n) else 4 if i%2 else 2)*f(a+i*h) for i in range(n+1))

# 1. averages: fixed number, and number free (store at fixed chemical potential)
Zc=lambda x: math.exp(x)/(1+x)                 # one cell, heights counted from the undisturbed mean
Zr=lambda x: 1/(1+x)                           # raw heights
for x in (.1,1.,3.):
    num=simpson(lambda z: math.exp(-(1+x)*z+x),0,60/(1+x),6000)
    chk(f'cell sum at x={x}: {num:.6f} = e^x/(1+x)',abs(num/Zc(x)-1)<1e-5)
muB=lambda x: x/(1+x)
d=1e-5
mu_open=lambda x,L=1: 1-L*(Zc(x+d)-Zc(x-d))/(2*d)/x
mu_closed=lambda x,L=1: 1-L*(math.log(Zc(x+d))-math.log(Zc(x-d)))/(2*d)/x
mu_m3=mu_closed if CONTROL else mu_open        # CONTROL: closed number must NOT lose the law
print(' x   form B  fixed number  number free  raw heights, number free')
for x in (.01,.1,.3,1,2,2.5,3,5):
    print(f'{x:5} {muB(x):.4f} {mu_closed(x):.4f} {mu_m3(x):.4f} {1-1/(1+x)**2:.4f}')
chk('fixed number is form B',max(abs(mu_closed(x)-muB(x)) for x in(.1,1,3,5))<1e-4)
chk('number free differs from form B by > 20 per cent at x=1',abs(mu_m3(1)/muB(1)-1)>.2)
if not CONTROL: print(' number free: coefficient zero at x =',round(bis(mu_open,1,5),3))
print(' cells: L off by 1/500 at x =',round(bis(lambda x: Zc(x)-1.002,1e-4,1),3))

# 2. time budget
H=1/(14.5e3*Myr); tb=.0019/(3*H)
print(f'time to drift 0.0019 at rate 3H: {tb/Myr:.2f} Myr; light goes {c*tb/pc/1e6:.2f} Mpc')
for x in(.1,1,3): print(f' steady making in a halo: law gone (L=1+x) at x={x} after {math.log(1+x)/(3*H)/Myr/1e3:.2f} Gyr')

for name,a0,tl in(('canonical',9.3603e-11,20.2e3),('alt',1.1312e-10,16.8e3)):
    print('---',name)
    print(f' P = a0^2/(4 pi G) = {a0*a0/(4*pi*G):.3e} Pa')
    # pull of quiet places from measured motion, g ~ H v
    X=H*3.5e5/a0; s1=X/math.sqrt(3); print(f' pull H v for 350 km/s: {X:.4f} a0')
    p=lambda x: math.sqrt(2/pi)*x*x/s1**3*math.exp(-x*x/2/s1**2)
    sink=lambda D: simpson(lambda x:(D-x)*p(x),0,D,400)
    for t in(10.,1.,.04): print(f'  growth time {t:5} Myr: L - 1 = {bis(lambda D: sink(D)-3*H*t*Myr,1e-6,.1):.4f}')
    tm=sink(.0019)/(3*H)/Myr; print(f'  L-1 = 0.0019 needs growth time {tm*1e3:.0f} kyr, q/m at the footing density {tl/tm:.2e}')
    # who the medium can follow: v t0 < r_M
    for M,v in((1,2.3e5),(1e7,3.5e5),(1e8,3.5e5),(1e11,3.5e5)):
        r=math.sqrt(G*M*Msun/a0); print(f'  M={M:.0e} Msun r_M={r/pc:.3g} pc: followed at {v/1e3:.0f} km/s if settling < {r/v/Myr:.3g} Myr')
    # moving charged pieces: L change across a potential step
    rho=(a0/.5/c)**2/G                          # footing density (kappa = 1/2 is how a0 was set)
    for Q in(1e4,1e5,1e6): print(f'  q/m={Q:.0e}, rho_m = rho: settling {math.sqrt(2)/Q/math.sqrt(4*pi*G*rho)/Myr:.4f} Myr, blind length {a0/(4*pi*G*rho*Q)/pc/1e3:.2f} kpc')
    for t in(50.,1.): print(f'  charged free pieces, 5 (200 km/s)^2, t={t} Myr: change of L >= {math.sqrt(2)*5*4e10/(c*a0*t*Myr):.3f}')

print('--- every kappa value read off (same formula on both footings)')
h=math.sqrt(8*pi/3); v={}
for n,s in(('bead',2),('s3',3),('three dir',14/3),('tied',5)):
    v['feed a0/c '+n]=4*pi/(3*s*h); v['feed H '+n]=math.sqrt(4*pi/(3*s)); v['equal energy '+n]=math.sqrt(4*pi/(s-1))
v['equal pressure']=math.sqrt(4*pi); v['medium is the footing, light-like']=math.sqrt(4*pi/3)
v['hold cH']=h; v['hold cH/2']=h/2; v['hold cH/2pi']=h/2/pi
for k,x in v.items(): print(f' {k:36s}{x:.4f}  sigma can {(x-.456)/.053:+.1f} alt {(x-.377)/.044:+.1f}')
print(' count',len(v))
chk('kappa=1/2 <-> P/(rho c^2)=1/(16 pi)',abs(math.sqrt(4*pi/(16*pi))-.5)<1e-12)
sys.exit(0 if ok else 1)
