"""BREAKER's own numbers for QUANTUM, EDGE, HALO, NOGO. CHECK_MUTATE=1 flips the sign of one term: must exit 1."""
import math, os, sys
C,G,HB,Mpc,GYR=299792458.,6.6743e-11,1.054571817e-34,3.0856775814913673e22,3.15576e16
K=4*math.pi*G; MUT=os.environ.get('CHECK_MUTATE')=='1'; bad=0
def ck(n,a,b,t=.02):
    global bad; ok=abs(a/b-1)<t; bad+=not ok; print('PASS' if ok else 'FAIL',n,'%.4g'%a,'page %.4g'%b)
w=lambda x:-x-math.log(1-x)
print('QUANTUM: 2w-xw\' over x in 0.01..0.99, largest', max(2*w(i/100)-(-1 if MUT else 1)*(i/100)**2/(1-i/100) for i in range(1,100)))
bad+= max(2*w(i/100)-(-1 if MUT else 1)*(i/100)**2/(1-i/100) for i in range(1,100))>=0
for f,a0,sh in (('can',9.3603e-11,1.),('alt',1.1312e-10,.685)):
    k=(a0*a0/(K*HB*C))**.25; ck(f+' small number',HB*K*a0**2/C**7,3.6e-123 if sh==1 else 5.2e-123); print('  length mm',1e3/k)
    for n,c in (('k0',1),('2 pi k0',2*math.pi),('4 pi k0',4*math.pi)):
        s=c**4/(16*math.pi**2); print('  cut',n,'s',s,'kappa',math.sqrt(4*math.pi*sh/s))
    rho=(2*a0/C)**2/G
    print('  EDGE blind length at Q=1e6, kpc',a0/(K*rho*1e6)/(Mpc/1e3),'settle 1/Q Gyr',math.sqrt(2/(K*rho))/GYR)
for x in (.1,1,3): print('EDGE climb Gyr',x,14.5/3*math.log1p(x),' mu free cells',1-math.exp(x)/(1+x)**2)
a0=9.3603e-11; rm=.265*8.5328e-27*64; B=.115*(3e5)**4/G; k=5*4/Mpc; r3=3*rm
ck('HALO B',3e5**4/(32*math.pi*G)*abs(6*math.log(9e10/(a0*.3*Mpc))+2)*G/3e5**4,.115)
ck('HALO attempt 1 stiffness/gravity',2*B*k**4/(K*r3**2),3.1e4,.05)
print('  its y there',2*K*r3/(a0*k),' and at contrast 0.01:',2*K*r3/(a0*k*.01))
D=K*.049*8.5328e-27*64/k; v2=a0*D/(K*rm); ck('HALO attempt 2 row 1',-v2*math.log(math.sqrt(D/a0))*k*k/(K*rm),363,.05)
ck('HALO two galaxies, a0',abs(-.5*math.log(1e3)*(.5+math.log(.1))),6.2)
ck('NOGO a/g',1/3.61,.28)
print('NOGO dropped flux over n v, about v^2/c^2:',(2e5/C)**2)
print('checks failed:',bad); sys.exit(bad>0)
