"""VAC1 review A: own checks of REL, SBV, HOT. Information only; kappa=1/2, 5.41, L* FITTED. MUTATE=1 breaks one input per part; exit 1 wanted."""
import os,sys; sys.dont_write_bytecode=True
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
import numpy as np; np.seterr(all="ignore")
from scipy.optimize import brentq,minimize_scalar
H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(os.path.dirname(H)); R0=os.path.dirname(L)
sys.path[:0]=[os.path.join(R0,"closure_2026_12_21","SHO_shutoff_swing","SHO7_shape_test"),os.path.join(L,"OMW1_one_field_for_the_milky_way")]
import sho7_core as s7, omw1 as om
M=os.environ.get("MUTATE")=="1"; bad=[]; pi=np.pi
def chk(n,ok):
    print(("PASS " if ok else "FAIL ")+n)
    if not ok: bad.append(n)
O=.6847; LC={"canonical":(.456,.053),"alt":(.377,.044)}; U=s7.UNIT; cH={"canonical":s7.C*s7.H0*O**.5,"alt":s7.C*s7.H0}
print("== REL (units G=c=a0=1)")
for n,t in ((1,"only the clock rate, volume factor N"),(2,"weak-field metric, size of the power"),(4,"all lengths and times together"),(1/3,"no reason")):
    f=lambda h:3*h/(4*pi)-n*3*h*h/(8*pi)*(2 if M else 1); q=brentq(f,1e-3,1e3)
    print(f"brake power {n:.3f} ({t}): q={q:.3f}, kappa {np.sqrt(8*pi/3)/q:.3f}/{np.sqrt(8*pi*O/3)/q:.3f}; smooth brake 1+w>={n*n/6:.4f}"); chk("q=2/n",abs(q-2/n)<1e-6)
E1=2*(np.log(2)-.5); print(f"stop at the law's own field energy at g=a0, {E1:.3f} a0^2/8piG: kappa {np.sqrt(8*pi/E1):.2f}/{np.sqrt(8*pi*O/E1):.2f}")
g=1.5*.315*s7.H0*6.2e5/.315**.55; print(f"typical pull of large structure for a drift of 620 km/s: {g:.1e} m/s^2 = {g/9.36e-11:.3f} a0")
print("== SBV")
for foot,(k0,e) in LC.items(): print(f"balance shared by several sectors, kappa^2=4 pi f: 1/2 needs f={1/(16*pi):.4f}; {foot} window f={(k0-2*e)**2/4/pi:.4f} to {(k0+2*e)**2/4/pi:.4f}")
w=lambda k:k*k/(8*pi-3*k*k)
for ww in (1e-3,w(.5),1/3,1): print(f"closed static space, rho_vac=rho_m(1+3w)/2: w={ww:.5f} kappa {np.sqrt(8*pi*ww/(1+3*ww)):.3f}/{np.sqrt(8*pi*ww*O/(1+3*ww)):.3f}")
p=w(.5)*(1.5 if M else 1); rv=brentq(lambda v:(1+v)+3*(p-v),0,9); chk("acceleration equation of a static space gives kappa 1/2 at w=0.0103",abs(np.sqrt(4*pi*p/rv)-.5)<1e-9)
print("causal bound: w >= %.3f at stretch 1.63, %.3f at e^(1/3)"%(-1+2/(1+1.632**6),-1+2/(1+np.exp(2))))
print("rigid medium at constant w=-0.95: stable and causal for shear modulus/rho from %.4f to %.4f"%(.75*.05*.95,.75*.05*1.95))
print("== HOT"); X=np.exp(np.linspace(-20,18,40001))
def inv(mu): return lambda s:np.exp(np.interp(np.log(s),np.log(X*mu(X)),np.log(X)))/s
def nur(r): return inv(lambda x:-np.expm1(-x)/(1+r*np.exp(-x)))
B=lambda s:.5+np.sqrt(.25+1/s); HOT=nur(1 if M else 0)
b=np.array([.03,.3,3.]); t=np.array([brentq(lambda x:x*-np.expm1(-x)-z,1e-9,99)/z for z in b]); chk("own HOT law against root finder",np.max(abs(HOT(b)/t-1))<1e-5)
gal,_=s7.load(); P=s7.Pack(gal); go=P.V**2/P.R*s7.ACC; st=.5*P.d+.7*P.b
def gb(F): return P.g+F*st
def miss(nu,A,F): return np.log10(go/gb(F))-np.log10(nu(gb(F)/A))
def rms(nu,A,F=1,k=slice(None)): return np.sqrt(np.mean(miss(nu,A,F)[k]**2))
for foot in U:
    A1=cH[foot]/2/pi; a=.5*U[foot]; ref=rms(B,a); d=rms(HOT,A1)-ref; print(f"{foot}: HOT minus B {d:+.5f}")
    chk("repeats the route's number",abs(d-{"canonical":.02561,"alt":.01475}[foot])<2e-4)
    Fs=np.arange(1,1.6,.01)
    f1=next((x for x in Fs if rms(HOT,A1,x)<=ref+.005),0); f2=next((x for x in Fs if rms(HOT,A1,x)<=rms(B,a,x)+.005),0)
    fb=minimize_scalar(lambda F:rms(HOT,A1,F),bounds=(.5,2.5),method="bounded").x
    print(f"  smallest common star factor: against B at the table's stars {f1:.2f}; both at the same stars {f2:.2f}; best {fb:.2f}")
    k=(P.g/gb(1)>=.6)&(gb(1)<3e-11); ids=sorted(set(P.id[k])); ng=len(ids)
    for F in (1,1.3):
        r1,r2=[np.array([np.median(miss(nu,A,F)[k&(P.id==i)]) for i in ids]) for nu,A in ((B,a),(HOT,A1))]
        print(f"  gas-ruled points ({k.sum()} in {ng} galaxies), stars x{F}: rms B {rms(B,a,F,k):.4f} HOT {rms(HOT,A1,F,k):.4f}; median miss per galaxy B {np.median(r1):+.3f} HOT {np.median(r2):+.3f} +- {1.2533*r2.std()/ng**.5:.3f}")
    print("  weight r of the reverse process:","; ".join(f"r={r:.2f} kappa {A1*(1+r)/U[foot]:.3f} miss {rms(nur(r),A1)-ref:+.4f}" for r in (0,.1,.2,.25,1/3,.5,.75,1)))
print("== Milky Way, speeds 8.5 to 17.4 kpc, algebraic law on the discs' own pull in the plane (no word; mass census of OMW1)")
R,V=om.D1["R"],om.D1["V"]
for foot in U:
    for nm,nu,A in (("B",B,.5*U[foot]),("HOT",HOT,cH[foot]/2/pi)):
        def sp(s): v2=om.bar_plane(R,s); return np.sqrt(v2*nu(v2/R/(A*om.UNIT)))
        def fit(k): return minimize_scalar(lambda s:np.sum((V[k]/sp(s)[k]-1)**2),bounds=(.3,4),method="bounded").x
        i=R<11; q=V/sp(1); e=[(fit(j)-1)/.105 for j in (i,R>0)]
        print(f"  {foot} {nm}: measured/law at census stars inner {q[i].mean():.3f}, outer {q[~i].mean():.3f}; star mass needed (1 +- 0.105) inner {1+.105*e[0]:.2f} ({e[0]:+.1f} err), all {1+.105*e[1]:.2f} ({e[1]:+.1f} err)")
print("== a ladder with step hbar g/c: lifting any mass m by its own Compton length hbar/(m c) costs hbar g/c")
for x in (.2,1.,4.):
    N=4000; pr=np.zeros(N); pr[N//2]=1; pos=np.arange(N); dt=.2; T=200; up=np.exp(-x)*(1.1 if M else 1)
    for _ in range(T): pr=pr*(1-dt*(1+up))+dt*np.roll(pr,-1)+dt*up*np.roll(pr,1)
    v=(N//2-pr@pos)/(T*dt); chk(f"x={x}: hopping with a capped downhill rate drifts as 1-exp(-x)",abs(v+np.expm1(-x))<1e-9)
print("  step over horizon width, g/(cH), at g=a0: %.2f / %.2f"%(.5*U["canonical"]/cH["canonical"],.5*U["alt"]/cH["alt"]))
print("ALL PASS" if not bad else "FAILED: "+"; ".join(bad)); sys.exit(1 if bad else 0)
