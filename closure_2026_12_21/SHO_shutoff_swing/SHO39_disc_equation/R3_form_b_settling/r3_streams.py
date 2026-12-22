"""R3b: drag of the disc on streams of the falling charge (Tremaine & Ostriker 1998, astro-ph/9812145, their section 3.2). No observed speeds. MUTATE plants an error in the time formula."""
import sys,numpy as np
MUT="MUTATE" in sys.argv; G=4.30091e-6; TU=.977792; ACC=3.24078e-14; A={"canonical":9.3603e-11/ACC,"alt":1.1312e-10/ACC}; nu=lambda y:.5+np.sqrt(.25+1/y); ok=[]
def chk(n,b): ok.append(bool(b)); print("  CHECK",n,"PASS" if b else "FAIL")
tau=lambda r,v,fs,fd,g=1.:v**3*r/(g*G**2*(fd*v*v/(2*np.pi*G*r))*(fs*(1-fd)*v*v*r/G))*(1.2 if MUT else 1)
print("1. THE TIME"); x=tau(3,200,.01,.5)*TU*(.25/.3); chk(f"the paper's number, 3e10 yr: {x*1e9:.2e}",abs(x-30)<1.5); r,v=8.,230.; chk("orbits = 1/(f_s f_h f_d)",abs(tau(r,v,.09,.6)/(2*np.pi*r/v)-1/(.09*.24))<1e-6)
print("  in the law's own galaxies f_d = g/(a0+g), f_h = a0/(a0+g), product a0 g/(a0+g)^2:",{y:round(y/(1+y)**2,3) for y in (.03,.1,.3,1,3,10)},"(g/a0: product)")
print("  stream share needed for one flattening time in 13.8 Gyr:")
for n,V,R in (("dwarf",50.,2.),("Milky Way",230.,8.),("giant",300.,15.)):
    for k,a in A.items(): y=V*V/R/a; p=y/(1+y)**2; N=13.8/TU/(2*np.pi*R/V); print(f"    {n:10s}{k:10s} g/a0 {y:.2f}, f_h f_d {p:.3f}, {N:.0f} orbits: f_s >= {1/(N*p):.3f} (g = 1), {1/(.3*N*p):.2f} (crossings spread, g = 0.3); extra/baryons inside r {1/y:.2f}; rule share w {1/(1+(48*13.8/TU*.0674/N)**2):.2f}")
print("  lumps (their black-hole formula, ln Lambda 10, f_d 0.5): mass for 13.8 Gyr at 2 kpc, V 50/100/200:",[f"{1.4e11*1.4*(V/200)*(2/3)**2/13.8e9*1e6:.1e}" for V in (50,100,200)],"Msun")
print("2. STREAM MASSES FROM THE GROWTH OF THE FALLING CHARGE (cold spectrum of P9, sigma8 0.827; main-branch merger tree, my own, not in the record; smooth growth below 0.1 per cent left out)")
Om,h,s8,ns=.315,.674,.827,.965; rm=Om*2.7754e11*h*h; k=np.logspace(-5,3,3000); q=k/(Om*h*h*np.exp(-.0493*(1+np.sqrt(2*h)/Om))); Tk=np.log(1+2.34*q)/(2.34*q)*(1+3.89*q+(16.1*q)**2+(5.46*q)**3+(6.71*q)**4)**-.25; P=k**ns*Tk**2; lk=np.log(k)
def var(R): x=k*R; W=3*(np.sin(x)-x*np.cos(x))/x**3; f=k**3*P*W*W; return np.sum((f[1:]+f[:-1])/2*np.diff(lk))
Ms=np.logspace(5,15,200); S=np.array([var((3*m/(4*np.pi*rm))**(1/3)) for m in Ms]); S*=s8**2/var(8/h)
zz=np.linspace(0,8,400); E2=lambda z:Om*(1+z)**3+1-Om
def gr(z): a=np.logspace(-4,0,4000)/(1+z); f=1/(a*np.sqrt(E2(1/a-1)))**3; return np.sqrt(E2(z))*np.sum((f[1:]+f[:-1])/2*np.diff(a))
D=np.array([gr(z) for z in zz]); D/=D[0]; w=1.686/D; rng=np.random.default_rng(1); lM=np.log(Ms)
psi=np.logspace(-3,np.log10(.5),120); lp=np.log(psi)
def rate(cal):   # mergers of lump/galaxy ratio psi per dW and dln psi, on the mass grid; cal: Parkinson, Cole & Helly 2008 factor 0.57 (sig1/sig2)^0.38 (their numbers from memory)
    o=np.zeros((len(Ms),len(psi)))
    for i,m in enumerate(Ms):
        S1=np.interp(np.log(psi*m),lM,S); S2=S[i]; sl=-np.interp(np.log(psi*m),lM,np.gradient(S,lM)); o[i]=np.where(psi*m>Ms[0],sl/np.sqrt(2*np.pi)/np.maximum(S1-S2,1e-9)**1.5/psi,0)*(.57*(S1/S2)**.19 if cal else 1)
    return o
for cal in (False,True):
    rt=rate(cal)
    for M0 in (1e11,1e12,5e12):
        n=3000; M=np.full(n,M0); W=w[0]; dW=.01; got=np.zeros((n,3)); big=np.zeros(n); lpw=np.diff(lp)
        while W<w[-1]:
            z=np.interp(W,w,zz); i=np.clip(np.searchsorted(lM,np.log(M)),0,len(Ms)-1); r=rt[i]; d=(r[:,1:]+r[:,:-1])/2*lpw*dW; cs=np.cumsum(d,1); u=rng.random(n); hit=(u<cs[:,-1])&(M>.05*M0); j=np.minimum((cs<u[:,None]).sum(1),len(psi)-2); f=np.where(hit,psi[j],0)
            for l,x in enumerate((1e-3,.03,.09)): got[:,l]+=np.where(f>x,f*M,0)/M0
            if z<1.5: big=np.maximum(big,f)
            M=M*(1-f); W+=dW
        print(f"  {'calibrated' if cal else 'plain':10s} final mass {M0:.0e}: share of the final mass that came in lumps above 0.1/3/9 per cent of the galaxy at the time: {got[:,0].mean():.2f}/{got[:,1].mean():.2f}/{got[:,2].mean():.2f}; galaxies with a lump above 3/9/25 per cent since z 1.5: {(big>.03).mean():.2f}/{(big>.09).mean():.2f}/{(big>.25).mean():.2f}; largest since then, 16/50/84 per cent of galaxies: {np.round(np.percentile(big,[16,50,84]),3).tolist()}")
print("3. HOW THIN CAN IT GET: at fixed energy and |L| only the tilt changes; phase-space volume is uniform in cos i; streams of share f_s are 1/f_s denser than the mixed cloud (rho/sigma^3 at one density), so 1 - cos i_max >= 2 f_s")
def shape(f): c0=1-2*f; m2=(1-c0**3)/(3*(1-c0)); zr=np.sqrt((1-m2)/2); return np.degrees(np.arccos(c0)),zr,zr/np.sqrt((1-zr**2)/2)
for f in (.01,.03,.09,.3): i,zr,q=shape(f); print(f"  f_s {f}: tilts up to {i:.0f} deg, height {zr:.2f} r, axis ratio {q:.2f} (static field 0.06-0.11)")
chk("a fully mixed cloud (f_s = 1) stays round",abs(shape(1.)[2]-1)<1e-9)
print("4. END STATE AGAINST THE STATIC FIELD: Kuzmin baryons, extra pull in the plane, over the round cloud's; mass kept shell by shell")
th=(np.arange(720)+.5)/720*np.pi; ct=np.cos(th)
def ring(x,re,ms,hz):   # pull at x of rings, masses ms at radii re, split at heights +-hz*re
    d=(x*x+re[:,None]**2-2*x*re[:,None]*ct+(hz*re[:,None])**2+(.004*re[:,None])**2); return np.sum(ms*np.mean((x-re[:,None]*ct)/d**1.5,1))
ed=np.logspace(-3,3.3,3001); re=np.sqrt(ed[1:]*ed[:-1])
for s in (.03,.3,3.):
    mb=lambda r:1-1/np.sqrt(1+r*r); mc=lambda r:(nu(s*mb(r)/r**2)-1)*mb(r); ms=np.diff(mc(ed)); print(f"  GM/(b^2 a0) {s}: R/b: static, thin turning layer, thick one (height 0.29 r) |",end="")
    for x in (.5,1,2,4,8):
        c=mc(x)/x**2; print(f" {x}: {(nu(s/(1+x*x))-1)*x/(1+x*x)**1.5/c:.2f}, {ring(x,re,ms,0)/c:.2f}, {ring(x,re,ms,.29)/c:.2f};",end="")
    print()
print("5. MILKY WAY, theory side only (toy: disc 5e10, length 2.6 kpc, bulge 1e10 Msun; R 8.1 kpc)")
for k,a in A.items():
    mb=lambda r:1e10+5e10*(1-(1+r/2.6)*np.exp(-r/2.6)); mc=lambda r:(nu(G*mb(r)/r**2/a)-1)*mb(r); R=8.1; col=(mc(R+.05)-mc(R-.05))/.1/(2*np.pi*R)/1e6; rnd=(mc(R+.05)-mc(R-.05))/.1/(4*np.pi*R*R)*2.2/1e6; zr=.29*R; from math import erf; thick=col*erf(1.1/zr/np.sqrt(2)); y=mc(R)/mb(R)
    b=[(70.8-lo)/(col-rnd) for lo in (43.9,64.3)] if k=="canonical" else [(70.8-lo)/(col-rnd) for lo in (44.8,65.7)]; b2=[v*(col-rnd)/(thick-rnd) for v in b]
    ls=.65*y; e=np.log(1/(1-ls)); print(f"  {k}: all settled {col:.0f} Msun/pc^2; round cloud within 1.1 kpc {rnd:.0f}; thick layer within 1.1 kpc {thick:.0f}; settled share allowed by 66.4 + 2 x 2.2 on SHO24's round rows: thin {b[0]:.2f} (lightest) to {b[1]:.2f} (heaviest), thick {b2[0]:.2f} to {b2[1]:.2f}")
    print(f"    extra/baryon mass inside {y:.2f}: a share 0.65 takes {ls:.2f} of the disc's spin at fixed energy, random speed {np.sqrt(e)*230:.0f} km/s if stars carry it; random speed 40 km/s (assumed) allows share {(1-np.exp(-(40/230)**2))/y:.2f}")
print("ALL PASS" if all(ok) else "FAIL"); sys.exit(not all(ok))
