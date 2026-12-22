"""SHO39 / R3: can form B make the inner cloud settle? Rates, budgets, heat. No observed speeds are read. MUTATE as argument plants one error (needed checks must fail).
Units kpc, km/s, Msun unless stated. Constants of the record: a0 9.3603e-11 / 1.1312e-10, mu_K 1e9 per Mpc, L* 25 pc; H0 67.4 as in s39_settle.py."""
import sys,glob,os,numpy as np
np.trapezoid=getattr(np,"trapezoid",None) or np.trapz
MUT="MUTATE" in sys.argv; H=os.path.dirname(os.path.abspath(__file__)); C=os.path.join(H,"..","cache")
G=4.30091e-6; H0=.0674; c=299792.458; GYR=1/1.022712; T=13.8/GYR   # T in kpc/(km/s): 1 kpc/(km/s)=0.97779 Gyr
TU=.977792; T=13.8/TU; MU=1e6; TAU=.02/H0; ACC=3.24078e-14; A={"canonical":9.3603e-11/ACC,"alt":1.1312e-10/ACC}
nu=lambda y:.5+np.sqrt(.25+1/y); ok=[]
def chk(n,b): ok.append(bool(b)); print("  CHECK",n,"PASS" if b else "FAIL")
print("1. THE RULE IS A DENSITY RULE"); rs=3*np.pi/(G*TAU**2)*(1.1 if MUT else 1); rc=3*H0**2/(8*np.pi*G)
print(f"  tau = {TAU*TU*1e3:.0f} Myr; rho_* = 3 pi/(G tau^2) = {rs:.3g} Msun/kpc^3 = {rs/1e9:.4f} Msun/pc^3 = {rs/rc:.4g} critical (H0 67.4); 8 pi^2/0.02^2 = {8*np.pi**2/4e-4:.4g}")
V,R=220.,8.; t=2*np.pi*R/V; rb=3*V*V/(4*np.pi*G*R*R); chk("share by orbit time = share by mean density",abs(1/(1+(t/TAU)**2)-rb/(rb+rs))<1e-12)
k=1/(rs*T); kc=k*(3.0857e21**3)/1.98841e33/(TU*3.15576e16); print(f"  second-order loss: k = 1/(rho_* T) = {kc:.3g} cm^3/g/s, loss area per mass x speed; at 100/300/1000/4000 km/s: "+", ".join(f"{kc/(v*1e5):.3g}" for v in (100,300,1000,4000))+" cm^2/g; if local cloud density is read (a third of the mean on a flat curve): x3")
print(f"  k H0/G = {k*H0/G:.3g}; k a0/G = {k*A['canonical']/G:.3g} / {k*A['alt']/G:.3g} km/s; needed loss per orbit at half share: first order {np.log(2)/(T/TAU):.4f}, second order {1/(T/TAU):.4f} ({T/TAU:.1f} orbits in 13.8 Gyr)")
print("2. CHANNELS, per orbit"); G3=[("dwarf",50.,2.),("Milky Way",230.,8.),("giant",300.,15.)]
print(f"  {'':10s} V R | t_orb Myr, orbits in 13.8 Gyr | share of rule | R_half kpc | cs km/s | pressure (cs/V)^2 | GW <= 100(V/c)^5 | Hubble t_orb H0 | clump friction, m = 1e6, 1e8 | settled share if friction at rate H0 | charge needed to stand / present, V^2/cs^2")
for n,V,R in G3:
    t=2*np.pi*R/V; M=V*V*R/G; rho=V*V/(4*np.pi*G*R*R); cs=np.sqrt(4*np.pi*G*rho)/MU; df=lambda m:2*np.pi*.428*m/M*np.log(max(M/m,3))   # Chandrasekhar in a singular isothermal cloud, dlnL/dt = 0.428 lnL G m/(V R^2)
    print(f"  {n:10s} {V:.0f} {R:.0f} | {t*TU*1e3:.0f}, {T/t:.0f} | {1/(1+(t/TAU)**2):.2f} | {V*TAU/2/np.pi:.1f} | {cs:.1e} | {(cs/V)**2:.1e} | {100*(V/c)**5:.1e} | {t*H0:.4f} | {df(1e6):.1e} {df(1e8):.1e} | {1-np.exp(-H0*T):.2f} | {(V/cs)**2:.1e}")
print(f"  needed clump mass for the needed loss per orbit, Milky Way: about {.022/(2*np.pi*.428*8)*230**2*8/G:.1e} Msun")
print(f"  Hubble friction acts for the same share at every radius (rate does not know t_orb).")
print(f"  lengths: 1/mu_K = {1e3/MU*1e3:.3g} pc... pi/mu_K = {np.pi/MU:.2e} kpc; pi/mu_K = 2 kpc needs mu_K = {np.pi/2*1e3:.3g} per Mpc, against the record's nucleosynthesis floor {1e9*np.sqrt(5.3e-6/.067):.3g}")
s=[(3.76*q)**(1/3) for q in (1,1/.4,1/.1)]; print(f"  phase space: a mixed isothermal cloud, spread s, squeezed by gravity only into axis ratio 1/0.4/0.1 keeps speeds of at least {s[0]:.2f}/{s[1]:.2f}/{s[2]:.2f} s")
print("  adiabatic squeeze: axis ratio falls as (Omega/nu_z)^(1/2); 0.06-0.11 needs nu_z/Omega = %.0f-%.0f; the disc near the Sun has %.1f (0.1 Msun/pc^3, 230 km/s)"%(1/.11**2,1/.06**2,np.sqrt(4*np.pi*G*1e8)/(230/8)))
print("3. AMOUNT: static field against round cloud")
def kuz(x,s,fn):   # s = GM/(b^2 a0); masses in M; returns flux extra, cloud extra, off-plane part of the flux extra
    m=(np.arange(4000)+.5)/4000; r=x; D=np.sqrt(r*r+2*r*m+1); gr=(r+m)/D**3; f=np.mean(fn(s/D**2)*gr)*r*r; b=1-1/np.sqrt(1+r*r); cl=(fn(s*b/r**2)-1)*b
    u=(np.arange(20000)+.5)/20000*r; Sg=u/(1+u*u)**1.5; sh=np.mean((fn(s/(1+u*u))-1)*Sg)*r; return f-b,cl,(f-b)-sh
for s in (.03,.3,3.):
    print(f"  Kuzmin, GM/(b^2 a0) = {s}: x, static/cloud, off-plane part of static |",end="")
    for x in (.5,1,2,4,8,30,300): a,b,o=kuz(x,s,nu); print(f" {x:g}: {a/b:.3f}, {o/a:.2f};",end="")
    print()
dp=lambda y:1/np.sqrt(y)
v=[(kuz(x,1e-8,dp)[0]-kuz(x,1e-8,dp)[1])/(1e4*1) for x in (10,100,1000)]; print("  deep law, difference / sqrt(M a0/G) b at x = 10, 100, 1000:",np.round(v,5)); chk("Kuzmin difference dies out in the deep law",abs(v[2])<1e-3)
D={k:[] for k in A}
for f in sorted(glob.glob(C+"/e4_*.npz")):
    q=np.load(f); la=np.log(np.array([.4,.6,.9,1.35,2.025])*1e-10/ACC)
    for k,a in A.items():
        j=np.searchsorted(la,np.log(a))-1; w=(np.log(a)-la[j])/(la[j+1]-la[j]); ph=(1-w)*q["mph"][2,j]+w*q["mph"][2,j+1]; gs=G*q["msph"][2,2]/q["R"]**2; m=(nu(np.maximum(gs,1e-9)/a)-1)*q["msph"][2,2]; t=2*np.pi*np.sqrt(q["R"]/(nu(np.maximum(q["gN"][2,2],1e-9)/a)*np.maximum(q["gN"][2,2],1e-9)))
        D[k].append((ph/m,1/(1+(t/TAU)**2),q["R"]/q["R"][-1]))
for k in D:
    r,w,x=[np.concatenate([d[i] for d in D[k]]) for i in range(3)]; g=np.isfinite(r)&(r>0)
    print(f"  {len(D[k])} SPARC mass models, {k}: static/cloud extra mass, 16/50/84 per cent, by settled share",{z:np.round(np.percentile(r[g&(w>=a)&(w<b)],[16,50,84]),2).tolist() for z,a,b in (("<.25",0,.25),(".25-.5",.25,.5),(".5-.75",.5,.75),(">.75",.75,1.01))},"last point",np.round(np.percentile([d[0][-1] for d in D[k]],[16,50,84]),2).tolist())
print("4. HEAT AND OTHER SYSTEMS")
for n,V,R,Mb in (("dwarf",50.,2.,3e8),("Milky Way",230.,8.,6e10),("giant",300.,15.,2e11)):
    for k,a in A.items():
        # settled part of a cloud on the law's own speed, point-mass baryons beyond 1 kpc; kinetic energy per mass V_c^2/2 of an element that must come to rest
        r=np.linspace(.02,40,4000)*V/230; b=Mb*(1-1/np.sqrt(1+(r/(R/4))**2)); y=G*b/r**2/a; Mc=(nu(y)-1)*b; v2=G*(b+Mc)/r; w=1/(1+(2*np.pi*r/np.sqrt(v2)/TAU)**2); dM=np.gradient(Mc,r); ms=np.trapezoid(w*dM,r); E=np.trapezoid(w*dM*v2/2,r)
        erg=E*1.98841e43; print(f"  {n:10s}{k:10s} settled charge {ms:.2g} Msun, energy to remove {erg:.2g} erg = {erg/(13.8e9*3.15576e7):.2g} erg/s over 13.8 Gyr; per baryon mass {np.sqrt(2*E/Mb):.0f} km/s")
print(f"  total mass inside 50/100 kpc at which a cluster centre is half settled: {4/3*np.pi*5e4**3*rs/1e9:.2g} / {4/3*np.pi*1e5**3*rs/1e9:.2g} Msun")
print(f"  Draco, 2.4e8 Msun/kpc^3 at 150 pc (E4 note): share {1/(1+rs/2.4e8):.2f}")
print("  halo at 200 critical at any redshift: orbits per Hubble time %.1f, share by accumulated orbits (N/48)^2 -> %.4f"%(1/(2*np.pi/np.sqrt(100)),1/(1+48**2/1.59**2)))
print("  half-settled orbit time at z = 2 (age 3.3 Gyr): if orbits are counted %.0f Myr; if loss k rho T, %.0f Myr; if a fixed density, %.0f Myr"%(TAU*TU*1e3*3.3/13.8,TAU*TU*1e3*np.sqrt(3.3/13.8),TAU*TU*1e3))
print("  Milky Way vertical pull (SHO24 ranges, ends mixed 0.65/0.35): canonical %.1f-%.1f, alt %.1f-%.1f; published 66.4 +- 2.2, 66.0 +- 4.5"%(.65*70.8+.35*43.9,.65*84.9+.35*64.3,.65*75+.35*44.8,.65*89.3+.35*65.7))
print("ALL PASS" if all(ok) else "FAIL"); sys.exit(not all(ok))
