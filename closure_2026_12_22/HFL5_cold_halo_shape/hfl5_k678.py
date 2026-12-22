"""HFL5 checks K6, K7, K8 (rules: FROZEN_CRITERIA.md). python3 -B hfl5_k678.py > hfl5_k678.out
K6: mean minor to major axis of the 16 D halos at 0.3 of the virial radius, as Allgood et al. 2006 measure it (weights 1/ellipsoidal radius squared, long axis kept), between 0.45 and 0.70.
K7: half the time step, half the softening, twice the points: R changes by less than 0.05 (3 halos each). K8: galaxy within 5 kpc of the cold centre in at least 14 of 16 halos, at all three redshifts."""
import os,numpy as np, hfl5_shape as H
C=H.C; acc=[k for k in range(1,200) if os.path.exists(f"{C}/D_{k}.npz") and bool(np.load(f"{C}/D_{k}.npz")["ok"])][:16]; ok=[]; P=lambda *a:print(*a,flush=True)
def bn(z,Om=.315): x=Om*(1+z)**3/(Om*(1+z)**3+1-Om)-1; return 18*np.pi**2+82*x-39*x*x      # virial density over critical, Bryan & Norman 1998
def rvir(d,mp,z): d=np.sort(d); rc=3*.0674**2*(.315*(1+z)**3+.685)/(8*np.pi*H.G); n=np.arange(1,len(d)+1); rho=n*mp/(4/3*np.pi*d**3); i=np.where(rho[100:]>bn(z)*rc)[0]; return d[100:][i[-1]]
def axes(x,R):
    V=np.eye(3); s=np.ones(3)
    for _ in range(200):
        y=x@V; q=(y[:,0])**2+(y[:,1]/s[1])**2+(y[:,2]/s[2])**2; i=q<R*R; w=1/np.maximum(q[i],1.); X=x[i]; e,U=np.linalg.eigh((X*w[:,None]).T@X/w.sum()); t=np.sqrt(e[::-1]/e[-1]); V=U[:,::-1]
        if abs(t/s-1).max()<1e-4: break
        s=t
    return t,i.sum()
rng=np.random.default_rng(3); g=rng.standard_normal((40000,3)); g/=np.sqrt((g*g).sum(1))[:,None]; g*=(rng.random(40000)*300)[:,None]; t,_=axes(g*np.array([1,.8,.6]),120); P(f"known ellipsoid 1 : 0.8 : 0.6 comes back as 1 : {t[1]:.3f} : {t[2]:.3f}")
S=[]
for k in acc:
    Q=np.load(f"{C}/D_{k}.npz"); x=(Q["x"][2]-Q["cen"][2]).astype(float); d=np.sqrt((x*x).sum(1)); rv=rvir(d,float(Q["mp"]),.5); t,n=axes(x[d<rv],.3*rv); S.append(t[2]); P(f"D {k:2d} r_vir {rv:.0f} kpc, axes 1 : {t[1]:.2f} : {t[2]:.2f} ({n} points)")
m=np.mean(S); ok.append(.45<=m<=.70); P("K6","PASS" if ok[-1] else "FAIL",f"mean minor to major axis at 0.3 r_vir, z 0.5: {m:.3f} +- {np.std(S,ddof=1)/len(S)**.5:.3f} (line 0.45 to 0.70)")
three=acc[:3]; L=lambda n:H.load(n)[0]; D0=[L(f"D_{k}") for k in three]; D2=[L(f"D_{k}_n160") for k in three]; bad=0
for lab,u in (("N_canonical",""),("B_canonical",""),("U_canonical","noreact_")):
    b=H.av(H.ratio([L(f"{lab}_{k}"+("_noreact" if u else "")) for k in three],D0))
    for o in ("dt0.5","eps0.5","n160"): r=H.av(H.ratio([L(f"{lab}_{k}_{u}{o}") for k in three],D2 if o=="n160" else D0)); bad+=abs(r-b)>=.05; P(f"K7 {lab}{'_noreact' if u else ''} {o:6s} R {b:.3f} -> {r:.3f} ({r-b:+.3f})")
ok.append(bad==0); P("K7","PASS" if bad==0 else "FAIL",f"{bad} of 9 changes reach 0.05")
for lab,e in (("N_canonical",""),("B_canonical",""),("B_alt",""),("U_canonical","_noreact"),("U_alt","_noreact"),("U_canonical","")):
    X=[(k,np.load(f)["off"]) for k in acc if os.path.exists(f:=f"{C}/{lab}_{k}{e}.npz")]; n=sum(x.max()<=5 and x.min()>0 for _,x in X)   # off = 0 exactly means that the program found no cold matter near the galaxy and gave its own place back: a miss
    P("K8",f"{lab+e:20s}",("PASS" if n>=14 else "FAIL") if len(X)==16 else "(not all run)",f"{n} of {len(X)} halos within 5 kpc at all three times; largest {max(x.max() for _,x in X):.1f} kpc")
# after the fact (K6 was missed): does R depend on how stretched the halo was to begin with?
o=np.argsort(S); fl,ro=o[:8],o[8:]; P(f"after the fact: the 8 rounder halos have mean axis ratio {np.mean(np.array(S)[ro]):.3f} (inside K6's line), the 8 flatter ones {np.mean(np.array(S)[fl]):.3f}")
for lab,e in (("N_canonical",""),("LIT_canonical",""),("LIT_alt",""),("B_canonical",""),("B_alt",""),("U_canonical","_noreact"),("U_alt","_noreact")):
    X=[L(f"{lab}_{k}{e}") for k in acc]; DD=[L(f"D_{k}") for k in acc]; P(f"   R of {lab+e:20s} rounder half {H.av(H.ratio(X,DD,ro)):.3f}, flatter half {H.av(H.ratio(X,DD,fl)):.3f}")
