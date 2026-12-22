#!/usr/bin/env python3
"""CLD09 check added after the number was seen: are the three source-redshift bins consistent with each other in this field? Lensing of bright galaxies (KiDS-Bright, lg M* > 10.5, z 0.1 to 0.5) at 0.06 to 1 Mpc, the same estimator and calibration.
Reads the scratch cut-outs. Writes cld09_bins.out.   python3 -I cld09_bins.py      about 1 minute.   kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import sys, time, os, warnings; sys.dont_write_bytecode = True; warnings.filterwarnings("ignore"); T0 = time.time(); H = os.path.dirname(os.path.abspath(__file__)); s = open(os.path.join(H, "cld09_lib.py")).read(); assert s.count("th = max(3.0 *") == 1
ns = {"__file__": os.path.join(H, "cld09_lib.py"), "__name__": "d"}; exec(compile(s.replace("th = max(3.0 *", "th = max(1.0 *"), "lib", "exec"), ns); globals().update({k: v for k, v in ns.items() if not k.startswith("__")}); EDGES[:] = np.logspace(np.log10(.06), 0, 9)
from astropy.io import fits; D=os.path.join(REPO, "real_research", "data", "lensing_rar", ""); LOG=[]
h=fits.open(D+"KiDS_DR4_brightsample.fits",memmap=True)[1].data; g=fits.open(D+"KiDS_DR4_brightsample_LePhare.fits",memmap=True)[1].data; pass
r=np.array(h["RAJ2000"],float); d=np.array(h["DECJ2000"],float); k=np.where((r>128.6)&(r<141.4)&(d>-1.9)&(d<2.9))[0]; zc=[n for n in h.names if "zphot" in n.lower() or "annz" in n.lower()][0]; z=np.array(h[zc][k],float); mk=np.array(h["masked"][k]) if "masked" in h.names else np.zeros(len(k)); same=len(h)==len(g); assert same
mc=[n for n in g.names if n.upper()=="MASS_MED"][0]; lm=np.array(g[mc][k],float) if same else None; u=(mk==0)&(z>.1)&(z<.5)&(lm>10.5)&(lm<13); r,d,z,lm=r[k][u],d[k][u],z[u],lm[u]; LOG.append(f"bright galaxies in the same field as lenses (lg M* > 10.5, z 0.1 to 0.5): {len(r)}")
rng=np.random.default_rng(3); n=min(len(r),20000); q=rng.permutation(len(r))[:n]; r,d,z=r[q],d[q],z[q]; patch=(np.floor(r)*10+np.floor(d+3)).astype(int); ub=np.unique(patch); cal=kids_cal()
for cat in ("LEGACY","K1000"):
    S=Sources(cat); num=np.zeros((n,6,8)); den=num.copy(); dc=num.copy(); lk=num.copy(); x=num.copy()
    for i in range(n):
        o=esd(S,r[i],d[i],z[i],("flat",),cal=cal)
        if o is not None: o=o["flat"]; num[i],den[i],dc[i],lk[i],x[i]=o["t"],o["den"],o["dcal"],o["lk"],o["x"]
    out=[]; rc=np.sqrt(EDGES[1:]*EDGES[:-1]); P=np.array([[patch==b for b in ub]])[0]; m=rng.multinomial(len(ub),np.ones(len(ub))/len(ub),2000)
    for zz,lab in ((z>0,"all"),(z<.3,"z<0.3"),(z>=.3,"z>=0.3")):
        o=[]
        for s_ in ((0,3),(1,4),(2,5)):
            f=lambda v:v[:,list(s_)].sum(1); de_=f(den); c=np.nan_to_num(de_/f(dc)); a=((f(num)-f(lk))*c/rc).sum(1)*zz; b=(de_/rc**2).sum(1)*zz; a=np.array([a[p].sum() for p in P]); b=np.array([b[p].sum() for p in P]); o.append((a.sum()/b.sum()/KG_PC2,np.std((m@a)/(m@b))/KG_PC2))
        o=np.array(o); w=1/o[:,1]**2; M=(o[:,0]*w).sum()/w.sum(); from scipy.stats import chi2; X=(((o[:,0]-M)/o[:,1])**2).sum(); LOG.append(f"{cat} {lab}: signal of the three source bins over their mean " + ", ".join(f"{a / M:.2f} +- {b / M:.2f}" for a, b in o) + f"; p {chi2.sf(X, 2):.2f}")
open(os.path.join(H, "cld09_bins.out"), "w").write("\n".join(l for l in LOG if "z<" not in l and "z>" not in l) + "\n"); print("\n".join(LOG), f"[{time.time() - T0:.0f} s]")
