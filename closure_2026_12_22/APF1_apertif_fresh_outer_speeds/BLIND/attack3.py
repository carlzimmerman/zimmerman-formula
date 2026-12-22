"""why the profile holds less gas than the catalogue; ring-to-ring on SPARC; own scatter and error sizes; matches"""
from sample import *
import sample
from sparc import load_sparc
import blind_lib as bl
from scipy.stats import spearmanr
s=build(); LC=("law",A0["canonical"]); LA=("law",A0["alt"]); CO=("counted",); TU=("tuned",); E={e["name"]:e for e in ALL}
r=np.log10(s.Mprof/s.Mg); ci=np.log10(np.cos(np.deg2rad(s.incm)))
print("PROFILE GAS / LISTED GAS median %.2f"%10**np.median(r)); X=np.stack([np.ones(len(r)),ci],1); print("  slope of log ratio with log cos(tilt): %.2f +- %.2f, value at face-on %.3f"%(np.linalg.lstsq(X,r,rcond=None)[0][1],np.std(r-X@np.linalg.lstsq(X,r,rcond=None)[0])/np.std(ci)/len(r)**.5,np.linalg.lstsq(X,r,rcond=None)[0][0]))
for t,v in (("cos tilt",ci),("rings",s.nr),("beams",s.rkin/s.bmaj),("nres",s.nres),("S/N",s.sn),("mass",np.log10(s.Mg)),("D",s.D),("last density",s.sig_out)): print("  vs %-12s spearman %+.2f p %.3g"%((t,)+tuple(spearmanr(v,r))))
A=[]; 
for e in ALL:
    if not e["D"]>0: continue
    k=e["D"]*1e3*np.pi/180/3600; Rn,Sn=gas_nodes(np.array(e["dr"])*k,np.array(e["ds"]),"linear"); A.append((mass_nodes(Rn,Sn)/(e["MHI"]*1e9),e["flag"],np.cos(np.deg2rad(e["inc"])),e["edge"]=="1",e["nr"],float(e["cc"])))
A=np.array(A); print("  all 568: median ratio %.2f; edge-on fits %.2f; flag 1 %.2f flag 2 %.2f; tilt<40 %.2f, 40-60 %.2f, >60 %.2f; cont-corrected %.2f, not %.2f"%(np.median(A[:,0]),np.median(A[A[:,3]==1,0]),np.median(A[A[:,1]==1,0]),np.median(A[A[:,1]==2,0]),np.median(A[A[:,2]>.766,0]),np.median(A[(A[:,2]<=.766)&(A[:,2]>.5),0]),np.median(A[A[:,2]<=.5,0]),np.median(A[A[:,5]==1,0]),np.median(A[A[:,5]==0,0])))
# mean inner sigma
print("  central-ring Sigma_HI median %.2f; radius last density / last speed ring %.2f"%(np.median([e["ds"][0] for e in ALL]),np.median(s.lastd)))
# ring to ring for other gas treatments
a,b=build(ring=-1),build(ring=-2); obs=np.log10(a.V/b.V)
for kw in (dict(),dict(taper="expo"),dict(taper="cut"),dict(normgas=True)):
    aa,bb=build(ring=-1,**kw),build(ring=-2,**kw); print("RINGS",kw," ".join("%s %+.4f"%(n,(obs-(forecast(k,aa)[0]-forecast(k,bb)[0])).mean()) for n,k in (("law",LC),("counted",CO),("tuned",TU))))
print("  ratio of last two radii median %.2f"%np.median(a.r/b.r))
io=np.rad2deg(np.arccos(np.sqrt(np.clip((s.ba**2-.04)/.96,0,1))))
# SPARC, last point against the point nearest r_last/1.33
import os; R={"law":[],"counted":[],"tuned":[],"obs":[]}
sp=load_sparc()
for i,n in enumerate(sp.name):
    t=np.array([[float(q) for q in k.split()[:6]] for k in open(GIV+"sparc_data/%s_rotmod.dat"%n) if not k.startswith("#") and k.strip()])
    j=np.argmin(abs(t[:,0]-t[-1,0]/np.median(a.r/b.r)))
    if j==len(t)-1 or t[j,0]<0.6*t[-1,0]: continue
    o=S(); o.r=t[[j,-1],0]; o.ug=t[[j,-1],3]*abs(t[[j,-1],3]); o.us=.5*(t[[j,-1],4]**2+t[[j,-1],5]**2); o.Ms=np.full(2,sp.Ms[i]); o.Mg=np.full(2,sp.Mg[i])
    ob=np.log10(t[-1,1]/t[j,1]); R["obs"].append(ob)
    for q,k in (("law",LC),("counted",CO),("tuned",TU)): l=forecast(k,o)[0]; R[q].append(ob-(l[1]-l[0]))
for q,v in R.items(): v=np.array(v); print("  SPARC ring-to-ring %-8s n %d mean %+.4f +- %.4f median %+.4f"%(q,len(v),v.mean(),v.std()/len(v)**.5,np.median(v)))
print("OWN SCATTER held fixed: gap CO-LC, CO-LA, TU-LC, TU-LA")
def gaps(s,**k):
    f={n:grade(v,s,**k) for n,v in (("LC",LC),("LA",LA),("CO",CO),("TU",TU))}; return "%+.1f %+.1f %+.1f %+.1f | LC A%+.3f B%+.3f s%.3f CO A%+.3f B%+.3f s%.3f"%(f["CO"]["L0"]-f["LC"]["L0"],f["CO"]["L0"]-f["LA"]["L0"],f["TU"]["L0"]-f["LC"]["L0"],f["TU"]["L0"]-f["LA"]["L0"],f["LC"]["A"],f["LC"]["B"],f["LC"]["s"],f["CO"]["A"],f["CO"]["B"],f["CO"]["s"])
for q in (0,.03,.036,.05,.079,.1,.12): print("  s=%.3f "%q,gaps(s,fixs=q))
print("ERROR SIZES")
for t,d in (("tilt 8 deg",dict(inc=8.)),("tilt 10 deg",dict(inc=10.)),("tilt 3 deg",dict(inc=3.)),("stars 0.1",dict(ds=.1)),("stars 0.25",dict(ds=.25)),("speed floor 8",dict(vfloor=8.))):
    old=dict(bl.ERR); bl.ERR.update(d); print("  %-14s"%t,gaps(s)); bl.ERR.update(old)
for t,d in (("shared /10",dict(ds=.01,dg=.004,dD=.002,dh=.01)),("shared stars 0.2",dict(ds=.2)),("shared gas 0.17",dict(dg=.17)),("shared halo 0.25",dict(dh=.25)),("shared halo 0.001",dict(dh=.001))):
    old=dict(bl.PRI); bl.PRI.update(d); print("  %-18s"%t,gaps(s)); bl.PRI.update(old)
print("MATCHES sep pct",np.percentile(s.sep,[50,90,100]),"arcsec; |dv| pct",np.percentile(abs(s.dv),[50,90,100]))
for i in np.where((s.sep>15)|(abs(s.dv)>60))[0]: e=E[s.name[i]]; q=pick(e); print("   ",s.name[i],e["alt1"],e["alt2"],q["sga"],"sep %.0f of %.0f, dv %.0f"%(s.sep[i],q["lim"],s.dv[i]))
nm=0; mis=[]
import re
for n in s.name:
    e=E[n]; q=pick(e); f=lambda t: re.sub(r"0*(\d+)",r"\1",re.sub(r"\s","",t.upper())); 
    if f(q["sga"]) in (f(e["alt1"]),f(e["alt2"])): nm+=1
    else: mis.append((e["alt1"],e["alt2"],q["sga"],round(q["sep"],1)))
print("names agree",nm,"of",len(s.name),"; others:",mis[:40])
print("dropped for z or light:",[(e["name"],e["alt2"],e["cands"][0]["sga"],e["cands"][0]["dv"],round(e["cands"][0]["sep"])) for e in ALL if 40<=e["inc"]<=80 and e["inter"]=="0" and e["ncand"] and pick(e) is None])
