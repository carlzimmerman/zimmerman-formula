"""quick attacks: no mocks where not needed. who carries it, overlap with SPARC, tilts, matches"""
from sample import *
from sparc import load_sparc
from scipy.stats import spearmanr
import re
from sample import _all
s=build(); es=[e for e in _all if eligible(e)]
LC=("law",A0["canonical"]); LA=("law",A0["alt"]); CO=("counted",); TU=("tuned",)
q0=.2; iopt=np.rad2deg(np.arccos(np.sqrt(np.clip((s.ba**2-q0**2)/(1-q0**2),0,1)))); s.iopt=iopt
def q(s,t,**k):
    f={n:grade(v,s,**k) for n,v in (("LC",LC),("LA",LA),("CO",CO),("TU",TU))}
    print("%-44s n %3d | LC A%+.3f B%+.3f s%.3f | LA A%+.3f | CO A%+.3f B%+.3f s%.3f | TU A%+.3f B%+.3f | gap CO-LC %+.1f CO-LA %+.1f TU-LC %+.1f TU-LA %+.1f"%(t,len(s.r),f["LC"]["A"],f["LC"]["B"],f["LC"]["s"],f["LA"]["A"],f["CO"]["A"],f["CO"]["B"],f["CO"]["s"],f["TU"]["A"],f["TU"]["B"],f["CO"]["L0"]-f["LC"]["L0"],f["CO"]["L0"]-f["LA"]["L0"],f["TU"]["L0"]-f["LC"]["L0"],f["TU"]["L0"]-f["LA"]["L0"])); return f
f0=q(s,"main")
# overlap with SPARC
full=load_sparc(qmax=3,incmin=0); norm=lambda n: re.sub(r"^(NGC|UGC|IC|DDO|UGCA)0*",r"\1",n.replace(" ","").upper())
sp={norm(n):i for i,n in enumerate(full.name)}; ov=[]
for i,e in enumerate(es):
    for a in (e["alt1"],e["alt2"]):
        if norm(a) in sp: ov.append((i,sp[norm(a)]))
alls=[(e["name"],a) for e in _all for a in (e["alt1"],e["alt2"]) if norm(a) in sp]
print("SPARC galaxies by name: in the 568:",len(alls),alls); 
for i,j in ov: print("  %-10s V %.0f/%.0f  tilt %.0f/%.0f (star %.0f)  D %.1f/%.1f  Mstar %.2f/%.2f Mgas %.2f/%.2f r %.1f/%.1f"%(full.name[j],s.V[i],full.V[j],s.incm[i],full.inc[j],iopt[i],s.D[i],full.D[j],np.log10(s.Ms[i]),np.log10(full.Ms[j]),np.log10(s.Mg[i]),np.log10(full.Mg[j]),s.r[i],full.r[j]))
m=np.ones(len(s.r),bool); m[[i for i,_ in ov]]=False; q(sub(s,m),"without SPARC galaxies")
# leave-one-out
L=[]
for i in range(len(s.r)):
    m=np.ones(len(s.r),bool); m[i]=False; o=sub(s,m); a=grade(LC,o);c=grade(CO,o); al=grade(LA,o); L.append((a["A"],a["B"],c["B"],c["L0"]-a["L0"],c["L0"]-al["L0"],al["A"]))
L=np.array(L); base=(f0["LC"]["A"],f0["LC"]["B"],f0["CO"]["B"],f0["CO"]["L0"]-f0["LC"]["L0"],f0["CO"]["L0"]-f0["LA"]["L0"],f0["LA"]["A"])
for k,t in enumerate(("LC A","LC B","CO B","gap CO-LC","gap CO-LA")):
    o=np.argsort(abs(L[:,k]-base[k]))[::-1][:6]; print(t,"base %+.3f range %+.3f..%+.3f"%(base[k],L[:,k].min(),L[:,k].max()),[(s.name[i],round(L[i,k]-base[k],3)) for i in o])
y=ingredients(LC,s)[0]; med=np.median(y); sd=1.4826*np.median(abs(y-med))
for c in (4,3,2.5): q(sub(s,abs(y-med)<c*sd),"clip law misses at %.1f robust sd"%c)
yc=ingredients(CO,s)[0]; xc=ingredients(CO,s)[1]; rr=yc-np.polyval(np.polyfit(xc,yc,1),xc); sdc=1.4826*np.median(abs(rr-np.median(rr))); q(sub(s,abs(rr-np.median(rr))<3*sdc),"clip counted-halo misses at 3 robust sd")
q(sub(s,(s.gr>0)&(s.gr<1.2)),"drop impossible colour"); q(sub(s,(s.gr>0)&(s.gr<1.2)&(s.r/s.Rd>2)),"drop impossible colour, ring inside 2 lengths")
# tilts
def retilt(s,i,m=None):
    o=S(); o.__dict__.update(s.__dict__); o.V=s.V*np.sin(np.deg2rad(s.inc))/np.sin(np.deg2rad(i)); o.inc=i.copy(); return o if m is None else sub(o,m)
q(retilt(s,np.maximum(iopt,5.),(iopt>=40)&(iopt<=80)),"starlight tilts, starlight 40-80")
q(sub(s,(iopt>=40)&(iopt<=80)),"gas tilts, starlight also 40-80")
av=(s.inc+iopt)/2; q(retilt(s,av,(av>=40)&(av<=80)),"mean tilt, 40-80")
es2=[e for e in _all if eligible(e,20,90)]; s2=build(es=es2); io2=np.rad2deg(np.arccos(np.sqrt(np.clip((s2.ba**2-q0**2)/(1-q0**2),0,1))))
q(retilt(s2,io2,(io2>=40)&(io2<=80)),"all gas tilts, starlight tilt 40-80 & used"); q(sub(s2,(io2>=40)&(io2<=80)),"all gas tilts used, starlight tilt selects 40-80")
q(retilt(s2,io2,(io2>=50)&(io2<=75)),"starlight tilt 50-75 used")
for a,b in ((40,50),(50,60),(60,80)): q(sub(s,(s.incm>=a)&(s.incm<b)),"gas tilt %d-%d"%(a,b))
q(sub(s,s.incm>=50),"gas tilt >=50")
# spearman of residuals
lm=np.log10(s.Ms+s.Mg); fg=s.Mg/(s.Ms+s.Mg); yL=y-np.polyval(np.polyfit(lm,y,1),lm)
for t,v in (("mass",lm),("gas share",fg),("size at fixed mass",np.log10(s.Rd)-np.polyval(np.polyfit(lm,np.log10(s.Rd),1),lm)),("surface density",np.log10(s.Ms/s.Rd**2)),("gas pull share",s.ug/(s.ug+s.us)),("distance",s.D),("accel",np.log10((s.ug+s.us)/s.r)),("gas tilt",s.incm),("star tilt",iopt),("rings",s.nr),("beams",s.rkin/s.bmaj),("r/Rd",s.r/s.Rd),("last slope",s.dv12),("colour",s.gr)):
    r,p=spearmanr(v,y); r2,p2=spearmanr(v[iopt>45],y[iopt>45]); print("  spearman law miss vs %-20s %+.2f p %.3f | star tilt>45: %+.2f p %.3f"%(t,r,p,r2,p2))
