"""ring-to-ring test, tilt against mass, gas-profile bookkeeping, starlight scales, halo relations (no mocks)"""
from sample import *
s=build(); LC=("law",A0["canonical"]); LA=("law",A0["alt"]); CO=("counted",); TU=("tuned",)
q0=.2; tl=lambda ba: np.rad2deg(np.arccos(np.sqrt(np.clip((ba**2-q0**2)/(1-q0**2),0,1))))
s.iopt=tl(s.ba); lm=np.log10(s.Ms+s.Mg)
def se(v): return "%+.4f +- %.4f (median %+.4f)"%(v.mean(),v.std(ddof=1)/len(v)**.5,np.median(v))
print("RING TO RING: log V(last)/V(one further in), same galaxy")
for j in (-1,-2):
    pass
a,b=build(ring=-1),build(ring=-2)
obs=np.log10(a.V/b.V); print(" measured",se(obs), " tilt-only part",se(np.log10(np.sin(np.deg2rad(b.inc))/np.sin(np.deg2rad(a.inc)))))
for n,k in (("law",LC),("law alt",LA),("counted",CO),("tuned",TU)):
    p=forecast(k,a)[0]-forecast(k,b)[0]; d=obs-p; g=(a.eV<15)&(b.eV<15); print(" forecast %-8s %+.4f  measured-forecast %s | errors<15 km/s n %d %s"%(n,p.mean(),se(d),g.sum(),se(d[g])))
    for q in (3,4,5): 
        m=(a.nr==q) if q<5 else a.nr>=5; print("     rings %d%s n %d %s ; flag1 %s"%(q,"+" if q==5 else "",m.sum(),se(d[m]),se(d[m&(a.flag==1)])))
print(" Vrot/Vcirc last: ",se(np.log10(build(vrot=True).V/a.V)))
print("mean tilt last-minus-inner", np.mean(a.inc-b.inc), " sigma change",)
print("TILT AGAINST MASS (gas minus starlight, deg)"); d=s.incm-s.iopt
for lo,hi in ((8,9),(9,9.5),(9.5,10),(10,10.5),(10.5,11.5)):
    m=(lm>=lo)&(lm<hi); print("  %.1f-%.1f n %d mean %+.1f med %+.1f sd %.1f; dlogV %s"%(lo,hi,m.sum(),d[m].mean(),np.median(d[m]),d[m].std(),se(np.log10(np.sin(np.deg2rad(s.inc[m]))/np.sin(np.deg2rad(np.maximum(s.iopt[m],10))))[s.iopt[m]>30])))
def q(s,t,extra=()):
    ks=dict(LC=LC,LA=LA,CO=CO,TU=TU); ks.update({str(k):k for k in extra}); f={n:grade(v,s) for n,v in ks.items()}
    print("%-46s n %3d | LC A%+.3f B%+.3f s%.3f | LA A%+.3f | CO A%+.3f B%+.3f | TU A%+.3f B%+.3f | gap CO-LC %+.1f CO-LA %+.1f TU-LC %+.1f TU-LA %+.1f"%(t,len(s.r),f["LC"]["A"],f["LC"]["B"],f["LC"]["s"],f["LA"]["A"],f["CO"]["A"],f["CO"]["B"],f["TU"]["A"],f["TU"]["B"],f["CO"]["L0"]-f["LC"]["L0"],f["CO"]["L0"]-f["LA"]["L0"],f["TU"]["L0"]-f["LC"]["L0"],f["TU"]["L0"]-f["LA"]["L0"]))
    for k in extra: g=f[str(k)]; print("      %-22s A%+.3f B%+.3f s%.3f gap to LC %+.1f to LA %+.1f"%(k,g["A"],g["B"],g["s"],g["L0"]-f["LC"]["L0"],g["L0"]-f["LA"]["L0"]))
print("GAS"); print(" catalogue gas / profile gas by D_HI: D_HI relation log D=0.506 logM-3.293 :"); 
E={e["name"]:e for e in ALL}; dh=np.array([E[n]["DHI"] for n in s.name]); mh=s.Mg/1.33; g=dh>0
print("   D_HI measured minus relation, from total mass %s; from profile mass %s"%(se(np.log10(dh[g])-(0.506*np.log10(mh[g])-3.293)),se(np.log10(dh[g])-(0.506*np.log10(s.Mprof[g]/1.33)-3.293))))
q(s,"main"); q(build(normgas=True),"gas profile raised to the listed gas mass"); q(build(taper="expo"),"gas carried on beyond last ring, exponential"); q(build(taper="cut"),"gas cut at last ring")
o=build(); o.Mg=o.Mprof; q(o,"ordinary mass from profile gas, not listed"); q(build(geom=1.38),"gas x1.38")
for f in (1.07/1.,1.15,1.25): q(build(fstar=f),"molecular gas as %.0f%% of stars, on the stars"%(100*f-100))
q(build(kd=1/1.678),"disc length = half-light/1.678")
print("STARS (own scales, from memory)")
Lr=lambda g,r,z,D: 10**(0.4*(4.65-r+5*np.log10(D*1e6/10)))
Lz=lambda g,r,z,D: 10**(0.4*(4.51-z+5*np.log10(D*1e6/10)))
T={"Bell+03 g-r, r band, less 0.15 (Kroupa)":lambda g,r,z,D: Lr(g,r,z,D)*10**(-0.306+1.097*np.clip(g-r,0,1.1)-0.15),
"Roediger&Courteau15 BC03 g-r, r band":lambda g,r,z,D: Lr(g,r,z,D)*10**(-0.792+1.629*np.clip(g-r,0,1.1)),
"Roediger&Courteau15 FSPS g-r, r band":lambda g,r,z,D: Lr(g,r,z,D)*10**(-0.647+1.497*np.clip(g-r,0,1.1)),
"Zibetti+09 g-r, r band":lambda g,r,z,D: Lr(g,r,z,D)*10**(-0.840+1.654*np.clip(g-r,0,1.1)),
"Taylor+11 (g-i from g-r x1.35), i~r-0.35(g-r)":lambda g,r,z,D: 10**(-0.68+0.70*1.35*np.clip(g-r,0,1.1)+0.4*(4.58-(r-0.35*np.clip(g-r,0,1.1))+5*np.log10(D*1e6/10)))}
for t,f in T.items():
    o=build(mstar=f); print("   shift against main: mean %+.3f, slope with log Mstar %+.3f"%(np.log10(o.Ms/s.Ms)[s.gr>0].mean(),np.polyfit(np.log10(s.Ms)[s.gr>0],np.log10(o.Ms/s.Ms)[s.gr>0],1)[0])); q(o,t)
print("HALOS"); q(s,"other halo relations",(("moster",),("behroozi",),("lightgas",0.2),("lightgas",0.3),("shift",-0.1),("shift",-0.2),("shift",-0.3)))
