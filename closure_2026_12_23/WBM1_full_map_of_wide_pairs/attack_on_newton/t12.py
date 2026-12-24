from lib import *
import csv
H.models()
Z=np.load("WORK/wbaudit/blind/stars_far.npz"); Zn=np.load("WORK/wbaudit/blind/stars_near.npz")
for s,S in(("U",Zn),("R",Z)):
    c=cat(s); R=real(s); gN,vt=W.arr(c); M=c["M1_msun"]+c["M2_msun"]; raw=cat(s+"_raw")
    assert np.all(S["source_id1"]==c["source_id1"])
    b=S["parallax_offset1"]; cr=np.load(CATS)["b%s1"%s]
    print(s,"offset table vs used max diff",abs(b-cr).max(),"median",np.median(b),"d ratio cor/raw",np.median(c["d_pc"]/raw["d_pc"]),"vt ratio",np.median(vt/W.arr(raw)[1]))
    p1=S["parallax1"]-S["parallax_offset1"]; p2=S["parallax2"]-S["parallax_offset2"]; dd=500/p1+500/p2; k=4.74047*dd*np.hypot(S["pmra1"]-S["pmra2"],S["pmdec1"]-S["pmdec2"])/1000
    th=np.degrees(np.hypot(np.radians(S["ra1"]-S["ra2"])*np.cos(np.radians(S["dec1"])),np.radians(S["dec1"]-S["dec2"])))*3600; print("  own v / catalogue v: median, max dev",np.median(k/c["v_perp_kms"]),np.abs(k/c["v_perp_kms"]-1).max()," sep",np.median(th/p1/c["sep_kAU"]), np.abs(th/p1/c["sep_kAU"]-1).max())
    rv=np.isfinite(S["radial_velocity1"])&np.isfinite(S["radial_velocity2"]); drv=abs(S["radial_velocity1"]-S["radial_velocity2"]); sg=np.hypot(S["radial_velocity_error1"],S["radial_velocity_error2"]); vc=c["v_perp_kms"]/vt; lim=np.maximum(3*sg,3*vc); print("  both RV: %.3f; near the RV line (>0.7 of it) %.4f of those; 3sig dominates %.2f"%(rv.mean(),np.mean((drv>.7*lim)[rv]),np.mean((sg>vc)[rv])))
    # field at the place
    l,bb,dp=np.radians(c["l_gal"]),np.radians(c["b_gal"]),c["d_pc"]; x=8200-dp*np.cos(bb)*np.cos(l); Rg=np.hypot(x,dp*np.cos(bb)*np.sin(l)); zz=abs(dp*np.sin(bb)); Kz=2*np.pi*6.674e-11*(50*np.minimum(zz/300,1))*1.989e30/3.0857e16**2+2*0*zz; ge=1.778e-10*8200/Rg; g=np.hypot(ge,Kz+4*np.pi*6.674e-11*.012*1.989e30/3.0857e16**3*zz*3.0857e16)
    print("  field / solar: median %.3f, 5-95 %s"%(np.median(g)/1.778e-10,np.round(np.percentile(g,[5,95])/1.778e-10,3)))
    for f in("canonical","alt"):
        o=[]
        for p in(0,-.03,-.05,-.07):
            q=(M/1.4)**p; o.append([round(np.mean([H.gamma_fit(gN*q*q,vt/q,f,np.random.default_rng(i))[0] for i in range(6)]),4)]+([round(np.mean([H.gamma_fit(gN*q*q,vt/q,f,np.random.default_rng(i),m)[0] for i in range(6)]),4) for m in(raw["d_pc"]<375,raw["d_pc"]>=375)] if s=="R" else []))
        print("  WBJ1 gamma",f,"mass trend p=0,-.03,-.05,-.07 (all, near, far):",o,flush=True)
