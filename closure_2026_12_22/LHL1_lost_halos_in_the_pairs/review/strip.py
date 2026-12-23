import sys; sys.argv=["x"]; sys.dont_write_bytecode=True; sys.path.insert(0,"..")
from lhl1_simba import *; import h5py; from scipy.spatial import cKDTree
W="./"
U=um(); S,nh,vs=simba(); nu=len(np.load(EXT+"/lhl1/um_cen.npz")["lm"])
try: UU=np.load(W+"umm.npz"); mm,mp=UU["m"],UU["mp"]
except Exception:
    DT=np.dtype([('id','i8'),('descid','i8'),('upid','i8'),('flags','i4'),('updist','f4'),('pos','f4',6),('vmp','f4'),('lvmp','f4'),('mp','f4'),('m','f4'),('v','f4'),('r','f4'),('rank1','f4'),('rank2','f4'),('ra','f4'),('rarank','f4'),('A_UV','f4'),('sm','f4'),('icl','f4'),('sfr','f4'),('obs_sm','f4'),('obs_sfr','f4'),('obs_uv','f4'),('empty','f4')])
    d=np.memmap(EXT+"/universemachine_dr1_bolshoip/sfr_catalog_0.842842.bin",DT,"r"); g=[]
    for i in range(0,len(d),2000000): x=d[i:i+2000000]; g.append(np.array(x[(x["obs_sm"]>10**9.5)&((x["flags"]&16)==0)]))
    g=np.concatenate(g); q,j=cKDTree(g["pos"][:,:3]).query(U["P"]); assert q.max()<1e-5; mm,mp=g["m"][j],g["mp"][j]; assert ((g["flags"][j]&8>0)==U["orp"]).all(); np.savez(W+"umm.npz",m=mm,mp=mp)
U["ret"]=mm/mp
f=h5py.File(EXT+"/simba_m100n1024_s50_caesar/m100n1024_140.hdf5","r"); g,hd,at=f["galaxy_data"],f["halo_data/dicts"],f["simulation_attributes"].attrs; a=float(at["scale_factor"]); bx=float(at["boxsize"])
pos=g["pos"][:]; q,i=cKDTree(pos).query(S["P"]/3*bx); assert q.max()<1.; D30=g["dicts/masses.dm_30kpc"][:]; ms=g["dicts/masses.stellar"][:]; cen=g["central"][:].astype(bool); p=g["parent_halo_index"][:]; h=S["host"]
M2=10**S["lM"]; R2=S["d"]/S["x"]; vq=lambda n:hd["virial_quantities."+n][:][p[h]]; M25,R25=vq("m2500c"),vq("r2500c")*a; s=np.minimum(ms[h],.5*M25)
cc=inv(lambda c:m_(c*R25/R2)/m_(c),(M25-s)/(M2-s),.5,60.); rs=R2/cc; rho=.84*(M2-s)/(4*np.pi*m_(cc)*S["d"]*(S["d"]+rs)**2)
lm=np.log10(ms); kc=cen&(ms>10**9.8); b=np.arange(9.8,12.2,.1); md=np.array([np.median(D30[kc&(np.abs(lm-x)<.1)]) for x in b]); ex=np.interp(lm[i],b,md)
sc=np.array([np.std(np.log10(D30[kc&(np.abs(lm-x)<.1)])) for x in b[:12]]); print("scatter of centrals' dark mass inside 30 kpc, dex",sc.round(2))
print("host dark mass inside 30 kpc at the satellite over a central's own: percentiles",np.percentile(rho*4/3*np.pi*30**3/ex,[5,50,95]).round(2))
for ap,nm in ((30.,"30 kpc physical"),(30*a,"30 kpc comoving")):
    r=(D30[i]-rho*4/3*np.pi*ap**3)/ex; S["ret"]=r
    print("#####",nm)
    for c in "PA":
        ks,ku=cls(S,c),cls(U,c); bs=np.digitize(S["x"][ks],XB)-1; bu=np.digitize(U["x"][ku],XB)-1; o=U["orp"][ku]; R=r[ks]; RU=U["ret"][ku]
        print("==",c,"Simba own dark mass within 30 kpc over a central's: 5 25 50 75 95 by bin",[np.percentile(R[bs==j],[5,25,50,75,95]).round(2).tolist() for j in range(4)])
        print("  share of Simba below .5, below .3:",[(round((R[bs==j]<.5).mean(),2),round((R[bs==j]<.3).mean(),2)) for j in range(4)])
        print("  UM others share kept <.133 / <.25:",[(round((RU[~o&(bu==j)]<.133).mean(),2),round((RU[~o&(bu==j)]<.25).mean(),2)) for j in range(4)])
        w=np.where(o,QS["main"](U["d"][ku]),1.); str_=np.bincount(bu,w*(o|(RU<.133)),4)/nu; print("  per central x1e3: UM lost(q)+stripped",(str_*1e3).round(1),"Simba <.5",(np.bincount(bs[R<.5],minlength=4)/nh*1e3).round(1),"Simba all",(np.bincount(bs,minlength=4)/nh*1e3).round(1),"UM all q",(np.bincount(bu,w,4)/nu*1e3).round(1))
        sp=lambda T,k,b,j:(round(float(np.sqrt(T["u2"][k][b==j].mean())),2),int((b==j).sum()))
        med=np.median(R); 
        for lab,sel in (("low half",R<med),("lowest quarter",R<np.quantile(R,.25)),("high half",R>=med)):
            idx=np.flatnonzero(ks)[sel]; print("  Simba speed",lab,[(round(float(np.sqrt(S["u2"][idx][bs[sel]==j].mean())),2),int((bs[sel]==j).sum())) for j in range(4)])
        idx=np.flatnonzero(ku)
        for lab,sel in (("UM others <.133",~o&(RU<.133)),("UM others <.25",~o&(RU<.25)),("UM others >.25",~o&(RU>.25)),("lost",o)): print("  ",lab,[(round(float(np.sqrt(U["u2"][idx][sel&(bu==j)].mean())),2),int((sel&(bu==j)).sum())) for j in range(4)])
# host 12.5-13, x .15-.75
print("#### hosts 12.5 to 13, 0.15 to 0.75 radii"); r=(D30[i]-rho*4/3*np.pi*30**3)/ex
for lmn in (9.95,10.6):
    f_=lambda T:(T["d"]>40)&(T["lM"]>12.5)&(T["lM"]<13)&(T["x"]>.15)&(T["x"]<.75)&(T["ls"]>lmn)
    k,ku=f_(S),f_(U); o=U["orp"]; sq=lambda T,m:(round(float(np.sqrt(T["u2"][m].mean())),2),int(m.sum()))
    er=lambda m:float(np.std([np.sqrt(np.random.default_rng(z).choice(S["u2"][m],m.sum()).mean()) for z in range(300)]))
    print("sat above",lmn,"Simba all",sq(S,k),"+-%.2f"%er(k),"lowest quarter of own dark mass",sq(S,k&(r<np.quantile(r[k],.25))),"+-%.2f"%er(k&(r<np.quantile(r[k],.25))),"below .5",sq(S,k&(r<.5)),"| UM others",sq(U,ku&~o),"<.133",sq(U,ku&~o&(U["ret"]<.133)),"<.25",sq(U,ku&~o&(U["ret"]<.25)),"lost",sq(U,ku&o))
    # numbers per host of this mass, using hosts that are centrals above 10.6
    hs=np.unique(S["host"]); cS=np.flatnonzero(cen); MS=hd["virial_quantities.m200c"][:][p[cS]]; lc=np.zeros(len(ms)); 
    print("   numbers per volume, UM all (q main)",round((np.where(o,QS['main'](U['d']),1.)*ku).sum()/(250/.678)**3*vs,1),"UM others",round((ku&~o).sum()/(250/.678)**3*vs,1),"Simba",int(k.sum()))
# t of the stripped survivors in class P, and refit with missing at stripped speed
for c in "PA":
    ks,ku=cls(S,c),cls(U,c); y,n=data(S,ks); e=berr(S,ks); m=model(U,ku,"main"); b=np.digitize(U["x"][ku],XB)-1; o=U["orp"][ku]; RU=U["ret"][ku]; u2=U["u2"][ku]; w=np.where(o,QS["main"](U["d"][ku]),1.)
    st=~o&(RU<.25); s2=np.bincount(b[st],u2[st],4)/np.bincount(b[st],minlength=4); print(c,"speeds of stripped (<.25)",np.sqrt(s2).round(3),np.bincount(b[st],minlength=4))
    F=fac(U)[ku]; tq=[]
    # t that would give lost ones the stripped speed, count weighted
    W_=np.bincount(b[o],w[o],4); tgt=(W_*s2).sum()/W_.sum(); tv=[(np.bincount(b[o],w[o]*u2[o]*(1+t*F[o])**2,4).sum()/W_.sum()) for t in TG]; print("   t at which lost ones move like stripped ones:",TG[int(np.argmin(np.abs(np.array(tv)-tgt)))])
    miss=np.maximum(np.bincount(b,w,4)/nu-n/nh,0); lo=np.bincount(b[o],u2[o],4)/np.bincount(b[o],minlength=4)
    for lab,sp in (("stripped speed",s2),("recipe",lo)):
        z=(np.exp(2*y)*n/nh+miss*sp)/(n/nh+miss); print("   missing at",lab,"t,K,chi2",np.round(fit(.5*np.log(z),m,e),2))
