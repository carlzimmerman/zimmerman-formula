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
r=(D30[i]-rho*4/3*np.pi*30**3)/ex; S["ret"]=r
z=np.load(EXT+"/ktp1/sc/simbase.npz"); hu=z["cen"]&(z["lm"]>=10.6); LU=np.log10(z["M"][hu].astype(float)); cc_=np.load(EXT+"/lhl1/um_cen.npz")["all_"]; o_=np.argsort(-ms); L_=np.zeros(len(ms)); L_[o_]=np.interp(np.arange(1,len(ms)+1)*(250/.678)**3/(bx/1e3)**3,np.arange(1,len(cc_)+1),cc_,right=0.); hs=cen&(L_>=10.6); LS_=np.log10(np.maximum(hd["virial_quantities.m200c"][:][p[hs]],1))
f_=lambda T,lo,hi,c:cls(T,c)&(T["lM"]>=lo)&(T["lM"]<hi)
for c in "PA":
  for lo,hi in ((12.,12.5),(12.5,13.),(13.,13.5),(13.5,15.)):
    k,ku=f_(S,lo,hi,c),f_(U,lo,hi,c); nS,nU=((LS_>=lo)&(LS_<hi)).sum(),((LU>=lo)&(LU<hi)).sum(); b=np.digitize(U["x"][ku],XB)-1; o=U["orp"][ku]; w=np.where(o,QS["main"](U["d"][ku]),1.); bs=np.digitize(S["x"][k],XB)-1
    A,B,C_=np.bincount(bs,minlength=4)/nS,np.bincount(b,w,4)/nU,np.bincount(b[~o],minlength=4)/nU; print(c,lo,hi,"hosts",nS,nU,"Simba per host over UM q-main",(A/B).round(2),"+-",(1/np.sqrt(np.maximum(np.bincount(bs,minlength=4),1))).round(2),"over UM others",(A/C_).round(2))
    y,n=data(S,k); e=np.maximum(1/np.sqrt(6*np.maximum(n,1))*1.3,.02); m=model(U,ku,"main"); u2=U["u2"][ku]; l=np.bincount(b[o],u2[o],4)/np.bincount(b[o],minlength=4); ms_=np.maximum(B-A,0); zz=(np.exp(2*y)*A+ms_*l)/(A+ms_); print("     t,K,chi2",np.round(fit(y,m,e),2),"missing back at recipe",np.round(fit(.5*np.log(zz),m,e),2))
print("extreme: Simba holds none of the lost kind; ALL lost ones (q main) added on top")
for c in "PA":
    ks,ku=cls(S,c),cls(U,c); y,n=data(S,ks); e=berr(S,ks); m=model(U,ku,"main"); b=np.digitize(U["x"][ku],XB)-1; o=U["orp"][ku]; w=np.where(o,QS["main"](U["d"][ku]),1.); u2=U["u2"][ku]; st=~o&(U["ret"][ku]<.25)
    for lab,sel in (("recipe",o),("stripped",st)): l=np.bincount(b[sel],u2[sel],4)/np.bincount(b[sel],minlength=4); ad=np.bincount(b[o],w[o],4)/nu; zz=(np.exp(2*y)*n/nh+ad*l)/(n/nh+ad); print(c,lab,np.round(fit(.5*np.log(zz),m,e),2))
# rank match in hosts 12.5-13, .15-.75, class P-like masses
rng=np.random.default_rng(1)
for lmn in (9.95,10.6):
    g_=lambda T:(T["d"]>40)&(T["lM"]>12.5)&(T["lM"]<13)&(T["x"]>.15)&(T["x"]<.75)&(T["ls"]>lmn); k,ku=g_(S),g_(U); w=np.where(U["orp"],QS["main"](U["d"]),1.); ret=np.where(U["orp"],0.,U["ret"]); 
    for fr in (.1,.25,.33):
        idx=np.flatnonzero(ku); od=idx[np.argsort(ret[idx])]; cw=np.cumsum(w[od])/w[od].sum(); t=od[cw<=fr]; v=np.sqrt(np.average(U["u2"][t],weights=w[t])); q=np.quantile(r[k],fr); s_=k&(r<=q); x=S["u2"][s_]; er=np.std([np.sqrt(rng.choice(x,len(x)).mean()) for _ in range(500)]); print("sat above",lmn,"most stripped share",fr,"UM %.2f"%v,"Simba %.2f +- %.2f"%(np.sqrt(x.mean()),er),len(x),"Simba median own inner dark mass %.2f"%np.median(r[s_]))
