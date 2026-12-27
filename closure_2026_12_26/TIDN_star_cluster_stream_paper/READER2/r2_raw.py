"""Second reader: hearts and flat edges from the raw lists, own code. Masses, tidal radii and ages: the older catalogue (tsv), joined by name. Nothing from the authors' programs is imported."""
import os, numpy as np, pandas as pd, pyarrow.parquet as pq
H=os.path.dirname(os.path.abspath(__file__)); X=os.path.join(H,"../../../_external_data"); r=np.radians
f=os.path.join(H,"../../../real_research/data/oc_hunt2024_clusters.tsv")
L=[l.rstrip("\n").split("\t") for l in open(f,encoding="latin-1") if l.strip() and l[0]!="#"]; T=pd.DataFrame(L[1:],columns=[s.strip() for s in L[0]])
for k in ("MassJ","r50Jpc","rJpc","logAge50","dist50","GLON","GLAT"): T[k]=pd.to_numeric(T[k],errors="coerce")
nm=lambda s:str(s).strip().replace(" ","_").lower(); T["k"]=T.Name.map(nm); T["ty"]=T.Type.str.strip(); T=T[T.ty=="o"].dropna(subset=["MassJ","rJpc","logAge50"]).drop_duplicates("k")
C=pq.read_table(os.path.join(X,"ocl3/clusters.parquet"),columns=["name","id","type","l","b","distance_50","split_cluster","merged_cluster"]).to_pandas(); C=C[(C.type=="o")&~C.split_cluster&~C.merged_cluster]; C["k"]=C.name.map(nm); C=C.merge(T,on="k")
dl=(C.l-C.GLON+180)%360-180; C=C[(np.hypot(r(dl)*np.cos(r(C.b)),r(C.b-C.GLAT))*C.distance_50<C.rJpc)&(abs(np.log(C.distance_50/C.dist50))<.2)&(C.logAge50>8)&(C.MassJ>0)]
M=pq.read_table(os.path.join(X,"ocl3/members.parquet"),columns=["id","l","b","probability","phot_g_mean_mag"]).to_pandas(); M=M[M.id.isin(C.id)].merge(C[["id","l","b","distance_50","rJpc"]].rename(columns=dict(l="l0",b="b0")),on="id")
a,d,a0,d0=r(M.l),r(M.b),r(M.l0),r(M.b0); den=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-a0)      # tangent plane
s=(M.distance_50/M.rJpc).values; M["p"]=(np.cos(d)*np.sin(a-a0)/den).values*s; M["q"]=((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a-a0))/den).values*s
M=M[np.hypot(M.p,M.q)<1]; n=M.groupby("id").size(); C=C[C.id.isin(n[n>=20].index)].sort_values("id").reset_index(drop=True); G={i:g for i,g in M.groupby("id")}
Rs=8178.; x=C.distance_50*np.cos(r(C.b))*np.cos(r(C.l))-Rs; y=C.distance_50*np.cos(r(C.b))*np.sin(r(C.l)); el=np.stack([-np.sin(r(C.l)),np.cos(r(C.l))]); f=np.degrees(np.arccos(np.clip(abs((x*el[0]+y*el[1])/np.hypot(x,y)),0,1))).values; z=(C.distance_50*np.sin(r(C.b))+20).values
print("clusters",len(C),"stars",int(n[n>=20].sum()),"; heavier than 2,200 suns:",int((C.MassJ>2200).sum()),"; middle |z|",round(float(np.median(abs(z)))),"pc")
def shape(p,q,mid="median",R=1.):
    if mid=="median": a,b=np.median(p),np.median(q)
    elif mid=="mean":
        a,b=np.median(p),np.median(q)
        for _ in range(15): k=np.hypot(p-a,q-b)<.5; a,b=(p[k].mean(),q[k].mean()) if k.any() else (a,b)
    elif mid=="none": a=b=0.
    p,q=p-a,q-b; R2=np.maximum(p*p+q*q,1e-14); rr=R2**.5; c=(p*p-q*q)/R2; m=lambda k:(c[k].mean(),k.sum()) if k.any() else (np.nan,0)
    return (rr*c).sum()/rr.sum(),.5*len(rr)*(R2.sum()/rr.sum()**2),*m(rr<.25),*m((rr>=.25)&(rr<.5)),*m(rr>=.5)
def wmean(v,var,k,B=200):
    k=k&np.isfinite(v)&np.isfinite(var); v,var=v[k],var[k]; t=.003
    for _ in range(30): w=1/(var+t); m=(w*v).sum()/w.sum(); t=np.clip(t*np.mean(np.minimum((v-m)**2/(var+t),9))/.985,1e-6,.3)
    z_=abs(v-m)/(var+t)**.5; w=w*np.where(z_<3,1,3/np.maximum(z_,1e-9)); g=np.random.default_rng(3); i=g.integers(0,len(v),(B,len(v))); return (w*v).sum()/w.sum(),((w*v)[i].sum(1)/w[i].sum(1)).std(),len(v)
def table(name,S,k0=None):
    S=np.array(S,float); k0=np.ones(len(S),bool) if k0 is None else k0; o=[]
    for lab,k in (("all",k0),("side <30",k0&(f<30)),("end on >60",k0&(f>60))):
        o.append(lab+": "+"; ".join("%s %+.4f+-%.4f"%(t,*wmean(S[:,j],v,k)[:2]) for t,j,v in (("Q",0,S[:,1]),("heart",2,.5/np.maximum(S[:,3],1)),("middle",4,.5/np.maximum(S[:,5],1)),("outer",6,.5/np.maximum(S[:,7],1)))))
    print(name,"(%d)"%k0.sum(),"\n   "+"\n   ".join(o),flush=True); return S
P=[(G[i].p.values,G[i].q.values,G[i].probability.values,G[i].phot_g_mean_mag.values) for i in C.id]
S0=table("middle = median (as the paper)",[shape(p,q) for p,q,_,_ in P]); table("middle = mean of the inner half",[shape(p,q,"mean") for p,q,_,_ in P]); table("middle = the catalogue's",[shape(p,q,"none") for p,q,_,_ in P])
nh=S0[:,3]; print("share of hearts drawn out along l: side %.3f of %d, end on %.3f of %d"%((S0[(f<30)&(nh>0),2]>0).mean(),((f<30)&(nh>0)).sum(),(S0[(f>60)&(nh>0),2]>0).mean(),((f>60)&(nh>0)).sum()))
big=C.MassJ.values>2200; table("heavier than 2,200 suns, beyond the made-up clusters",S0,big); table("up to 2,200 suns",S0,~big); w=1/(.5/np.maximum(nh,1)+.004); print("stars in hearts in clusters over 2,200 suns: %.2f of all; weight in the mean heart %.2f"%(nh[big].sum()/nh.sum(),w[big].sum()/w.sum()))
sure=[shape(*(v[t>=.5] for v in (p,q))) if (t>=.5).sum()>9 else (np.nan,)*8 for p,q,t,_ in P]; table("probability 0.5 or more",sure)
br=[shape(p[g<=np.median(g)],q[g<=np.median(g)]) for p,q,_,g in P]; table("brighter half of the stars",br)
for a_,b_ in ((0,60),(60,120),(120,1e4)): table("height %d to %d pc"%(a_,b_),S0,(abs(z)>=a_)&(abs(z)<b_))
# attack 1: does looking for the middle in few stars round a heart? made-up elliptic hearts, long axis 1.15, seen from the side, sizes and star numbers of the real clusters
g=np.random.default_rng(5); Z={m:[] for m in ("none","median","mean")}
for p,q,_,_ in P:
    n_=len(p); b=np.median(np.hypot(p,q))/.9; u=g.random(4*n_+50); R=b*np.sqrt(u/(1-u*.999)); t=g.random(len(R))*2*np.pi; pp,qq=R*np.cos(t)*1.15**.5,R*np.sin(t)/1.15**.5; k=np.hypot(pp,qq)<1; pp,qq=pp[k][:n_],qq[k][:n_]
    for m in Z: Z[m].append(shape(pp,qq,m))
for m in Z: table("MADE-UP ellipses 1.15, middle: "+m,Z[m])
