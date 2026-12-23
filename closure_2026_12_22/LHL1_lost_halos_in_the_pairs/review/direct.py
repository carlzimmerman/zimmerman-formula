"""Simba's own lone pairs through MGP1's selection, compared with UM's skies"""
import os,sys,math,json; L=".."
sys.dont_write_bytecode=True; sys.argv=["x"]; sys.path.insert(0,L)
import numpy as np, h5py; import lhl1_pairs as Q; from lhl1_pairs import ML,WS,EXT,LS,SIMR,TT,qw; import lhl1_simba as Z
f=h5py.File(EXT+"/simba_m100n1024_s50_caesar/m100n1024_140.hdf5","r"); g,hd,at=f["galaxy_data"],f["halo_data/dicts"],f["simulation_attributes"].attrs
a=float(at["scale_factor"]); bx=float(at["boxsize"]); ms=g["dicts/masses.stellar"][:]; al=np.load(LS+"/um_cen.npz")["all_"]; o=np.argsort(-ms); lm=np.zeros(len(ms)); lm[o]=np.interp(np.arange(1,len(ms)+1)*(250/.678)**3/(bx/1e3)**3,np.arange(1,len(al)+1),al,right=0.)
k=lm>9.95; p=g["parent_halo_index"][:]; M=hd["virial_quantities.m200c"][:][p]; S=dict(P=g["pos"][:][k]/bx*100.,V=g["vel"][:][k].astype(float),lm=lm[k],M=M[k],cen=g["central"][:][k].astype(bool),ssfr=np.zeros(k.sum()))
z,gb=Q.prep(); D={x:y for x,y in np.load(f"{EXT}/opr12/desi_0.npz").items()}; D["W"]=float(D["W"])
cell=lambda T:np.clip(((np.log10(10**T["l1"]+10**T["l2"])-10.8)/.2).astype(int),0,5)+6*np.digitize(T["R"],ML.RG[1:-1]); A=np.bincount(cell(D),minlength=24)
def wid(T,w): b=np.bincount(cell(T),w,24); w=w*np.divide(A,b,out=np.zeros(24),where=b>0)[cell(T)]; return ML.widths(T,w)[0][0],w
dw=ML.widths(D)[0][0]; print("DESI",dw.round(0),"n",np.histogram(D["R"],ML.RG)[0])
# UM
sb=ML.simbase; U={}
for t in (0.,1.,1.56):
    h=dict(gb,V=gb["V"]+(z["V"]-gb["V"])*t); ML.simbase=lambda:h; T=ML.sim(seed=1,**SIMR["main"]); o_=z["orp"][T["a"]]|z["orp"][T["b"]]
    sat=~(gb["cen"][T["a"]]&gb["cen"][T["b"]]); rb=np.digitize(T["R"],ML.RG)-1
    for q in ("one","main"):
        w=np.where(o_,qw(q,T["d"]),1.); s,ww=wid(T,w); U[q,t]=s; x=np.log10(gb["M"]); mm=np.maximum(gb["M"][T["a"]],gb["M"][T["b"]])
        print(f"UM q {q} t {t}:",s.round(0),"n",np.bincount(rb,minlength=4),"lost share",[round(np.average(o_[rb==i],weights=ww[rb==i]),3) for i in range(4)],"not both central",[round(np.average(sat[rb==i],weights=ww[rb==i]),3) for i in range(4)],"mean M(1e13)",[round(np.average((gb['M'][T['a']]+gb['M'][T['b']])[rb==i],weights=ww[rb==i])/1e13,2) for i in range(4)],flush=True)
# Simba
ML.BOX=100.; ML.K2=1e3*a/.68; ML.HZ=68*float(at["E_z"])/1e3; ML.simbase=lambda:S; N=20; TS=[]
for sd in range(1,N+1):
    T=ML.sim(seed=sd,**SIMR["main"]); TS.append(T)
J={x:np.concatenate([T[x] for T in TS]) for x in ("R","dv","l1","l2","a","b","d")}; J["W"]=TS[0]["W"]; n=len(J["R"])
s0,w0=wid(J,np.ones(n)); X=S["P"][J["a"]]; rm=np.minimum((X/100*3).astype(int),2)@np.array([1,3,9])
Jk=[]
for r in range(27): kk=rm!=r; T={x:(y[kk] if isinstance(y,np.ndarray) else y) for x,y in J.items()}; Jk.append(wid(T,np.ones(kk.sum()))[0])
Jk=np.log(np.array(Jk)); e=np.sqrt(26/27*((Jk-Jk.mean(0))**2).sum(0)); rb=np.digitize(J["R"],ML.RG)-1; sat=~(S["cen"][J["a"]]&S["cen"][J["b"]]); mt=S["M"][J["a"]]+S["M"][J["b"]]
key=np.minimum(J["a"],J["b"])*10**7+np.maximum(J["a"],J["b"]); print("Simba lone pairs widths",s0.round(0),"+-",(e*s0).round(0),"distinct pairs",[len(np.unique(key[rb==i])) for i in range(4)],"not both central",[round(np.average(sat[rb==i],weights=w0[rb==i]),3) for i in range(4)],"n per seed/UM volume ratio",(np.bincount(rb)/N*(250/.678)**3/(bx/1e3)**3).round(0), "mean M",[round(np.average(mt[rb==i],weights=w0[rb==i])/1e13,2) for i in range(4)])
for kk,s in U.items(): print("ln Simba/UM",kk,np.log(s0/s).round(3),"+-",e.round(3),"chi2 rings",round(float(((np.log(s0/s)/e)**2).sum()),1))
print("ln DESI/Simba",np.log(dw/s0).round(3))
