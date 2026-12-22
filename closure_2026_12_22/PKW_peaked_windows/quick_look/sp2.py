from peak import *
import time
from winlib import Q8,A,FOOT,NODES
from multiprocessing import Pool
from sp import annuli
Z=np.load("laws.npz"); MS=(0,2,3,4); LW=[Law(m,Z[str(m)]) for m in MS]; AK=[A.a0_kpc(a) for a in FOOT.values()]; OUT=sys.argv[1] if len(sys.argv)>1 else "peak_parts"; STEP=float(sys.argv[2]) if len(sys.argv)>2 else .3; DLS=float(sys.argv[3]) if len(sys.argv)>3 else .09
def one(gi):
    f=f"{OUT}/{gi:03d}.npz"
    if os.path.exists(f): return gi
    q=Q8.load_sparc()[gi]; g=Q8.grid_for(q,Q8.GRID); C=Q8.components(q,g,Q8.Dep(g)); R0=np.asarray(q["R"],float); r=np.exp(g.xc); t=.5*(g.tf[1:]+g.tf[:-1]); X=r[:,None]*np.sin(t)[None,:]; e=np.exp(np.arange(math.log(r[0]*.5),math.log(r[-1]*1.1),.07))
    comps=[];sel=[]
    for k,h in (("Mg",Q8.ZG),("Md",C["zd"])):
        a,m=annuli(2*C[k],X,e); ok=m>1e-7*max(m.sum(),1e-30)
        if ok.any(): comps.append(("disc",a[ok],m[ok],h)); sel.append(k)
    mb=2*C["Mb"].sum(1); ok=mb>1e-7*max(mb.sum(),1e-30)
    if mb.sum()>0: comps.append(("ball",r[ok],mb[ok])); sel.append("Mb")
    w=[[{"Mg":1.,"Md":U,"Mb":1.4*U}[k] for k in sel] for U in NODES]
    o=pulls(comps,w,LW,R0,0.,A.G,AK,.06*R0[0],200*R0[-1],DLS,STEP); d={}
    for il,m in enumerate(MS):
        for ia,ft in enumerate(FOOT):
            Tt=np.zeros((len(NODES),len(R0)))
            for iu,U in enumerate(NODES):
                gN=(C["v2"]["gas"]+U*C["v2"]["disk"]+1.4*U*C["v2"]["bul"])/R0; gx=gN+o[il,iu,ia]; ok=(gN>0)&(gx>0); Tt[iu]=np.where(ok,np.log10(np.where(ok,gx,1)/np.where(ok,Q8.nu(gN/AK[ia])*gN,1)),0.)
            d[f"{ft}_{m}"]=Tt
    np.savez(f,**d); return gi
if __name__=="__main__":
    os.makedirs(OUT,exist_ok=True); n=len(Q8.load_sparc()); t=time.time(); L=list(range(n)) if len(sys.argv)<=4 else [int(x) for x in sys.argv[4].split(",")]
    with Pool(5) as p:
        for k,i in enumerate(p.imap_unordered(one,L),1):
            if k%25==0 or len(L)<20: print(k,i,round(time.time()-t),flush=True)
