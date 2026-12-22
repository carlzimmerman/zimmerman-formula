from winlib import *
import time,json
from multiprocessing import Pool
def annuli(Mc,X,edges):
    h,_=np.histogram(X.ravel(),bins=edges,weights=Mc.ravel()); r,_=np.histogram(X.ravel(),bins=edges,weights=(Mc*X).ravel()); ok=h>0; return r[ok]/h[ok],h[ok]
def one(gi):
    out=f"parts/{gi:03d}.npz"
    if os.path.exists(out): return gi
    q=Q8.load_sparc()[gi]; g=Q8.grid_for(q,Q8.GRID); d=Q8.Dep(g); C=Q8.components(q,g,d); R0=q["R"]; r=np.exp(g.xc); t=.5*(g.tf[1:]+g.tf[:-1])
    X=r[:,None]*np.sin(t)[None,:]; e=np.exp(np.arange(math.log(r[0]*.5),math.log(r[-1]*1.1),.09)); lo=.02*R0[0]; S=Src(lo,500*R0[-1],190)
    Tb=[]
    for k in ("Mg","Md"):
        a,m=annuli(2*C[k],X,e); Tb.append(S.disc(a,m) if len(a) else 0.)
    mb=2*C["Mb"].sum(1); ok=mb>0; TB=S.ball(r[ok],mb[ok]) if ok.any() else None
    Q=Quad(150,14,40,lo=.03,hi=300.); res={f:np.zeros((len(NODES),len(R0))) for f in FOOT}; nt=np.zeros((len(NODES),len(R0)))
    for j,r0 in enumerate(R0):
        R,rho,a,c=Q.geom(r0); mg=S.look(Tb[0],rho,a) if np.ndim(Tb[0]) else 0.; md=S.look(Tb[1],rho,a) if np.ndim(Tb[1]) else 0.; mB=S.look(TB,c,R) if TB is not None else 0.
        for i,U in enumerate(NODES):
            M=mg+U*md+1.4*U*mB; gN=(C["v2"]["gas"][j]+U*C["v2"]["disk"][j]+1.4*U*C["v2"]["bul"][j])/r0; nt[i,j]=Q.pull(r0,R,wn(M,R))/gN if gN>0 else np.nan
            for f,a0 in FOOT.items():
                ak=A.a0_kpc(a0); gx=gN+Q.pull(r0,R,wm(M,R,ak)); res[f][i,j]=math.log10(gx/(Q8.nu(gN/ak)*gN)) if gx>0 and gN>0 else 0.
    np.savez(out,nt=nt,**res); return gi
if __name__=="__main__":
    os.makedirs("parts",exist_ok=True); n=len(Q8.load_sparc()); t=time.time()
    with Pool(4) as p:
        for k,_ in enumerate(p.imap_unordered(one,range(n)),1):
            if k%25==0: print(k,round(time.time()-t),flush=True)
