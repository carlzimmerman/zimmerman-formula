"""production: python3 prod.py seed0 seed1"""
from meas import *; import time,pickle
OUT=os.path.join(os.path.dirname(os.path.abspath(__file__)),"out"); os.makedirs(OUT,exist_ok=True); EPS=3.2; ZO=[.7,.5,.3]
def pick(H,x,ids):
    """halo holding most of the elements ids"""
    n=[(((x[ids]-c)**2).sum(1)<r*r).sum() for c,M,r in H]; return H[int(np.argmax(n))]
def one(seed,dt=2.,only=None,tag="",eps=EPS):
    t0=time.time(); fn=f"{OUT}/D_{seed}.pkl"
    if os.path.exists(fn): R=pickle.load(open(fn,"rb"))
    else:
        x,v,m,T,info=start(seed); o=run(x,v,m,49.,[4.,.7,.5,.3],"D",eps0=EPS,tide=T,say="D"); print("t",round(time.time()-t0),flush=True); X=o[.5][0]; Hs=halos(X,m,.5)
        near=[q for q in Hs if np.linalg.norm(q[0])<1500]; main=near[0]; c,M,r=main; bad=[q for q in Hs if q[1]>M and np.linalg.norm(q[0]-c)<1000]; n200=int(M/m)
        ids=np.argsort(((X-c)**2).sum(1))[:n200]; core=ids[:max(300,n200//20)]
        ok=not bad and n200>=5000 and np.linalg.norm(Hs[0][0]-c)>=(1000 if Hs[0][1]>M else -1)
        cen={z:shrink(o[z][0],pick(halos(o[z][0],m,z),o[z][0],core)[0],100.) for z in (.7,.3)}; cen[.5]=shrink(X,c,100.)
        x4,v4=o[4.][:2]; H4=halos(x4,m,4.,nmax=40,nmin=40); inn=np.zeros(len(x4),bool); inn[ids]=True
        best=None
        for c4,M4,r4 in H4:
            j=((x4-c4)**2).sum(1)<r4*r4
            if inn[j].mean()>.5: best=(c4,M4,r4); break
        if best is None: best=max(H4,key=lambda q:inn[((x4-q[0])**2).sum(1)<q[2]**2].sum()); print('progenitor fallback',seed)
        c4=shrink(x4,best[0],best[2],40); nr=np.argsort(((x4-c4)**2).sum(1))[:80]; vc=v4[nr].mean(0)
        R=dict(seed=seed,ok=bool(ok),info=info,T=T,m=m,M=M,r200=r,n200=n200,cen=cen,snap={z:o[z][0].astype(np.float32) for z in ZO},x4=x4,v4=v4,c4=c4,vc=vc,M4=best[1],second=[(q[1],float(np.linalg.norm(q[0]-c))) for q in Hs[:4]])
        pickle.dump(R,open(fn,"wb"))
    print("seed",seed,"ok",R["ok"],"M200 %.3g n %d M4 %.3g"%(R["M"],R["n200"],R["M4"]),"others",[("%.2g"%a,round(b)) for a,b in R["second"]],"s",round(time.time()-t0),flush=True)
    if not R["ok"]: return False
    for mode,A in (("N","can"),("U","can"),("U","alt"),("B","can"),("B","alt")):
        if only and (mode,A) not in only: continue
        fn=f"{OUT}/{mode}_{A}_{seed}{tag}.pkl"
        if os.path.exists(fn): continue
        t0=time.time(); L=((4.5e11 if mode=="U" else 1.713e12)/R["M"])**(1/3)
        o=run(R["x4"]*L,R["v4"]*L,R["m"]*L**3,4.,ZO,mode,A0[A],eps*L,L,R["T"],R["c4"]*L,R["vc"]*L,dtmax=dt)
        pickle.dump(dict(L=L,m=R["m"]*L**3,snap={z:(q[0].astype(np.float32),q[2],q[3]) for z,q in o.items()}),open(fn,"wb"))
        X,V,g,_=o[.5]; print("  ",mode,A,"L %.3f"%L,"offset z.5 %.1f"%np.linalg.norm(g-shrink(X,g,200.)),"s",round(time.time()-t0),flush=True)
    return True
if __name__=="__main__":
    for s in range(int(sys.argv[1]),int(sys.argv[2])): one(s)
