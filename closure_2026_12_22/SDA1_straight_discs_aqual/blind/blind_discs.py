"""Blind repeat, part B: the 24 discs. usage: blind_discs.py TAG N a L rot(seed, 0 = as given) first last [cyl]
Writes raw/TAG.tsv, one line per disc (resumes). Pull in a0, components in the input axes."""
from blind_partB import *
def rotation(seed):
    if seed==0: return np.eye(3)
    R=la.qr(np.random.default_rng(1000+seed).normal(size=(3,3)))[0]; return R*np.sign(la.det(R))
def bgpush(g,u,r1,r2):   # integral of window * (-grad phi) over volume, for the uniform density inside the window
    i=np.where(np.abs(g.x)<r2*1.6)[0]; s=slice(i[0]-1,i[-1]+2); sub=u[s,s,s]; x=g.x[s]; r=g.r[s,s,s]; q=np.where(r<=r1,1.,np.where(r>=r2,0.,.5*(1+np.cos(np.pi*np.log(np.maximum(r,1e-9)/r1)/np.log(r2/r1)))))
    w=g.w[s]; dV=w[:,None,None]*w[None,:,None]*w; return np.array([-(q*dV*np.gradient(sub,x,axis=k)).sum() for k in range(3)])
if __name__=="__main__":
    tag,N,a,L,rs,j0,j1=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6]),int(sys.argv[7])
    d=np.load("neighbours24.npz"); os.makedirs("raw",exist_ok=True); fn="raw/%s.tsv"%tag; done={int(l.split()[0]) for l in open(fn)} if os.path.exists(fn) else set()
    Rm=rotation(rs); g=None if tag.startswith("int") else Grid(N,a,L)
    for j in range(j0,j1):
        if j in done: continue
        t=time.time(); X=d[f'X{j}'].astype(float); q=d[f'M{j}'].astype(float)*CONV; own=float(d[f'own{j}'])*CONV; bg=float(d[f'bg{j}'])*CONV; rn=np.linalg.norm(X,axis=1).min()
        if g is None:   # QUMOND integral; N = polar nodes, a = d ln r
            v=[qumond_exact(X,q,own,bg,nt=N,dl=a,seed=rs*100+j)]
        else:
            F=Field(g,X@Rm.T,q,own,bg); pq=F.qumond(); F.aqual(); s=min(rn,.4); v=[pq@Rm]
            for r1,r2 in ((.15,.5),(.25,.7),(.1,.8)): v.append((F.force(F.u,r1*s,r2*s)+bg*bgpush(g,F.u,r1*s,r2*s)/own)@Rm)
            v.append(np.array([F.it,F.ncg,F.Q/(q.sum()+own)]))
        assert np.isfinite(np.array(v)).all()
        with open(fn,"a") as f: f.write("%d\t"%j+"\t".join("%.7e"%c for w in v for c in w)+"\n")
        print(tag,j,"%.0fs cpu %.0f"%(time.time()-t,time.process_time())," ".join("%.5f"%np.linalg.norm(w) for w in v[:4]),"it %d cg %d"%(F.it,F.ncg) if g else "",flush=True)
