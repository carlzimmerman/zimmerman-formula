"""Known answers for part B: force between two lone masses in the weak limit, both forms, any mass ratio, distance, direction, mesh."""
from blind_partB import *
rng=np.random.default_rng(5); t0=time.process_time()
q0=1e10*CONV
def one(g,q1,ratio,r,e):
    X=np.array([e*r]); q=np.array([q1*ratio]); ex=two_body(q1,q1*ratio,r); F=Field(g,X,q,q1,centre=X[0]*ratio/(1+ratio)); pq=F.qumond(); F.aqual()
    f=[F.force(F.u,a*r,b*r) for a,b in ((.1,.4),(.2,.7))]; fq=pq; ang=lambda v:np.degrees(np.arccos(np.clip(v@e/np.linalg.norm(v),-1,1)))
    return ex,[v@e/ex for v in f],ang(f[1]),pq@e/ex,ang(pq)
if __name__=="__main__":
    part=sys.argv[1]
    if part=="mesh":
        dirs=[np.array([1.,0,0]),np.array([1,1,1])/3**.5,np.array([.36,.48,.8])]
        for N in (65,97,129,161):
            g=Grid(N,.02,120.); s=2*np.arcsinh(120/.02)/(N-1)
            for e in dirs:
                ex,fa,an,fq,aq=one(g,q0*1e-3,1.,1.,e); print("N %d dxi %.3f r 1 equal masses 1e7, dir %s: AQUAL stress/exact %.4f %.4f angle %.2f deg | QUMOND grid %.4f angle %.2f | cpu %.0f"%(N,s,e.round(2),*fa,an,fq,aq,time.process_time()-t0),flush=True)
    if part=="masses":
        g=Grid(129,.02,120.)
        for m1,ratio,r in ((1e7,.01,1.),(1e7,.1,1.),(1e7,10,1.),(1e7,100,1.),(1e7,1000,1.),(1e7,1,.2),(1e7,1,5.),(1e7,30,20.),(1e10,1,1.),(1e10,1,.2),(1e10,100,3.)):
            e=rng.normal(size=3); e/=np.linalg.norm(e); q1=m1*CONV; ex,fa,an,fq,aq=one(g,q1,ratio,r,e)
            Q=qumond_exact(np.array([e*r]),np.array([q1*ratio]),q1,rmin=1e-7); print("M1 %.0e ratio %-5g r %-4g rM/r %.4f | AQUAL %.4f %.4f ang %.2f | QUMOND integral %.4f grid %.4f"%(m1,ratio,r,np.sqrt(q1*(1+ratio))/r,*fa,an,Q@e/ex,fq),flush=True)
