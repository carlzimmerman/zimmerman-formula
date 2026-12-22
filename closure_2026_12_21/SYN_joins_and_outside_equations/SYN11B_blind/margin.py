"""How far T2's cluster is from the limit: baryon mass multiple at which s reaches 4/(3n(n+1)), and whether solutions multiply beyond it."""
from wells import *
for f in A0:
    for n in (6,8,10):
        lim=4/(3*n*(n+1)); R=R200(6.41e14,2.5)
        g=lambda r:beta(1e14,.05*R,R)(r)+hern(5e11,5e-3)(r)
        t=Term(n,XI[f][n],2.5); hit=None; out=[]; eta=None
        w=Well(g,t,AU[f],1e-4,20.); eta=np.full_like(w.r,t.eb)
        for q in np.linspace(0,1,41)[1:]: eta,c0,_=w.newton(eta if q>.03 else w.free(q)*.3,q)
        for q in np.geomspace(1,100,41):
            w=Well(lambda r:q*g(r),t,AU[f],1e-4,20.)
            e2,c,_=w.newton(eta,1.)
            if not c: e2,c,_=w.newton(w.free(1.)*.3,1.)
            s=t(e2)[3].max()/lim if c else np.inf
            if c: eta=e2
            if hit is None and s>1: hit=q
            if round(np.log10(q)*20)%10==0: out.append((round(q,1),round(float(s),3),bool(c),round(w.lowest(e2),2) if c else None,w.shoot(400,4000)[0]))
        print(f,n,'limit reached at baryon mass x',None if hit is None else round(hit,1),'| (x, s/limit, converged, lowest, spherical solutions)',out,flush=True)
