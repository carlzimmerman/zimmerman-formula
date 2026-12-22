"""Part B. usage: shield.py q   -> table row block; also --low for B at small q"""
import sys; sys.path.insert(0,sys.argv[1]); from fem import *; import fem
def shield_bend(l,Rs,u,Rb=12.,nk=20):
    """same stiffness S as Lin.bend; load Int m B_i (p-pbar), p(R) the shielded ring push"""
    m=l.m; k=3
    if not hasattr(l,'eq'): l.eq=np.array([-m.colz(l.push,R,lambda z:sech2(z/l.h)) for R in m.Rq.ravel()]).reshape(m.Rq.shape); l.bend(Rb,nk)
    es=-m.colz(l.push,Rs,lambda z:sech2(z/l.h)) if Rs<900 else 1.
    p=l.eq if Rs==0 else np.where(m.Rq<Rs,u,l.eq+(u-es)*(Rs/m.Rq)**3)
    t=np.r_[[0]*k,np.linspace(0,Rb,nk+1),[Rb]*k]; nb=len(t)-k-1
    ba=lambda R:BSpline.design_matrix(np.minimum(np.ravel(R),Rb*(1-1e-12)),t,k).toarray().T
    xg,wg=np.polynomial.legendre.leggauss(m.Rq.shape[1]); w=(np.diff(m.Re)[:,None]*wg/2*m.Rq*np.exp(-m.Rq)).ravel(); w=w/w.sum()*l.M
    p=p.ravel(); pb=(w*p).sum()/l.M; c=np.linalg.lstsq(l.S,ba(m.Rq)@(w*(p-pb)),rcond=1e-12)[0]
    f=lambda R:(c@ba(R)).reshape(np.shape(R)); z0=f(np.array([0.]))[0]; return w1_of(lambda R:f(R)-z0),pb
q=float(sys.argv[2])
for h in ([.2] if len(sys.argv)<4 else [.1,.2,.3]):
    l=disc_case(q,h); B0=w1_of(l.bend(12,20))
    print('q %g h %g unshielded, 2-D load %.5f, ring load %.5f'%(q,h,B0,shield_bend(l,0,1)[0]),flush=True)
    if len(sys.argv)<4:
        for u in (1.,0.):
            print('q %g u %g'%(q,u),' '.join('%g:%.5f'%(R,shield_bend(l,R,u)[0]) for R in (.01,.5,1,2,3,5,8,12,100)),' mean push',' '.join('%.3f'%shield_bend(l,R,u)[1] for R in (.5,2,5,12)),flush=True)
    assert np.isfinite(l.push).all()
