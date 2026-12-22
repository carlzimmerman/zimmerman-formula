from core import *
from t1 import *
# general R <= Rmax family: outer solution amplitude lnA; held edge R where r^2 J'(u)=x0
def fam(h,lnA):
    k,mu,x0=h['k'],h['mu'],h['x0'];s=outer(k,mu,lnA);Rp=s.t[-1];S=exp(s.y[0,-1]);u=exp(s.y[1,-1]);C=Rp**2*u/(1+u)
    # u>u1 free shell: r^2 u/(1+u)=C
    uf=lambda r:(C/r**2)/(1-C/r**2)
    g=lambda r:r*r*Jp(uf(r))-x0
    if g(Rp)>0:return None
    R=brentq(g,sqrt(C)*1.0000001,Rp)
    rr=np.linspace(R,Rp,2001);uu=np.array([uf(r) for r in rr])
    from scipy.integrate import simpson,quad
    SR=S+mu*quad(uf,R,Rp)[0]
    def Sin(r):return SR+mu*quad(lambda x:ulaw(x0/x**2),r,R,epsabs=1e-13,epsrel=1e-12)[0]
    from scipy.optimize import minimize_scalar
    fr=lambda r:ulaw(x0/r**2)/k.u1(Sin(r))
    gr=np.linspace(.2,1,60)*R;v=[fr(r) for r in gr];i=int(np.argmin(v))
    m=minimize_scalar(fr,bounds=(gr[max(i-1,0)],gr[min(i+1,59)]),method='bounded',options=dict(xatol=1e-7))
    return R,Rp,uf(R),SR,min(m.fun,v[i]),m.x,s
if __name__=='__main__':
    for th,mu,ft in((.8,.01,'can'),(.5,.0063,'alt')):
        for M in(1e9,1e10,1e11):
            h=halo(th,mu,M,ft)
            print(th,M,'R*',h['R'])
            for d in(-1e-9,-1e-4,-1e-3,-1e-2,-.1):
                q=fam(h,h['lnA']+d);print('  dlnA',d,'R %.5f Rp %.5f uR %.5f SR %.6f min %.8f at %.3f'%q[:6])
    h=halo(.8,.01,1e11,'can');a=brentq(lambda d:fam(h,h['lnA']+d)[4]-1,-.02,-1e-6,xtol=1e-10);q=fam(h,h['lnA']+a);R=q[0]
    print('TRUE largest, A 1e11:',q[:6],[exp(q[6].sol(z*R)[1]) for z in(1.3,2,4)])
    open('blind_table.txt','a').write('# row 3 is the point u(R)=u1(S). Strict largest R with u>=u1 everywhere inside: R=%.4f uR=%.5f SR=%.6f u1.3=%.5f u2=%.6f u4=%.7f\n'%((R,q[2],q[3])+tuple(exp(q[6].sol(z*R)[1]) for z in(1.3,2,4))))
