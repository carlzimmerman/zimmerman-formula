# KAV1 second path, written independently by an Opus subagent from the action alone (it did not open this folder or k01). Copied unchanged below this line.
import sympy as sp, mpmath as mp
p,A,a,K,u,q,Pi,b,g=sp.symbols('p A a K u q Pi b gamma',positive=True)
W=(a**2/K)*(-p/a-sp.log(1-p/a))
ps=sp.solve(sp.diff(p/K*A-W,p),p); print('argmax p=K|P|:',ps)
val=sp.simplify((p/K*A-W).subs(p,ps[0]).subs(A,u*a)); print('max:',sp.simplify(val-(a**2/K)*(u-sp.log(1+u))))
print(sp.series(W,p,0,5)); print(sp.series((a**2/K)*(A/a-sp.log(1+A/a)),A,0,5))
Ac=sp.Rational(734183424,8922115); f=sp.integrate(sp.integrate(Ac*q**4,q),q); print('f=',f, 'Ac/30=',Ac/30, float(Ac/30))
mp.mp.dps=30
def mu_r_int():
    # Delta = 2 int x(1-mu) dx, x=y nu, 1-mu=exp(-sqrt y)
    nu=lambda y:1/(1-mp.exp(-mp.sqrt(y)))
    x=lambda y:y*nu(y)
    return 2*mp.quad(lambda y:x(y)*mp.exp(-mp.sqrt(y))*mp.diff(x,y),[0,1,10,100,mp.inf])
def alt():
    nu=lambda s:1/(1-mp.exp(-s))  # y=s^2
    x=lambda s:s**2*nu(s)
    return 2*mp.quad(lambda s:x(s)*mp.exp(-s)*mp.diff(x,s),[0,1,10,50,mp.inf])
Dr=mu_r_int(); print('Dr',Dr, alt())
De=2*mp.quad(lambda x:x*mp.exp(-x),[0,mp.inf]); print('De',De)
for n,D in [('r',Dr),('e',De)]:
    k=mp.sqrt(8*mp.pi/D); km=mp.sqrt(4*mp.pi/D); print(n,k,km,k*mp.sqrt(0.685),km*mp.sqrt(0.685))
# KB divergence check
xB=lambda x:x-(mp.sqrt(1+4*x**2)-1)/2
for X in [1e3,1e4]: print('KB',X,2*mp.quad(xB,[0,X]), 'Kx',X,2*mp.quad(lambda x:x/(1+x),[0,X]))
H=67.4/299792.458; rd=5.41*0.0493; r=(rd/0.685)*(0.75*rd)*H**2
for m in [1e9,0.1]: print('ratio',m,r/m**2)
