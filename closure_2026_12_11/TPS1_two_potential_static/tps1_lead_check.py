# Lead's independent check (computer algebra and exact rationals; a check, not a proof) of TPS1's closed forms.
# Part 1 (slip_check): the N and B equations of the reduced density at first order. Part 2: the identities below.
import sympy as sp, random
from fractions import Fraction as Fr
r,K,a0,Lam,mu=sp.symbols('r K a0 Lam mu',positive=True)
ph,ps,q,s=sp.symbols('phi psi q s',real=True)
h=lambda u: u-sp.log(1+u)
def lstar(n,n1,b,b1):
    return (r**2*(4*n1*b1+2*n*b1**2/b)/(4*K)-Lam*n*b**3*r**2/(2*K)
            + n*b**3*r**2*(mu**2*(1/n-1)**2/(2*K)+a0**2/K*h(sp.Abs(n1)/(a0*n*b))))
L2=-(q*s)/K+s**2/(2*K)-Lam*(1+ph-3*ps)/(2*K)+mu**2*ph**2/(2*K)+a0**2/K*h(sp.Abs(q)/a0)
Rem2=(s**2*(ph+ps)/(2*K*(1-ps))-Lam*((1+ph)*(1-ps)**3-(1+ph-3*ps))/(2*K)
      +mu**2*ph**2/(2*K)*((1-ps)**3/(1+ph)-1)
      +a0**2/K*((1+ph)*(1-ps)**3*h(sp.Abs(q)/(a0*(1+ph)*(1-ps)))-h(sp.Abs(q)/a0)))
A5=-(q**2)/(2*K)+a0**2/K*h(sp.Abs(q)/a0)-Lam/(2*K)+mu**2*ph**2/(2*K)+(Lam/K)*ph   # FPC1A5.Ldens, C = 0, slot -Lam/K
random.seed(20261211)
def worst(expr,n=400):
    w=0
    for _ in range(n):
        v={r:random.uniform(.2,5),K:random.uniform(.2,5),a0:random.uniform(.05,5),Lam:random.uniform(.01,3),
           mu:random.uniform(.01,3),ph:random.uniform(-.9,.9),ps:random.uniform(-.9,.9),
           q:random.uniform(-4,4),s:random.uniform(-4,4)}
        w=max(w,abs(sp.N(expr.subs(v),40)))
    return w
print('lstar_two       worst |residual| :', worst(lstar(1+ph,q,1-ps,-s)-r**2*(L2+Rem2)))
print('lstar_two_link  worst |residual| :', worst(lstar(1+ph,q,1-ps,-s)-r**2*(A5+((s-q)**2/(2*K)+3*Lam*(ps-ph)/(2*K))+Rem2)))
print('L2_diag         worst |residual| :', worst(L2.subs({ps:ph,s:q})-A5))
n,n1,b,b1=sp.symbols('n n1 b b1',positive=True)   # branch n1 > 0; the other branch by the symmetry n1 -> -n1 of |n1|
u=n1/(a0*n*b); Ls=lstar(n,n1,b,b1)
pst=b/K*(a0*(n1/(n*b))/(a0+n1/(n*b)))
forms={'lstar_db1':(b1,r**2*(n1+n*b1/b)/K),
 'lstar_db':(b,-(r**2*n*b1**2/(2*K*b**2))-3*Lam*n*b**2*r**2/(2*K)+n*b**2*r**2*(3*mu**2*(1/n-1)**2/(2*K)+a0**2/K*(3*h(u)-u**2/(1+u)))),
 'lstar_dn1':(n1,r**2*b1/K+r**2*b*pst),
 'lstar_dn':(n,r**2*b1**2/(2*K*b)-Lam*b**3*r**2/(2*K)+b**3*r**2*(mu**2*(1-1/n**2)/(2*K)+a0**2/K*(h(u)-u**2/(1+u))))}
for k,(v,f) in forms.items():
    print(k.ljust(15),'symbolic residual 0 :', sp.simplify(sp.diff(Ls,v)-f)==0)
# Rem2 at the frozen test point, exact
print('Rem2(1,1,1,1,0,1/2,0,0) =', sp.nsimplify(Rem2.subs({a0:1,Lam:1,mu:1,K:1,ph:0,ps:sp.Rational(1,2),q:0,s:0})))
# Rem2 bound ratio scan (constant frozen: 40)
import math
def hh(x): return x-math.log1p(x)
def ratio(a,L,m,k,f,p,qq,ss):
    rem=(ss*ss*(f+p)/(2*k*(1-p))-L*((1+f)*(1-p)**3-(1+f-3*p))/(2*k)+m*m*f*f/(2*k)*((1-p)**3/(1+f)-1)
         +a*a/k*((1+f)*(1-p)**3*hh(abs(qq)/(a*(1+f)*(1-p)))-hh(abs(qq)/a)))
    den=(abs(f)+abs(p))*(qq*qq+ss*ss+m*m*f*f+abs(L)*(abs(f)+abs(p))+a*a*hh(abs(qq)/a))
    return abs(k*rem)/den if den>0 else 0.0
w=0.0
for i in range(300000):
    e=lambda lo,hi: math.exp(random.uniform(math.log(lo),math.log(hi)))
    sg=lambda: random.choice((-1,1))
    f=sg()*(0.5 if random.random()<0.2 else e(1e-4,0.5)); p=sg()*(0.5 if random.random()<0.2 else e(1e-4,0.5))
    w=max(w,ratio(e(1e-3,1e3),sg()*e(1e-3,1e3)*(random.random()<0.8),e(1e-3,1e3)*(random.random()<0.8),e(1e-2,1e2),f,p,
                  sg()*e(1e-3,1e3)*(random.random()<0.9),sg()*e(1e-3,1e3)*(random.random()<0.9)))
print('Rem2 bound: worst ratio over 300000 points = %.4f (frozen constant 40)'%w)
