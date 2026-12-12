# Lead's check (computer algebra, not a proof): the N and B equations of SRA1's reduced density `lstar`
# with a dust source -rho N r^2, exactly and at leading weak-field order.
import sympy as sp
r,K,a0,Lam,mu,eps = sp.symbols('r K a0 Lam mu epsilon', positive=True)
N=sp.Function('N')(r); B=sp.Function('B')(r); rho=sp.Function('rho')(r)
N1,B1=N.diff(r),B.diff(r)
h=lambda u: u-sp.log(1+u)
u=N1/(a0*N*B)                       # branch N' > 0
lgrav=r**2*(4*N1*B1+2*N*B1**2/B)/(4*K)-Lam*N*B**3*r**2/(2*K)
lmat=N*B**3*r**2*(mu**2*(1/N-1)**2/(2*K)+a0**2/K*h(u))
L=lgrav+lmat-rho*N*r**2
def EL(L,f):
    return sp.diff(L,f.diff(r)).diff(r)-sp.diff(L,f)
EB=sp.simplify(EL(L,B)); EN=sp.simplify(EL(L,N))
# exact B equation, closed form derived by hand:
uu=sp.Symbol('u',positive=True)
hB=(r**2*(N1+N*B1/B)/K).diff(r) - ( -r**2*N*B1**2/(2*B**2*K) - sp.Rational(3,2)*Lam*N*B**2*r**2/K
     + N*B**2*r**2/K*(sp.Rational(3,2)*mu**2*(1/N-1)**2 + a0**2*(3*h(u)-u*(u/(1+u)))) )
print('exact B equation matches the hand form:', sp.simplify(EB-hB)==0)
# weak field: N = 1 + eps Phi, B = 1 - eps Psi, a0 -> eps a0, Lam -> eps Lam, rho -> eps rho
Phi=sp.Function('Phi')(r); Psi=sp.Function('Psi')(r); rh=sp.Function('rho0')(r); a,lm=sp.symbols('a lam',positive=True)
sub={N:1+eps*Phi,B:1-eps*Psi,rho:eps*rh}
def lead(E,order):
    e=E.subs(sub).doit().subs({a0:eps*a,Lam:eps*lm})
    s=sp.series(e,eps,0,order+1).removeO()
    return sp.simplify(s.coeff(eps,order))
B1o=lead(EB,1); N1o=lead(EN,1)
g=Phi.diff(r)
print('B equation, first order   :', sp.simplify(B1o*K), ' = 0')
tB=( r**2*(g-Psi.diff(r)) ).diff(r)+sp.Rational(3,2)*lm*r**2
print('  equals (r^2(Phi\'-Psi\'))\' + (3/2) lam r^2 :', sp.simplify(B1o*K-tB)==0)
print('N equation, first order   :', sp.simplify(N1o*K), ' = 0')
tN=( r**2*(-Psi.diff(r)+a*(g/a)/(1+g/a)) ).diff(r) + r**2*(lm/2 + K*rh - mu**2*Phi)
print('  equals (r^2(-Psi\' + a0 x/(1+x)))\' + r^2 (lam/2 + K rho - mu^2 Phi), x = Phi\'/a0 :', sp.simplify(N1o*K-tN)==0)
# with no slip (Psi' = Phi') the N equation is the law: (r^2 g^2/(a0+g))' = r^2 (K rho + lam/2)
law=( r**2*g**2/(a+g) ).diff(r) - r**2*(K*rh+lm/2-mu**2*Phi)
print('  at Psi = Phi the N equation is -(law):', sp.simplify(N1o.subs(Psi,Phi).doit()*K+law)==0)
# eliminate Psi with the B equation (regular branch, Psi' = Phi' + lam r/2 + c/r^2): the Phi equation alone
c=sp.Symbol('c')
PsiP=g+lm*r/2+c/r**2
print('B equation holds on Psi\' = Phi\' + lam r/2 + c/r^2 :', sp.simplify(( r**2*(g-PsiP) ).diff(r)+sp.Rational(3,2)*lm*r**2)==0)
NeqK=( r**2*(-PsiP+a*(g/a)/(1+g/a)) ).diff(r) + r**2*(lm/2 + K*rh - mu**2*Phi)
one=( r**2*g**2/(a+g) ).diff(r) - r**2*(K*rh - lm - mu**2*Phi)
print('then the N equation is -[(r^2 g^2/(a0+g))\' - r^2 (K rho - lam - mu^2 Phi)] :', sp.simplify(NeqK+one)==0)
# de Sitter known answer: rho = 0, law term off (a0 -> infinity is Newton: use g^2/(a0+g) -> 0, i.e. check the Newtonian form)
PhiS=-lm*r**2/6; PsiS=lm*r**2/12
print('known answer, static de Sitter weak field Phi = -lam r^2/6, Psi = +lam r^2/12 :',
      sp.simplify(( r**2*(PhiS.diff(r)-PsiS.diff(r)) ).diff(r)+sp.Rational(3,2)*lm*r**2)==0,
      sp.simplify(( r**2*PsiS.diff(r) ).diff(r)-r**2*lm/2)==0)
