"""GAP derive: the reduced equations of the action, by machine. c = 1, K = 4 pi G. MUTATE=1 drops the law's stress W (must fail, exit 1)."""
import os,sys,sympy as sp
from sympy.calculus.euler import euler_equations
MUT=os.environ.get("MUTATE")=="1"; bad=0
def ck(n,e):
    global bad; ok=(sp.simplify(e)==0); bad+=(not ok); print("PASS" if ok else "FAIL",n,flush=True)
r,a,L,th,m,M,r0=sp.symbols('r a Lambda theta m M r_0',positive=True)
t,ph=sp.symbols('t phi')
# 0. clock-adapted metric: ds^2 = -n^2 dtau^2 + g^2 (dr + v dtau)^2 + r^2 dOmega^2; compare sqrt(-g) R with L_EH up to a total derivative
n,g,v=[sp.Function(k)(r) for k in 'ngv']
X=[t,r,th,ph]
G=sp.Matrix([[-n**2+g**2*v**2,g**2*v,0,0],[g**2*v,g**2,0,0],[0,0,r**2,0],[0,0,0,r**2*sp.sin(th)**2]])
Gi=sp.simplify(G.inv())
Ch=[[[sp.simplify(sum(Gi[l,k]*(sp.diff(G[k,i],X[j])+sp.diff(G[k,j],X[i])-sp.diff(G[i,j],X[k])) for k in range(4))/2) for j in range(4)] for i in range(4)] for l in range(4)]
def Ric(i,k): return sum(sp.diff(Ch[l][i][k],X[l])-sp.diff(Ch[l][i][l],X[k])+sum(Ch[l][l][b]*Ch[b][i][k]-Ch[l][k][b]*Ch[b][i][l] for b in range(4)) for l in range(4))
R=sp.simplify(sum(Gi[i,k]*Ric(i,k) for i in range(4) for k in range(4)))
LEH=n*g*(1-sp.diff(r/g**2,r))-(g/n)*(2*r*v*(sp.diff(v,r)+v*sp.diff(g,r)/g)+v**2)
dif=sp.expand(sp.simplify(n*g*r**2*R/2-LEH))
for f in (n,g,v): ck("0 the 4-D Ricci scalar gives the reduced action, slot "+str(f.func),euler_equations(dif,[f],r)[0].lhs.doit())
# clock acceleration
u=[-n,0,0,0]; uu=[sum(Gi[i,k]*u[k] for k in range(4)) for i in range(4)]
acc=[sp.simplify(sum(uu[k]*(sp.diff(u[i],X[k])-sum(Ch[l][k][i]*u[l] for l in range(4))) for k in range(4))) for i in range(4)]
ck("0 |A|^2 = (n'/(g n))^2",sum(Gi[i,k]*acc[i]*acc[k] for i in range(4) for k in range(4))-(sp.diff(n,r)/(g*n))**2)
# 1. field equations; J = 2K x (the law's J). Generic cubic response j2 s^2 + j3 s^3 (even/odd parts tested together); J' = 2 K P, sigma J' - J = 2 K W
j2,j3=sp.symbols('j2 j3')
sig=sp.diff(n,r)/(g*n)
J=j2*sig**2+j3*sig**3; Jp=2*j2*sig+3*j3*sig**2; W2=0 if MUT else sig*Jp-J
Lt=LEH-L*n*g*r**2+n*g*r**2*J
En,Eg,Ev=[euler_equations(Lt,[f],r)[0].lhs.doit() for f in (n,g,v)]
F=1/g**2-v**2/n**2
ck("1 shift equation is -(2 r v/n^2)(n g)' = 0",Ev+2*r*v/n**2*sp.diff(n*g,r))
def at(e,rep): return e.subs(rep).doit()
rhs=1-L*r**2-r**2*W2
z={v:sp.Integer(0)}; w={g:1/n}
ck("2 held: constraint F + 2 r sigma sqrt F = 1 - Lambda r^2 - 2K r^2 W",at(Eg/n-(rhs-1/g**2-2*r*sig/g),z))
ck("2 held: (rF)' = 1 - Lambda r^2 - 2K r^2 W - 2 sqrt F (r^2 K P)'",at(En/g-(rhs-sp.diff(r/g**2,r)-sp.diff(r**2*Jp,r)/g),z))
ck("3 flowing (n g = 1): (rF)' = 1 - Lambda r^2 - 2K r^2 W",at(Eg/n-(rhs-sp.diff(r*F,r)),w))
ck("3 flowing (n g = 1): (r^2 K P)' = 0",at(En/g-Eg/n+sp.diff(r**2*Jp,r)/g,w))
# 4. the coefficient that could degenerate, held clock, x = |sigma|/a > 0, sign e = +-1
x,Rt,y=sp.symbols('x R y',positive=True)
wx=sp.log(1+x)-x/(1+x); C=1-L*r**2-2*a**2*r**2*wx
for e in (1,-1):
    yy=Rt-e*r*a*x                                      # y = sqrt F, R^2 = r^2 a^2 x^2 + C
    yx=-e*r*a+(r**2*a**2*x+sp.diff(C,x)/2)/Rt
    D=2*r*yy*yx+2*yy*r**2*e*a/(1+x)**2
    ck("4 coefficient of x' = -2 e a r^2 F (2x+x^2)/((1+x)^2 R), e = "+str(e)+": never 0 while F > 0",D+2*e*a*r**2*yy**2*(2*x+x**2)/((1+x)**2*Rt))
# 5. outside
f=1-2*M/r-L*r**2/3
ck("5 clock speed^2 = Lambda (r-r0)^2 (r+2 r0)/(3 r)",(1-L*r0**2-f).subs(M,L*r0**3/3)-L*(r-r0)**2*(r+2*r0)/(3*r))
p=sp.Symbol('p',positive=True)
w1=(sp.log(1+x)-x/(1+x)).subs(x,p/(1-p))
ck("6 stress of the flux: w = p^2/2 + p^3/3 + O(p^4), so F gets + m^2/r^2, free of a0",sp.series(w1,p,0,4).removeO()-p**2/2-p**3/3)
print("FAILS",bad); sys.exit(1 if bad else 0)
