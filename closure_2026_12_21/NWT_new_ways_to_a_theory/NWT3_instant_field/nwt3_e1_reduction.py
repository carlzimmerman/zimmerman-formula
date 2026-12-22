"""NWT3: quadratic action of E1 (lambda (K - Kbar)^2, GR background, cold dust, alpha a^2), lapse and shift eliminated, lambda to infinity. Prints the reduced Lagrangian used in nwt3_gates.py."""
import sympy as sp
t,k=sp.symbols('t k',positive=True); la,al,M=sp.symbols('lambda alpha M',positive=True)
a=sp.Function('a',positive=True)(t); rh=sp.Symbol('rho',positive=True)
x,e=sp.symbols('x e'); z,B,pi,ph,r1=[sp.Function(n)(t,x) for n in ('z','B','pi','ph','r1')]
H=sp.diff(a,t)/a; N=1+e*ph; Nx=e*sp.diff(B,x); ze=e*z; g=a**2*sp.exp(2*ze); s3=a**3*sp.exp(3*ze); Hd=H+sp.diff(ze,t)
Exx=Hd-(sp.diff(Nx,x)-sp.diff(ze,x)*Nx)/g; Eyy=Hd-sp.diff(ze,x)*Nx/g; R3=(-4*sp.diff(ze,x,2)-2*sp.diff(ze,x)**2)/g
R=sp.Function('R')(t); Lam=sp.Symbol('Lam')
th=t+e*pi; X=(sp.diff(th,t)-Nx/g*sp.diff(th,x))**2/N**2-sp.diff(th,x)**2/g
tr=(Exx+2*Eyy)/N
L=M/2*s3*N*((Exx**2+2*Eyy**2)/N**2-tr**2-la*(tr-3*H)**2+R3+al*(sp.diff(N,x)/N)**2/g-2*Lam)+s3*N*(R+e*r1)/2*(X-1)
L2=sp.expand(sp.series(L,e,0,3).removeO().coeff(e,2))
Z,P,Bk,F,D=[sp.Function(n)(t) for n in 'Z P Bk F D'.split()]
L2=L2.subs({z:Z*sp.cos(k*x),pi:P*sp.cos(k*x),B:Bk*sp.cos(k*x),ph:F*sp.cos(k*x),r1:D*sp.cos(k*x)}).doit()
Lk=sp.expand(sp.integrate(sp.expand(L2),(x,0,2*sp.pi/k))*k/sp.pi)
print('L',sp.collect(Lk,[Bk,F]))
eqB=sp.solve(sp.diff(Lk,Bk),Bk)[0]
print('B',sp.simplify(eqB))
print('F eq->D', sp.simplify(sp.solve(sp.diff(Lk,F),D)[0].subs(Bk,eqB)))
print('D eq', sp.diff(Lk,D))
Lr=sp.simplify(Lk.subs(F,sp.diff(P,t)).subs(Bk,sp.solve(sp.diff(Lk.subs(F,sp.diff(P,t)),Bk),Bk)[0]).doit()); 
print('Lr inf',sp.collect(sp.expand(sp.limit(Lr,la,sp.oo)),[sp.diff(Z,t),sp.diff(P,t),Z,P]))
