import sympy as s
q,R,c,G,rho_v,M,r,B,a,K,m,Q,gn=s.symbols('q R c G rho_v M r B a K m Q g_N',positive=True)
a0=q*c*s.sqrt(G*rho_v)
v2=s.sqrt(G*M*a0)
phi=v2*s.log(r)
rho=v2/(4*s.pi*G*r*r)
p=rho*v2/2
J=R*B
P=m**2*(Q-1)**2/(2*K)
Qs=1+K*J/(m**2*a**3)
E=(Q*s.diff(P,Q)-P).subs(Q,Qs)
test={
 'Poisson':s.diff(r*r*s.diff(phi,r),r)/r**2-4*s.pi*G*rho,
 'hydrostatic':s.diff(p,r)+rho*s.diff(phi,r),
 'local ratio':(p/rho)/(r*s.diff(phi,r))-s.Rational(1,2),
 'cosmic coefficient':a0/(c*s.sqrt(G*rho_v))-q,
 'conserved clock charge':a**3*s.diff(P,Q).subs(Q,Qs)-J,
 'clock energy decomposition':E-J/a**3-K*J**2/(2*m**2*a**6),
 'dust coefficient':s.limit(a**3*E/B,a,s.oo)-R,
}
for key,expr in test.items():
 res=s.simplify(expr)
 print(key,res)
 assert res==0
g=(gn+s.sqrt(gn**2+4*gn*a0))/2
assert s.simplify(s.diff(g,q)-gn*c*s.sqrt(G*rho_v)/s.sqrt(gn**2+4*gn*a0))==0
print('parameter map determinant:',s.simplify(s.Matrix([a0/(c*s.sqrt(G*rho_v)),s.limit(a**3*E/B,a,s.oo)]).jacobian([q,R]).det()))
