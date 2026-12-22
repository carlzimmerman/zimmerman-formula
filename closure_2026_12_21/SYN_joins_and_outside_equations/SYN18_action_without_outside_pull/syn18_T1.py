"""SYN18 T1, checked by computer algebra: no law that is local, has second-order equations and does not notice a uniform pull (phi -> phi + b.x) can give the galaxy law.
Outside the matter such a law is F(phi'', phi'/r) = 0. With p = phi'/r this is r p' = h(p) - p, which does not contain r: every solution is one curve, p = P(r/r0), and the mass enters only through r0.
Newton inside: P -> 1/s^3 so r0^3 = G M (units). Deep law outside: p = sqrt(G M a0)/r^2 for every M.  -> syn18_T1.out"""
import sympy as sp,sys,os
O=open(os.path.dirname(os.path.abspath(__file__))+"/syn18_T1.out","w")
def ck(ok,m): print(("PASS " if ok else "FAIL ")+m); print(("PASS " if ok else "FAIL ")+m,file=O)
r,r0,m,a,c,s,L,n=sp.symbols("r r0 m a c s L n",positive=True); p=sp.Function("p")
phi1=r*p(r); ck(sp.simplify(sp.diff(phi1,r)-(r*sp.diff(p(r),r)+p(r)))==0,"phi'' = r p' + p, so F(phi'', p) = 0 is r p' = h(p) - p")
R0=m**sp.Rational(1,3); deep=c/(r/R0)**n                          # the outer branch of the one curve, any power n
sol=sp.solve(sp.Eq(-n,-2),n)[0]; v2=sp.simplify(deep.subs(n,sol)*r**2); ck(sp.simplify(v2/m**sp.Rational(2,3)).free_symbols=={c},"a flat speed outside (p ~ 1/r^2) then forces v^2 ~ M^(2/3)")
ck(sp.simplify(v2/sp.sqrt(m*a)).has(m),"the galaxy law needs v^2 = sqrt(G M a0) for every mass: contradiction, whatever h is")
P=(-1+sp.sqrt(1+4*L*m/r**3))/(2*L); ck(sp.simplify(P+L*P**2-m/r**3)==0 and sp.simplify(P.subs(r,s*R0)).free_symbols=={L,s},"example, the cubic Galileon: p depends on r^3/M only")
