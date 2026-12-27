# QX17 section 1: nabla.P - P.A against (Q sqrt(-g))^-1 d_m(Q sqrt(-g) P^m); claim: first = second + (n.P) n^m d_m ln Q, n_m = -d_m tau/Q
import sympy as sp
t,x,y=X=sp.symbols('t x y'); q=sp.Rational
g=sp.Matrix([[-1-q(1,7)*x**2+q(1,9)*t*y, q(1,5)*x+q(1,11)*t, q(1,13)*y*t],[0,1+q(1,3)*t*x+q(1,8)*y**2, q(1,6)*x*y],[0,0,1+q(1,4)*x*t+q(1,10)*y]]); g=g+g.T-sp.diag(*[g[i,i] for i in range(3)])
tau=t+q(1,5)*x*y+q(1,7)*t*x+q(1,6)*t**2; P=[q(1,3)+x*t/5, q(2,5)*y+t/3+q(1,7), x+q(1,2)+y*t/9]        # P^m, not tangent to the leaves
G=g.inv(); d=sp.diff; n3=range(3); Q=sp.sqrt(-sum(G[a,b]*d(tau,X[a])*d(tau,X[b]) for a in n3 for b in n3)); nl=[-d(tau,X[a])/Q for a in n3]; nu=[sum(G[a,b]*nl[b] for b in n3) for a in n3]
at={t:q(1,10),x:q(1,5),y:q(3,10)}; N=lambda e: sp.N(e.subs(at),40)
Ga=[[[sum(G[a,e]*(d(g[e,c],X[b])+d(g[e,b],X[c])-d(g[b,c],X[e])) for e in n3)/2 for c in n3] for b in n3] for a in n3]
A=[sum(nu[a]*(d(nl[m],X[a])-sum(Ga[e][a][m]*nl[e] for e in n3)) for a in n3) for m in n3]
rt=sp.sqrt(-g.det()); one=sum(d(rt*P[m],X[m]) for m in n3)/rt-sum(P[m]*A[m] for m in n3); two=sum(d(Q*rt*P[m],X[m]) for m in n3)/(Q*rt); nP=sum(nl[m]*P[m] for m in n3); extra=nP*sum(nu[m]*d(Q,X[m]) for m in n3)/Q
print('Q',N(Q).n(6),' n.P',N(nP).n(6),' first - second',N(one-two).n(12),' (n.P) n^m d_m ln Q',N(extra).n(12),' left over',N(one-two-extra).n(3))
