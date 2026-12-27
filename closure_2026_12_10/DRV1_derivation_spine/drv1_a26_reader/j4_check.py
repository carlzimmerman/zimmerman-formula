import sympy as sp
T,y,th,ph=sp.symbols('T y theta phi',real=True); L,M,E,a=sp.symbols('Lambda M E a',positive=True)
v,s,R=[sp.Function(n)(y) for n in ('v','s','R')]; X=[T,y,th,ph]
def Ein(G,Lam=L):
    g=G.inv().applyfunc(sp.simplify)
    Ga=[[[sum(G[a,d]*(g[d,c].diff(X[b])+g[d,b].diff(X[c])-g[b,c].diff(X[d])) for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
    Ric=sp.Matrix(4,4,lambda b,c: sum(Ga[a][b][c].diff(X[a])-Ga[a][b][a].diff(X[c])+sum(Ga[a][a][e]*Ga[e][b][c]-Ga[a][c][e]*Ga[e][b][a] for e in range(4)) for a in range(4)))
    Rs=sum(G[a,b]*Ric[a,b] for a in range(4) for b in range(4))
    return (Ric-Rs*g/2+Lam*g).applyfunc(sp.simplify)
def met(v,s,R): return sp.Matrix([[-1,v,0,0],[v,s,0,0],[0,0,R**-2,0],[0,0,0,(R*sp.sin(th))**-2]])
G=met(v,s,R); e=Ein(G); U=(G*e).applyfunc(sp.simplify); D=s+v**2; Rp=R.diff(y)
print("E_yy =",sp.factor(e[1,1])); print("E^T_y =",sp.factor(U[0,1])); print("E^y_T =",sp.factor(U[1,0]))
S=Rp**2*s; P=Rp**2*D
print("E^T_T R^2 R' - [ (R S)' - R'(1-L R^2) ] :",sp.simplify(U[0,0]*R**2*Rp-((R*S).diff(y)-Rp*(1-L*R**2))))
# the k = d_y null-null part: E_yy - E^T_T g_yy  should be -(2R'' D + R' D')/(R D^2)
print("E_yy - E^T_T/D + (2R''D+R'D')/(R D):",sp.simplify(e[1,1]-U[0,0]/D+(2*R.diff(y,2)*D+Rp*D.diff(y))/(R*D)))
# constant radius
c=sp.symbols('c',positive=True)
ec=Ein(met(v,s,c)); print("constant R=c, E_TT..:",[sp.factor((met(v,s,c)*ec)[i,i].simplify()) for i in range(4)])
print("Nariai J6:",Ein(met(sp.sqrt(L)*y,1-L*y**2,1/sp.sqrt(L))))

b=sp.Rational(54,10); r=sp.Rational(5,2); print("ray at r=2.5M, b=5.4M (3 sqrt 3 = 5.196): (dr/ds)^2 =",float(1-(1-2/r)*b**2/r**2), " min on (0,2.5M]:",min(float(1-(1-2/sp.Rational(k,100))*b**2/sp.Rational(k,100)**2) for k in range(1,251)))
