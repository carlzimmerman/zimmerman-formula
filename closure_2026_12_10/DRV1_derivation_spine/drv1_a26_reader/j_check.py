import sympy as sp
T,r,th,ph=sp.symbols('T r theta phi',positive=True); L,M,E=sp.symbols('Lambda M E',positive=True)
v,s=sp.Function('v')(r),sp.Function('s')(r); X=[T,r,th,ph]
def Ein(G):
    g=sp.simplify(G.inv())
    Ga=[[[sum(G[a,d]*(g[d,c].diff(X[b])+g[d,b].diff(X[c])-g[b,c].diff(X[d])) for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
    Ric=sp.Matrix(4,4,lambda b,c: sum(Ga[a][b][c].diff(X[a])-Ga[a][b][a].diff(X[c])+sum(Ga[a][a][e]*Ga[e][b][c]-Ga[a][c][e]*Ga[e][b][a] for e in range(4)) for a in range(4)))
    R=sum(G[a,b]*Ric[a,b] for a in range(4) for b in range(4))
    return (Ric-R*g/2+L*g).applyfunc(sp.simplify)
G=sp.Matrix([[-1,v,0,0],[v,s,0,0],[0,0,r**-2,0],[0,0,0,(r*sp.sin(th))**-2]])
e=Ein(G); D=s+v**2
print('rr:',sp.factor(e[1,1])); print('rr - D\'/(rD):',sp.simplify(e[1,1]-D.diff(r)/(r*D)))
mix=sum(G[1,a]*0 for a in range(4))
Eud=(G*e).applyfunc(sp.simplify)
print('E^T_T:',sp.factor(Eud[0,0])); print('E^r_r:',sp.factor(Eud[1,1])); print('E^r_T:',sp.factor(Eud[1,0]));print('E^T_r:',sp.factor(Eud[0,1]))
print('E^T_T - [(r s)\'-1+L r^2]/r^2:',sp.simplify(Eud[0,0]-((r*s).diff(r)-1+L*r**2)/r**2))

print("E_rr - E^T_T/D + D'/(rD):", sp.simplify(e[1,1]-Eud[0,0]/D+D.diff(r)/(r*D)))
f=1-2*M/r-L*r**2/3
print("f max over r:", sp.simplify(f.subs(r,(3*M/L)**sp.Rational(1,3))), " vs 1-(9 M^2 L)^(1/3):", sp.simplify(f.subs(r,(3*M/L)**sp.Rational(1,3))-(1-(9*M**2*L)**sp.Rational(1,3))))
r0=(3*M/L)**sp.Rational(1,3); print("f'(r0):",sp.simplify(f.diff(r).subs(r,r0))," f''(r0) sign:",sp.simplify(f.diff(r,2).subs(r,r0)))
