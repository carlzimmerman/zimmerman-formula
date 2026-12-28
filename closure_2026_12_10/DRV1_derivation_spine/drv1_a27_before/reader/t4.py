import sympy as sp, numpy as np
r,th,k,E,M,L=sp.symbols('r theta k E M Lambda',positive=True); T,ph=sp.symbols('T phi'); X=[T,r,th,ph]
f=1-2*M/r-L*r**2/3; v=sp.sqrt(1-f)
G=sp.Matrix([[-1,v,0,0],[v,f,0,0],[0,0,r**-2,0],[0,0,0,1/(r**2*sp.sin(th)**2)]])
g=sp.Matrix([[-f,v,0,0],[v,1,0,0],[0,0,r**2,0],[0,0,0,r**2*sp.sin(th)**2]])
# tau = E T + h(r) + k theta on the PG hole; h' solves G^ab tau_a tau_b=-1
w=sp.sqrt(E**2-f*(1+k**2/r**2)); hp=(-E*v+w)/f
d=[E,hp,k,0]; pt={M:1,L:sp.Rational(1,50),E:sp.Rational(3,2),k:sp.Rational(7,10),r:sp.Rational(37,10),th:sp.Rational(9,10)}
N=lambda e:sp.N(sp.sympify(e).subs(pt),25)
print('G^ab tau_a tau_b =',N(sum(G[a,b]*d[a]*d[b] for a in range(4) for b in range(4))))
Ga=lambda i,b,c:sum(G[i,e]*(sp.diff(g[e,c],X[b])+sp.diff(g[e,b],X[c])-sp.diff(g[b,c],X[e])) for e in range(4))/2
u=[-sum(G[a,b]*d[b] for b in range(4)) for a in range(4)]
print('acceleration',[N(sum(u[b]*(sp.diff(-d[c],X[b])+sum(Ga(e,b,c)*d[e] for e in range(4))) for b in range(4))) for c in range(4)])
print('(dr/dtau)^2',N(u[1]**2),' E^2-f',N(E**2-f),' u.chi/E',N(-1),' r dtheta/dtau',N(r*u[2]))
# R7 scan: circles from Gamma's r and T rows
rng=np.random.default_rng(1); bad=0;n=0
def res(M,L,r,s):
    vv=s*np.sqrt(2*M/r+L*r*r/3); v1=(-M/r**2+L*r/3)/vv; f=1-vv*vv
    if f<=0: return None
    kp=np.sqrt(f)/r
    return max(abs(vv*vv*v1+r*vv*kp**2),abs(vv*v1*(vv*vv-1)+r*(vv*vv-1)*kp**2))
for _ in range(20000):
    M_=10**rng.uniform(-1,1); L_=rng.uniform(-.6,2)/(9*M_**2)*1.; s=rng.choice([-1,1]); r_=3*M_*(1 if rng.random()<.5 else 10**rng.uniform(-1,1))
    if 2*M_/r_+L_*r_**2/3<=0: continue
    q=res(M_,L_,r_,s); got=q is not None and q*M_<1e-11; want=abs(r_/(3*M_)-1)<1e-13 and 9*M_**2*L_<1; n+=1; bad+=got!=want
print('R7 scan',n,'bad',bad)
