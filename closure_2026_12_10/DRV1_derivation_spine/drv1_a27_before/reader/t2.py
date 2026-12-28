from rays1 import *
import sympy as sp, mpmath as mp
f=lambda r:1/mp.sqrt((r-3)**2*(r+6)/r**3)   # 1-27(1-2/r)/r^2 factored, M=1
for r0 in (3.001,5.,50.):
    print('edge r0',r0,[mp.nstr(mp.quad(f,[3+(r0-3)*mp.mpf(10)**-j for j in range(n,-1,-1)]),6) for n in (4,6,8,10)],flush=True)
def ray(s,x,k,span,kmax):
    F=lambda t,y:np.r_[y[4:],bend(y[:4],y[4:],1.,s)]
    e=lambda t,y:y[4]-kmax; e.terminal=True
    return solve_ivp(F,(0,span),np.r_[x,k],method='DOP853',rtol=1e-9,atol=1e-11,events=[e])
x,k=aim(1.,-1,10.,-1.,1.); S=ray(-1,x,k,50,1e4)
print('outward clock b=0 inward: r end',rad(S.y[:4,-1]),'param',S.t[-1],'clock time',S.y[0,-1]-x[0],'k0',S.y[4,-1],flush=True)
# balanced clock with a=1, Lam=1/3, M=1/9: exact point checks
r,th=sp.symbols('r theta',positive=True); T,ph=sp.symbols('T phi'); X=[T,r,th,ph]
Lm=sp.Rational(1,3); ff=1-sp.Rational(2,9)/r-Lm*r**2/3; v=(r-1)*sp.sqrt((r+2)/(9*r))
print('9M^2Lam =',9*sp.Rational(1,81)*Lm,' s+v^2 =',sp.simplify(ff+v**2))
G=sp.Matrix([[-1,v,0,0],[v,ff,0,0],[0,0,r**-2,0],[0,0,0,1/(r**2*sp.sin(th)**2)]]); W=ff+v**2
W=sp.Rational(2,3); g=sp.Matrix([[-ff/W,v/W,0,0],[v/W,1/W,0,0],[0,0,r**2,0],[0,0,0,r**2*sp.sin(th)**2]])
Ga=[[[sum(G[i,d]*(sp.diff(g[d,c],X[b])+sp.diff(g[d,b],X[c])-sp.diff(g[b,c],X[d])) for d in range(4))/2 for c in range(4)] for b in range(4)] for i in range(4)]
Ric=lambda b,c:sum(sp.diff(Ga[i][b][c],X[i])-sp.diff(Ga[i][b][i],X[c]) for i in range(4))+sum(Ga[i][i][e]*Ga[e][b][c]-Ga[i][c][e]*Ga[e][b][i] for i in range(4) for e in range(4))
M4=sp.Matrix(4,4,lambda b,c:Ric(b,c)-Lm*g[b,c])
acc=[sum(-G[b,0]*Ga[0][b][c] for b in range(4)) for c in range(4)]
for r1 in (.3,1,1.7,4):
    s={r:sp.nsimplify(r1),th:sp.Rational(11,10)}
    print('r',r1,'v',sp.N(v.subs(s),6),'max|Ric-Lam g|',max(abs(sp.N(e.subs(s),30)) for e in M4),'max|G g-1|',max(abs(sp.N(e.subs(s),30)) for e in (G*g-sp.eye(4))),'max|acc|',max(abs(sp.N(sp.sympify(e).subs(s),30)) for e in acc),flush=True)
