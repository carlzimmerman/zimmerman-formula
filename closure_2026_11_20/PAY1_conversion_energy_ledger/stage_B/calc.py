import mpmath as mp
mp.mp.dps=40
def X(x): return (mp.sqrt(1+4*x**2)-1)/2
def xt(Xs): return mp.sqrt(Xs*(Xs+1))
# task1 force balance
Xs=mp.mpf(5); t=xt(Xs)
for x in [t/10,t/4,t/2,t*0.8,t]:
    g=X(x)/x**2; print('bal',mp.nstr(x,8), mp.nstr(-1/x**2-g+g/(1-g),5))
# per-mass integrands at equilibrium (label m, r^2=m^2+m)
def U(r,m): return -(1+m)/r + mp.sqrt(m)*mp.atanh(mp.sqrt(m)/r)
def iH(m): return U(mp.sqrt(m*m+m),m)
def iN(m): return -(1+m)/mp.sqrt(m*m+m)
def EH_cf(X): return mp.mpf(2)/3*X**1.5*mp.atanh(1/mp.sqrt(1+X)) - mp.mpf(2)/3*mp.sqrt(X*(1+X)) - mp.mpf(4)/3*mp.asinh(mp.sqrt(X))
def WN(X): return -(mp.sqrt(X*(1+X))+mp.asinh(mp.sqrt(X)))
def S(X): return mp.mpf(2)/3*X**1.5*mp.atanh(1/mp.sqrt(1+X)) + (mp.sqrt(X*(1+X))-mp.asinh(mp.sqrt(X)))/3
def Dvir(X): return S(X)+WN(X)/2
print('Xs EH EH_quad EF Dvir Dfix x_t')
for v in ['0.5','1','2','3','5.41','20.96','59.5','100']:
    Xv=mp.mpf(v)
    q=mp.quad(iH,[0,mp.mpf('1e-6'),1,Xv]) if Xv>1 else mp.quad(iH,[0,mp.mpf('1e-6'),Xv])
    qn=mp.quad(iN,[0,mp.mpf('1e-6'),Xv])
    print(v, mp.nstr(EH_cf(Xv),15), mp.nstr(q,15), mp.nstr(WN(Xv)/2,15),mp.nstr(qn/2,15), mp.nstr(Dvir(Xv),15), mp.nstr(S(Xv),15), mp.nstr(xt(Xv),12))
# roots of Dvir
import numpy as np
grid=np.linspace(1e-6,100,20001); vals=[float(Dvir(mp.mpf(g))) for g in grid]
for i in range(len(grid)-1):
    if vals[i]*vals[i+1]<0: print('Dvir root', mp.nstr(mp.findroot(Dvir,grid[i]),12))
muH=lambda X: -mp.sqrt((1+X)/X)+mp.sqrt(X)*mp.atanh(1/mp.sqrt(1+X))
for v in [1,5.41,59.5]:
    v=mp.mpf(v); print('muH',mp.nstr(muH(v),12),'FD',mp.nstr(mp.diff(EH_cf,v),12))
f=lambda X: muH(X)+mp.sqrt((1+X)/X)/2
vals=[float(f(mp.mpf(g))) for g in grid]
for i in range(len(grid)-1):
    if vals[i]*vals[i+1]<0: print('mu root', mp.nstr(mp.findroot(f,grid[i]),12))
for v in ['59.5','20.96']:
    Xv=mp.mpf(v); print('ratio',v, mp.nstr(Dvir(Xv)/(16*mp.pi/3*xt(Xv)**3),12))
for v in [1e3,1e5,1e7]:
    Xv=mp.mpf(v); print('Dvir/X',v,mp.nstr(Dvir(Xv)/Xv,10), mp.nstr(Dvir(Xv)-Xv/2+mp.mpf(5)/6*mp.asinh(mp.sqrt(Xv)),10))
