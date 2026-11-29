import mpmath as mp
mp.mp.dps=40
iH=lambda m: -mp.sqrt((1+m)/m)+mp.sqrt(m)*mp.atanh(1/mp.sqrt(1+m))
iS=lambda m: mp.sqrt(m)*mp.atanh(1/mp.sqrt(1+m))
EH=lambda X: mp.mpf(2)/3*X**1.5*mp.atanh(1/mp.sqrt(1+X)) - mp.mpf(2)/3*mp.sqrt(X*(1+X)) - mp.mpf(4)/3*mp.asinh(mp.sqrt(X))
for v in ['0.5','5.41','100']:
    X=mp.mpf(v); print(v, mp.nstr(mp.quad(iH,[0,1e-8,1,X]),20), mp.nstr(EH(X),20), mp.nstr(mp.quad(iS,[0,1,X]),20))
g=lambda u: 2*u*(-mp.sqrt(1+u*u)/u + u*mp.atanh(1/mp.sqrt(1+u*u)))
for v in ['0.5','5.41','100']:
    X=mp.mpf(v); print(v, mp.nstr(mp.quad(g,[0,1,mp.sqrt(X)]),20), mp.nstr(EH(X),20))
g=lambda u: -2*mp.sqrt(1+u*u) + (2*u*u*mp.atanh(1/mp.sqrt(1+u*u)) if u>0 else 0)
for v in ['0.5','5.41','100']:
    X=mp.mpf(v); print('Q',v, mp.nstr(mp.quad(g,[0,1,mp.sqrt(X)]),20), mp.nstr(EH(X),20))
g=lambda u: -2*mp.sqrt(1+u*u) + 2*u*u*mp.asinh(1/u)
gS=lambda u: 2*u*u*mp.asinh(1/u)
gN=lambda u: -2*mp.sqrt(1+u*u)
for v in ['0.5','1','2','3','5.41','20.96','59.5','100']:
    X=mp.mpf(v); s=mp.sqrt(X); print('Q',v, mp.nstr(mp.quad(g,[0,1,s]),16), mp.nstr(EH(X),16), mp.nstr(mp.quad(gS,[0,1,s])+mp.quad(gN,[0,1,s])/2,16))
