from modes import *
f=lambda x:mp.nstr(mp.chop(x,tol=abs(x)*mp.mpf(10)**-12),6)
for kw in (dict(lam='1e-3'),dict(lam='1e-9'),dict(lam='1e-12'),dict(lam=0),dict(lam=0,y0='-1e-6'),dict(lam=0,y0='1e-6'),dict(lam=0,weyl=True),dict(lam=0,y0='-1e-6',weyl=True)):
  for g in 'AB':
    b=series(g,params(th=45,**kw),2*mp.pi/(10*kpc))
    print(kw,g,'ratio',[f(-b[i+2]/b[i]*c*c) for i in (0,2,10,40)],'prony2',[f(x) for x in prony(b,2,4)],'prony4',[f(x) for x in prony(b,4,4)],flush=True)
