"""Known answers and the count: degree in w of det M(w) (gauge A; two powers = one motion)."""
from modes import *
s=lambda x:mp.nstr(mp.chop(x,tol=abs(x)*mp.mpf(10)**-20),6)
k=2*mp.pi/(10*kpc); print('(kc)^2',s((k*c)**2),' -4piG rho',s(-4*mp.pi*G*(3e6+1e6)*Ms/kpc**3*c*c))
la,al=mp.mpf('1e-3'),mp.mpf('.01'); print('khronon with the push off, known w2',s((k*c)**2*la*(2-al)/al/(2+3*la)))
for t,kw in (('push off lam 0 (GR+dust)',dict(E=0)),('push off lam 1e-3',dict(E=0,lam='1e-3')),('push off lam 1e-3 ca .01',dict(E=0,lam='1e-3',ca='.01')),
  ('push off lam 0 ca .01',dict(E=0,ca='.01')),
  ('push ON lam 1e-3',dict(lam='1e-3')),('push ON lam 0',dict(lam=0,weyl=True)),('push ON lam 1e-3 ca .01',dict(lam='1e-3',ca='.01')),('push ON, k across P',dict(lam='1e-3',th=90))):
    kw=dict(dict(th=45),**kw); d,lo,r,M=modes('A',params(**kw),k)
    try: sg=signature(kinetic('A',M)[0])
    except ZeroDivisionError: sg='-'
    print('%-28s degree %d, w=0 roots %d, kinetic signs %s, w2:'%(t,d,lo,sg),[s((x*c)**2) for x in r[::2]],flush=True)
