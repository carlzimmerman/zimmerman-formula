"""Main table. w2 = -phi''/phi at t=0 from the exact order-by-order motion (modes.series); 'rule' is the hand formula
alpha = ca - 2 a0^2 D^2 cos^2 /(g k^2), g = cos^2 dD/dE + sin^2 D/E (c=1); w2 = k^2 lam (2-alpha)/(alpha (2+3 lam))."""
import sys
from modes import *
def rule(p,k,E=mp.mpf('0.3')):
    g=p['cs']**2*(1/(1+E)**2+eps)+p['sn']**2*p['D']/E
    al=p['ca']-2*(a0*p['D']*p['cs'])**2/(g*k*k); return k*k*p['lam']*(2-al)/(al*(2+3*p['lam']))*c*c,al
s=lambda x:mp.nstr(mp.chop(x,tol=abs(x)*mp.mpf(10)**-6),5)
def one(g,L,th,seed=1,**kw):
    p=params(th=th,**kw); k=2*mp.pi/(mp.mpf(L)*kpc); b=series(g,p,k,nmax=5,seed=seed)
    return -b[2]/b[0]*c*c,-b[4]/b[2]*c*c,rule(p,k)
p=params(); print('D',s(p['D']),'P kg/m^2 (= a0 D/4piG)',s(p['P0']),'; 4 pi G rho_total s^-2',s(4*mp.pi*G*(p['rc']+p['rs'])*c*c))
print('\nA. push on, ca=0:  lam  L/kpc angle | w2 gauge A | w2 gauge B | rule | e-fold yr | alpha')
for lam in ('1e-3','1e-9'):
  for L in (100,10,1):
    for th in (0,45,80):
      a=one('A',L,th,lam=lam); b=one('B',L,th,lam=lam)
      print(lam,L,th,'|',s(a[0]),'|',s(b[0]),'|',s(a[2][0]),'|',s(1/mp.sqrt(-mp.re(a[0]))/yr),'|',s(a[2][1]),flush=True)
print('\nB. lam=0: -phi\'\'/phi for two starting states, then with y0=+-1e-6 (slope of y kept)')
for L in (100,10,1):
  for th in (0,45,80):
    print(L,th,[s(one('A',L,th,lam=0,weyl=True,seed=q)[0]) for q in (1,2)],[s(one('A',L,th,lam=0,weyl=True,y0=y)[0]) for y in ('1e-6','-1e-6')],flush=True)
print('\nC. with ca: ca lam L angle | w2 | rule | alpha')
for ca,lam,L,th in (('1e-4','1e-3',100,0),('1e-4','1e-3',10,45),('1e-4','1e-3',1,80),('1e-4','1e-9',10,45),('1e-13','1e-9',100,0),('1e-14','1e-9',100,0)):
    a=one('A',L,th,lam=lam,ca=ca); print(ca,lam,L,th,'|',s(a[0]),'|',s(a[2][0]),'|',s(a[2][1]),flush=True)
print('   smallest healthy ca at angle 0:',[(L,s(-rule(params(th=0),2*mp.pi/(L*kpc))[1])) for L in (1,10,100,1000)])
