import numpy as np
from scipy.integrate import quad, dblquad
from scipy.optimize import brentq
G=0.00430091;T=4*.0153*.0272
print("Plummer b=.23 rN: r_half/rN",0.23/np.sqrt(2**(2/3)-1),"share at 1/4: 1/",1/(.1154**1.5))
print("its own balance point (door)/rN", np.sqrt(1-.23**2))
for a0 in(2.888,3.4905):
  for M in(80,2900): print(a0,M,a0/(T*(G*M/T)**(1/3)))
  rN=(G*250/T)**(1/3); print("law door",brentq(lambda r:r**4-rN**3*(r+a0/T),rN,99), "wall lhs",1.5**2/2+.0062*rN**2/2+T*33**2/2,"rhs",np.sqrt(a0*G*250)*np.log(33/rN))
  gN=T*rN; g=(gN+np.sqrt(gN**2+4*a0*gN))/2; print(" even pull of the witness at rN",.02472768*rN,"law asks",g)
  x=.0272**2*8178/a0; mue=x/(1+x); s=np.sqrt(1+1/(1+x)); print(" x",x,"mue",mue,"s",s,"mue*s",mue*s,"squares of speeds times",1/(mue*s))
q=1.15
rad=lambda t:np.hypot(q*np.cos(t),np.sin(t)); c2=lambda t:((q*np.cos(t))**2-np.sin(t)**2)/rad(t)**2
print("plain mean",quad(c2,0,2*np.pi)[0]/2/np.pi,"ringQ",quad(lambda t:rad(t)*c2(t),0,2*np.pi)[0]/quad(rad,0,2*np.pi)[0])
d=lambda R:(1+R*R)**-2
for rc in(.25,.5,1,2,8):
  t=np.linspace(0,2*np.pi,721)[:-1]; r=(np.arange(2000)+.5)*rc/2000; R,A=np.meshgrid(r,t); w=R*d(R*np.sqrt((np.cos(A)/q)**2+np.sin(A)**2)); print("disc",rc,(w*np.cos(2*A)).sum()/w.sum(),"weight r",(w*R*np.cos(2*A)).sum()/(w*R).sum())
# flux of second theory
GM,nue,K,c=1.3,1.4,-.25,.7
def psi(x,r): R2=x*x+r*r; return -nue*GM/np.sqrt(R2)*(1+K/2*r*r/R2)
dx=lambda r:(psi(c+1e-5,r)-psi(c-1e-5,r))/2e-5
print("flux M",quad(lambda r:2*np.pi*r*dx(r),0,np.inf,limit=400)[0],nue*(1+K)*2*np.pi*GM)
dip=lambda r:(1/(c*c+r*r)**1.5-3*c*c/(c*c+r*r)**2.5)
print("flux of an added dipole x/r^3 through the plane",quad(lambda r:2*np.pi*r*dip(r),0,np.inf)[0])
