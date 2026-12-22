from cheb import *
fm=lambda v:' '.join('%8.4f'%x for x in v)
def eta(g,T):
  s2=g.s2(T);P,a,_=g.solve(s2,Rs=np.append(RR,[g.Re*.999]));r,y=g.fields;x,q=g.bg(r);cr=(1+x)**-2;ocr=1-cr;D=cr+q/s2*ocr
  pp=(ocr*y[:,2]-y[:,3])/r**2/D
  er=pp/s2;et=y[:,1]/r/s2   # radial, tangential displacement (units Rd per p/a0)
  de=np.gradient(er,r);k=r>.1
  return r,er,et,max(np.abs(de[k]).max(),np.abs(et/r)[k].max())
for n,S in SETS.items():
  g=Gal(**S);yr=np.sqrt(g.Rdk*kpc/g.a0)/Gyr
  R=np.append(RR[RR<g.Re],g.Re*.9999);x,q=g.bg(R);W=np.sqrt(q*(2*x+x*x))
  print('==',n);print(' radii/Rd',fm(R));print(' x=pull/a0',fm(x));print(' own resonance period Gyr',fm(2*np.pi/W*yr))
  sg=[np.sign(g.solve(g.s2(T))[0]*0+g.det)[0] for T in np.geomspace(.01,300,40)];print(' determinant signs over T .01..300:',set(sg))
  print(' p=0.5,g=1 vs p=g=1, T=1: P/p',fm(g.solve(g.s2(1),p=.5)[0]/.5),' a/g',g.solve(g.s2(1),p=.5)[1])
  for T in (.5,1,2,20,1000):
    r,er,et,mx=eta(g,T);print('  T',T,'edge displacement eta_r for p=0.01a0: %.2f kpc; crossing (|grad eta|=1) at p/a0=%.4f'%(er[-1]*.01*g.Rdk,1/mx))
  for per in (1,2,4,8):
    for damp in (.05,.3):
      s=(damp+1j)*2*np.pi/per;P,a,m=g.solve(g.s2(1)*s**2)
      print('  rotating/oscillating period %g Gyr, growth %.2f Omega: |P|'%(per,damp),fm(abs(P)),' Re',fm(P.real),' |a|/g %.3f mom %.0e'%(abs(a),abs(m)))
  for e in (.5,.75,1.5):
    h=Gal(**S,edge=e);print('  edge x%.2f Mt/Mb %.2f T=1'%(e,h.Mt/h.K),fm(h.solve(h.s2(1))[0]),' static',fm(h.solve(mode='static')[0]))
  P=lambda T:g.solve(g.s2(T))[0]
  print('  P*T^2 at T=10,20,40 (Gyr^2)',fm((P(10)-g.solve(mode="inf")[0])*100),'|',fm((P(40)-g.solve(mode="inf")[0])*1600))
  # disc bend height: h = P g / nu^2, nu^2=x/R (spherical lower bound)
  RRi=RR[RR<g.Re];P1=P(1)[RR<g.Re];print('  h/R for g=0.01a0, T=1',fm(P1*.01/g.bg(RRi)[0]),flush=True)
