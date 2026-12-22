from cheb import *
for n,S in SETS.items():
  g=Gal(**S);r=np.geomspace(g.Re,6*g.Re,4000);d=(g.K+g.Mt)/r**2-g.xout(r);i=d.argmax()
  a=g.solve(mode='inf')[1];print(n,'max net inward pull on charge outside edge /a0 %.5f at r/Re %.2f; a/g inf %.4f T=1 %.4f -> g_strip/a0 inf %.4f'%(d[i],r[i]/g.Re,a,g.solve(g.s2(1))[1],d[i]/a), 'stars beyond edge %.2e'%((1+g.Re)*np.exp(-g.Re)))
  rr=np.linspace(.01,g.Re,500);x=g.bg(rr)[0];print('  min[2(1-ct)/(mu r)^2]',(2*x/(1+x)/np.maximum((g.mu*rr)**2,1e-30)).min(),' ring radii: p/g of an identical neighbour at 0.5,1,2 Mpc',[round(float(g.xout(np.array(D/g.Rdk))/((g.K+g.Mt)/(D/g.Rdk)**2)),3) for D in (500,1000,2000)])
  P,a1,_=g.solve(mode='inf',p=g.Mt/(g.K+g.Mt));print('  fall if p=g*Mt/(Mt+Mb): %.4f'%a1)
