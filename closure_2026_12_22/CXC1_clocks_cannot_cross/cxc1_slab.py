"""CXC1 amendment A3, section 5: the reviewer's two slabs (review/slab1d.py, copied unchanged) with one more reading: mass at the galaxies against mass in the middle.
mom keeps mass and momentum; phi keeps mass and the continuity of the field. One dimension only, no vote. Information only; adopts nothing."""
"""Own estimate: two slabs of an n-clock collide in one dimension with their own (sheet) gravity. Two shock rules:
'mom' keeps mass and momentum (what cxc1_core does); 'phi' keeps mass and the continuity of the field (Bernoulli), as a single scalar demands.
Galaxies are free points; the 'gas' is a light n=3/2 isentropic layer moving in the same well. Units: half thickness 1, central sound speed 1."""
import numpy as np
def run(n,rule,mach,N=1000,L=8.0,ratio=1.0):
    dx=2*L/N; x=(np.arange(N)+.5)*dx-L
    # slab in balance: h''=-k h^n, h(0)=1 (c^2=h/n), solved by shooting
    k=1.0
    def prof(k):
        y=np.linspace(0,1,4001);h=np.zeros_like(y);h[0]=1;d=0;s=y[1]
        for i in range(1,len(y)):
            d-=k*max(h[i-1],0)**n*s; h[i]=h[i-1]+d*s
        return y,h
    lo,hi=.1,20
    for _ in range(50):
        k=.5*(lo+hi); y,h=prof(k); lo,hi=(k,hi) if h[-1]>0 else (lo,k)
    y,h=prof(k); H=lambda z:np.interp(abs(z),y,np.maximum(h,0),right=0)
    c0=np.sqrt(1/n); V=mach*c0*2          # relative speed at contact, in central sound speeds
    r1=H(x+1.05)**n; r2=ratio*H(x-1.05)**n; rho=r1+r2+1e-7; v=np.where(x<0,.5*V,-.5*V)
    gal=np.array([-1.05,1.05]);gv=np.array([.5*V,-.5*V]);t=0;res=[];mn=9;passed=False
    hh=lambda r:np.maximum(r,1e-12)**(1/n)
    m0=np.max(np.convolve(r1,np.exp(-.5*(np.arange(-60,61)*dx/.1)**2),'same'))      # central value of one slab before they meet
    def acc(r): m=np.cumsum(r)*dx; return -k*(m-.5*r*dx-.5*m[-1])     # h''=-k rho
    while t<12:
        h_=hh(rho);c=np.sqrt(h_/n);dt=.4*dx/np.max(abs(v)+c)
        q=np.array([rho,v]); 
        def lim(a): d=np.diff(a,axis=1); p=np.zeros_like(a); u,w=d[:,:-1],d[:,1:]; p[:,1:-1]=np.where(u*w>0,2*u*w/(u+w+1e-300),0); return p
        def L_(rho,v):
            q=np.array([rho,v]);s=lim(q);l=q[:,:-1]+.5*s[:,:-1];r=q[:,1:]-.5*s[:,1:]
            rl,vl,rr,vr=np.maximum(l[0],1e-9),l[1],np.maximum(r[0],1e-9),r[1];hl,hr=hh(rl),hh(rr);cl,cr=np.sqrt(hl/n),np.sqrt(hr/n)
            a,b=np.minimum(0,np.minimum(vl-cl,vr-cr)),np.maximum(0,np.maximum(vl+cl,vr+cr))
            f1=(b*rl*vl-a*rr*vr+a*b*(rr-rl))/(b-a+1e-30)
            if rule=='mom': ul,ur,fl,fr=rl*vl,rr*vr,rl*vl**2+rl*hl/(n+1),rr*vr**2+rr*hr/(n+1)
            else: ul,ur,fl,fr=vl,vr,.5*vl**2+hl,.5*vr**2+hr
            f2=(b*fl-a*fr+a*b*(ur-ul))/(b-a+1e-30); z=np.zeros((2,N)); z[0,1:-1]=-(f1[1:]-f1[:-1])/dx; z[1,1:-1]=-(f2[1:]-f2[:-1])/dx; return z
        def adv(rho,v,dt):
            z=L_(rho,v);g=acc(rho);rn=np.maximum(rho+dt*z[0],1e-8)
            vn=(rho*v+dt*z[1]+dt*rho*g)/rn if rule=='mom' else v+dt*z[1]+dt*g
            return rn,np.where(rn<1e-6,0,vn)
        a1,b1=adv(rho,v,dt);a2,b2=adv(a1,b1,dt)
        if rule=='mom': rn=.5*(rho+a2);v=.5*(rho*v+a2*b2)/rn;rho=rn
        else: rho=.5*(rho+a2);v=.5*(v+b2)
        gv=gv+dt*np.interp(gal,x,acc(rho));gal=gal+gv*dt;t+=dt
        sep=gal[0]-gal[1]
        if sep>.3: 
            m=np.convolve(rho,np.exp(-.5*(np.arange(-60,61)*dx/.1)**2),'same');i=np.where((m[1:-1]>=m[:-2])&(m[1:-1]>m[2:])&(m[1:-1]>.1*m.max()))[0]+1
            res.append((sep,[min(abs(x[i]-g)) for g in gal],len(i),np.mean(np.interp(gal,x,m)),np.interp(0.0,x,m)))
        if res and sep<.3: break
    S=max(r[0] for r in res); out=[(r[0],np.mean([d/(r[0]/2) for d in r[1]]),r[2]) for r in res if r[0]>.7*S]
    f=[o[1] for o in out]; D=[(r[3]-r[4])/m0 for r in res if r[0]>.7*S]; Q=[r[4]/r[3] for r in res if r[0]>.7*S]; return S,min(f),np.median(f),max(o[2] for o in out),max(D),np.median(D),min(Q),np.median(Q)
if __name__=='__main__':
    print('largest difference = (mass at the galaxies - mass in the middle) / centre of one slab before, while the galaxies are at 70 per cent or more of their largest distance')
    print('the Bullet: +0.31 of about 0.36 to 0.5 at the main half, +0.18 of about 0.20 to 0.35 at the small one, so roughly +0.6 to +0.9; mass at the gas over mass at the galaxy 0.14 +- 0.17 and 0.10 +- 0.30')
    for rule in ('mom','phi'):
        for N in (1000,500):
            for mach in (0.7,1.4,2.5):
                S,a,b,p,D,dm,Q,qm=run(1.0,rule,mach,N=N); print('n 1 %s cells %4d Mach %.1f: distance %.2f, f min %.2f median %.2f, peaks up to %d | difference largest %+.2f median %+.2f | middle over galaxy smallest %.2f median %.2f'%(rule,N,mach,S,a,b,p,D,dm,Q,qm),flush=True)
