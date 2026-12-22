from core import *
def run(**kw):
    o=[]
    for th,mu,ft in((.8,.01,'can'),(.5,.0063,'alt')):
        for M in(1e9,1e10,1e11):
            h=halo(th,mu,M,ft,**kw);R=h['R'];o.append([th,mu*1000,ft,M,R,h['uR'],h['SR']]+[exp(h['sol'].sol(q*R)[1]) for q in(1.3,2,4)])
            # inside test
            r=np.geomspace(R,R/1e4,4000);u=np.array([ulaw(h['x0']/x**2) for x in r]);S=h['SR']+h['mu']*np.concatenate([[0],np.cumsum((u[1:]+u[:-1])/2*-(np.diff(r)))])
            o[-1].append(min(ui/h['k'].u1(s) for ui,s in zip(u,S)))
    return o
if __name__=='__main__':
    a=run();f=open('blind_table.txt','w');f.write('theta mu footing M R uR SR u1.3 u2 u4\n')
    for l in a:
        t='%.1f %.1f %s %.0e '%tuple(l[:4])+' '.join('%.5g'%x for x in l[4:10]);f.write(t+'\n');print(t,'min u/u1 inside',l[10])
    for kw in(dict(xs=18.),dict(xs=35.),dict(rtol=1e-8)):
        b=run(**kw);print(kw,max(abs(x/y-1) for p,q in zip(a,b) for x,y in zip(p[4:10],q[4:10])))
    # independent RK4 in (S,W=r^2 f), algebraic inversion for u, fixed log grid
    for (th,mu,ft,M,l) in[(.8,.01,'can',1e10,a[1]),(.5,.0063,'alt',1e11,a[5])]:
        k=Key(th);R,uR,SR=l[4:7]
        def uinv(f,S): return brentq(lambda u:u/(1+u)-k.all(u,S)[0]-f,1e-9,10,xtol=1e-15)
        for N in(400,800):
            t=np.linspace(0,log(4),N+1);h=t[1]
            def d(t,y):
                r=R*exp(t);u=uinv(y[1]/r**2,y[0]);return np.array([-mu*u*r,-mu*r**3*k.all(u,y[0])[3]])
            y=np.array([SR,R*R*uR/(1+uR)]);
            for ti in t[:-1]:
                k1=d(ti,y);k2=d(ti+h/2,y+h/2*k1);k3=d(ti+h/2,y+h/2*k2);k4=d(ti+h,y+h*k3);y=y+h/6*(k1+2*k2+2*k3+k4)
            print('RK4 outward',M,N,'u(4R)=',uinv(y[1]/(4*R)**2,y[0]),'vs',l[9])
