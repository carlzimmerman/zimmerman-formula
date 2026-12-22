"""Section 7's table again with nothing left out: T2 with H2 solved, D of the halo, D's push and the halo's answer (lens3.py), for the lenses and for the Local Group's edge (a lone lump, mean of the time). python3 -W ignore reach2.py canonical|alt"""
import os,sys; FT=sys.argv[1]; HERE0=os.path.dirname(os.path.abspath(__file__)); __file__=os.path.join(HERE0,"lens3.py"); s_=open(__file__).read(); exec(compile(s_[:s_.index('if __name__')],"lens3","exec"),globals()); sys.path.insert(0,HERE0); import edge as E
NA,NX=110,420
def edge3(M,foot,sig,X):
    """edge.edge with the full T2 pull, tabled in log a and log r"""
    global FOG,RB,EXC
    keep=RB,EXC; RB=3*.07**2*.3/(8*math.pi*E.G); EXC=True      # the expansion's own mean, and rho_s from the excess, as edge.py
    la=np.linspace(math.log(.02),math.log(1.6),NA); x=np.geomspace(20,6000,NX); one=(np.array([1e-3,2e-3]),np.array([1.,1.])); T=[]; old=FOG
    for l in la: FOG=X; T.append(T2(M,one,foot,sig,x,z=math.exp(-l)-1) if X else 0*x)
    FOG=old; RB,EXC=keep; T=np.array(T)*E.G/GK; lx=np.log(x); H0,Om=70.,.3; h0=H0/1e3; rb0=3*h0*h0*Om/(8*math.pi*E.G); L=h0*h0*(1-Om); sq=math.sqrt(1-Om); age=2/(3*sq)*math.asinh(math.sqrt((1-Om)/Om))/h0; a_=lambda t:(Om/(1-Om))**(1/3)*math.sinh(1.5*sq*h0*t)**(2/3)
    def acc(r,t):
        u=min(max((math.log(a_(t))-la[0])/(la[1]-la[0]),0),NA-1.001); i=int(u); w=min(max((math.log(r)-lx[0])/(lx[1]-lx[0]),0),NX-1.001); j=int(w); u-=i; w-=j; e=(1-u)*((1-w)*T[i,j]+w*T[i,j+1])+u*((1-w)*T[i+1,j]+w*T[i+1,j+1]); return -E.G*M/r**2-e+L*r
    def fly(d):
        ai=.02; t=math.asinh(math.sqrt((1-Om)/Om)*ai**1.5)*2/(3*sq)/h0; r=(3*M/(4*math.pi*rb0/ai**3*(1+d)))**(1/3); v=h0*math.sqrt(Om/ai**3+1-Om)*r*(1-d/3)
        while v>0 and t<3*age:
            dt=min(.006*t,.015*r/abs(v)+1e-9); k=acc(r,t); vh=v+k*dt/2; r2=r+vh*dt; v2=vh+acc(r2,t+dt)*dt/2
            if v2<=0: f=v/(v-v2); return t+f*dt,r+f*(r2-r)
            r,v,t=r2,v2,t+dt
        return 9*age,r
    lo,hi=.0005,1.5
    for _ in range(30):
        m=math.sqrt(lo*hi); Tt,Rr=fly(m); lo,hi=(m,hi) if Tt>age else (lo,m)
    return Rr/1e3 if lo>.0006 else float('nan')      # nan: the search ran into its floor
print("[%s] control, no T2, 2e12: %.2f Mpc (edge.py: %.2f)"%(FT,edge3(2e12,FT,.05,0),E.edge(2e12,1,0,t2=False)[0]),flush=True)
t_=np.maximum(law_(.05*nn,1.)-nn,0); MEM[.05]=(t_,np.concatenate([[0],np.cumsum((t_[1:]*nn[1:]+t_[:-1]*nn[:-1])/2*.04)])); SW["push"]=False; a=edge3(2e12,FT,.05,1); SW["push"]=True; MEM.clear(); b_=E.edge(2e12,E.A0[FT],.05)[0]; print("[%s] control, T2 as edge.py has it (law as wanted, no push), X = 1: %.3f Mpc, edge.py %.3f %s"%(FT,a,b_,"PASS" if abs(a/b_-1)<.02 else "FAIL"),flush=True)
for sig in (.05,.08):
    for X in (1,3,10,30): FOG=X; t=tab3(FT,sig); v=li(t); print("[%-9s] sigma %.2f, T2 lets go at %2dx: KRR %6.1f | Li %5.1f%s (level %.2f) | edge for 2e12 %.2f Mpc"%(FT,sig,X,krr(t,FT),v[0]," ok" if v[0]<30.58 else "",v[1],edge3(2e12,FT,sig,X)),flush=True)
