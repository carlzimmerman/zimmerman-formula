"""SYN23 blind repeat, checks K1 and K2.  python3 -B rp_checks.py alone <can|alt> [n]  ;  python3 -B rp_checks.py textbook [n]"""
from rp_S import *
np.seterr(all="ignore"); a=sys.argv[1:]; log=sys.stdout
def alone(ft,n):
    g=np.random.default_rng(4); bM=mw_ball(); bm=m_ball(bM,R); X,V,M,S=make_halo(bm,m_halo(ft,"mw",bM,400.),n,g); s,sv,sw=make_stars(pot(bm+S.m),48000,g); V-=(M@V)/M.sum(); X-=(M@X)/M.sum(); X=np.ascontiguousarray(X); s=np.ascontiguousarray(s); B=Ball(lambda r:m_ball(bM,r)); c=np.zeros(3); w=np.zeros(3); MB=bM[0].sum(); h=3./TU; out=[]
    def acc(): A=np.empty_like(X); sa=np.empty_like(s); L.gravity(len(X),X,M,len(s),s,G,1.,.7,A,sa); r=B.pull(c,X,M,A); B.pull(c,s,None,sa); return A,sa,-r/MB
    A,sa,ca=acc(); q0=[M[np.linalg.norm(X,axis=1)<z].sum() for z in(20,50,100,200)]; n0=np.linalg.norm(s,axis=1); worst=0; wm=0
    for k in range(1000):
        V+=h/2*A; sv+=h/2*sa; w+=h/2*ca; X+=h*V; s+=h*sv; c+=h*w; A,sa,ca=acc(); V+=h/2*A; sv+=h/2*sa; w+=h/2*ca
        if (k+1)%50==0:
            u=np.linalg.norm(drift(s-c,sv-w,sw)); q=np.array([M[np.linalg.norm(X-c,axis=1)<z].sum() for z in(20,50,100,200)])/q0-1; worst=max(worst,u); wm=max(wm,abs(q).max()); out.append([(k+1)*3,round(float(u),2),round(float(np.linalg.norm(drift(s-c,sv-w,sw,kind='gc'))),2)]+q.round(4).tolist()); print(out[-1],flush=True)
    json.dump(dict(ft=ft,n=n,drift_worst=float(worst),drift_end=out[-1][1],mass_change_worst=float(wm),rows=out),open(f"{P}/K1_{ft}.json","w")); print("K1",ft,"worst drift",worst,"worst mass change",wm)
def textbook(n,eps=1.,tag=''):
    mM,aM,mL,aL=100.,35.,15.,17.; gb=lambda m,a,d:G*m/(d+a)**2; x,v=X0.copy(),V0.copy(); h=-1/TU; f=lambda x:(lambda d:-(gb(mM,aM,d)+gb(mL,aL,d))*x/d)(np.linalg.norm(x)); q=f(x)
    for k in range(2000): v=v+h/2*q; x=x+h*v; q=f(x); v=v+h/2*q
    print("start",np.linalg.norm(x),v@x/np.linalg.norm(x),np.linalg.norm(v)); i,H,st=simulate(None,None,hern(1e12,35.,300.),hern(1.5e11,17.,100.),0,0,n=(int(n*.8),int(n*.2)),ns=96000,dt=3.,th=.7,seed=3,start=(x,v),log=log,eps=eps); save("K2_textbook"+tag,i,H,st); show(i,log)
def recipe(n,ns):
    """starts exactly as in SYN22's control: Gaussian speeds from round balance, held below escape; stars settled in the UNCUT ball's field"""
    def ball(m,a_,cut,k,g):
        M=lambda r:m*r*r/(r+a_)**2; f=M(cut)/m; u=np.sqrt(g.uniform(size=k)*f); r=a_*u/(1-u); q=np.geomspace(.05,cut,1500); d=1/(q*(q+a_)**3); y=d*G*M(q)/q**2; J=np.concatenate([np.cumsum(((y[1:]+y[:-1])/2*np.diff(q))[::-1])[::-1],[0]])/d; s=np.sqrt(np.interp(r,q,J)); e=iso(k,g); w=g.normal(size=(k,3))*s[:,None]; v=np.linalg.norm(w,axis=1); ve=.95*np.sqrt(2*G*m/(r+a_)); w*=np.minimum(1,ve/v)[:,None]; return e*r[:,None],w,np.full(k,f*m/k)
    def go_(g): return (*ball(100.,35.,300.,int(n*.85),g),*ball(15.,17.,100.,int(n*.15),g),*make_stars(pot(100.*R**2/(R+35.)**2),ns,g,1e-9))
    return go_
if a[0]=="recipe":
    mk=recipe(400000,96000); gb=lambda m,a,d:G*m/(d+a)**2; x,v=X0.copy(),V0.copy(); h=-1/TU; f=lambda x:(lambda d:-(gb(100.,35.,d)+gb(15.,17.,d))*x/d)(np.linalg.norm(x)); q=f(x)
    for k in range(2000): v=v+h/2*q; x=x+h*v; q=f(x); v=v+h/2*q
    i,H,st=simulate(None,None,hern(1e12,35.,300.),hern(1.5e11,17.,100.),0,0,n=(20000,5000),ns=1000,dt=4.,th=.75,seed=3,start=(x,v),log=log,eps=float(a[1]),made=mk,box=320. if 'box' in a else None); save("K2_recipe"+('_box' if 'box' in a else ''),i,H,st); show(i,log)
elif a[0]=="alone": alone(a[1],int(a[2]) if len(a)>2 else 250000)
else: textbook(int(a[1]) if len(a)>1 else 300000,*((float(a[2]),'_eps'+a[2]) if len(a)>2 else ()))
