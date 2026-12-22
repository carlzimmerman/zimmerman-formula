from m2 import *
def fwd(E,GM,Kq,mu,lbon):
    """ODE: start r=1e-3 kpc, return r,v today; E = energy of first phase"""
    ri=1e-3; on1=lbon>1e6
    v=np.sqrt(2*(E-phi(ri,GM,Kq,mu,0.,on1))); ton=T0-lbon if 0<lbon<1e6 else T0
    y=[ri,v]; ge=GM*(1-(Kq if on1 else 0)); t=np.sqrt(2/(9*ge))*ri**1.5
    for a,b,on in ([(t,ton,on1),(ton,T0,True)] if ton<T0 else [(t,T0,on1)]):
        f=lambda t,y:[y[1],acc(y[0],GM,Kq,mu,0.,on)]
        hit=lambda t,y:y[0]-1e-3*.5
        hit.terminal=True
        s=solve_ivp(f,(a,b),y,method='DOP853',rtol=1e-11,atol=1e-10,events=hit)
        y=list(s.y[:,-1])
        if s.t_events[0].size: return np.nan,np.nan
    return y
def tq(R,GM,Kq,mu,lbon):
    """quadrature: rest at R today -> time since r=0"""
    if lbon==0: A=Leg(R*(1-1e-13),0.,GM,Kq,mu,0.,False)
    else: A=Leg(R*(1-1e-13),0.,GM,Kq,mu,0.,True)
    out=acc(R,GM,Kq,mu,0.,lbon>0)>0
    if not out:
        A.apo=R; A.d=R; A.v=1.
        if lbon in(0,) or lbon>1e6: return A.tseg(0.,R)
        x=brentq(lambda r:A.tseg(r,R)-lbon,1e-6,R,xtol=1e-11); v=np.sqrt(A.w(x))
    else:
        # R is a minimum: go back outward; anchor sqrt at R
        if lbon>1e6: return np.nan
        A.per=R; A.apo=None
        top=R*3; x=brentq(lambda r:A.tseg(R,r)-lbon,R*(1+1e-9),top,xtol=1e-11); v=-np.sqrt(A.w(x))
    B=Leg(x,v,GM,Kq,mu,0.,False)
    return lbon+B.toper()
if __name__=='__main__':
    for s in 'AB':
        M,Kq=light(s)
        for nm,mu,z in CASES:
            lb=lb_on(z); p=(G*M,Kq,mu/1000.,lb)
            # scan E by first-phase turnaround-ish radius
            Rs=np.linspace(150,3000,115); sol=[]
            Es=[phi(R,G*M,Kq,mu/1000.,0.,lb>1e6) for R in Rs]
            # energies above the barrier too
            Emax=max(Es); Es=np.concatenate([np.unique(Es),np.linspace(Emax,Emax*.0+2000,40)[1:]])
            Es=np.sort(Es); o=[fwd(E,*p) for E in Es]
            for i in range(len(Es)-1):
                a,b=o[i][1],o[i+1][1]
                if np.isfinite(a) and np.isfinite(b) and a*b<0:
                    E=brentq(lambda e:fwd(e,*p)[1],Es[i],Es[i+1],xtol=1e-9); r,v=fwd(E,*p)
                    if abs(v)<1e-3: sol.append(r)
            q=[]
            for r in sol:
                try: q.append(brentq(lambda R:tq(R,*p)-T0,r*.995,r*1.005,xtol=1e-9))
                except Exception as e: q.append(('fail',str(e)[:40],[tq(r*f,*p)/U for f in(.995,1,1.005)]))
            kind=['rest today, pull %s'%('OUT' if acc(r,G*M,Kq,mu/1000.,0.,lb>0)>0 else 'IN') for r in sol]
            print(s,nm,'M=%.4g Kq=%.5f'%(M,Kq),'R0 ODE',sol,'quad',q,kind,flush=True)
