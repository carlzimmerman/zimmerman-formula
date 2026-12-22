from core import *
def fields(h,cut):
    """l=1 modes outside: sigma(r)cos(theta) added to S. y=[sig, P=r^2 dF_r]"""
    k,mu=h['k'],h['mu'];sol=h['sol'].sol
    def d(r,y):
        S,u=np.exp(sol(r));s,su,sS,eS,w=k.all(u,S)
        fu=1/(1+u)**2-su;fS=-sS;ft=(u/(1+u)-s)/u
        v=Jp(w);eSu=sS;wp=S/(k.th*Jpp(w)*(w-v));eSS=0. if u>=w else(1. if u<v else (1+w)*(1-u/w)+S*wp*((1-u/w)+(1+w)*u/w**2))
        du=(y[1]/r**2-fS*y[0])/fu;sp=-mu*du
        # div F=-mu eta_S : P'/r^2+2 ft sig/(mu r^2)=-mu(eSu du+eSS sig)
        # note eta_Su=-s_S
        return [sp,-2*ft*y[0]/mu-mu*r*r*(-eSu*du+eSS*y[0])]
    return d
def i1(x):return np.cosh(x)/x-np.sinh(x)/x**2
def k1(x):return np.exp(-x)*(1/x+1/x**2)
def run(h,cut=20.,rtol=1e-7):
    k,mu,R,x0=h['k'],h['mu'],h['R'],h['x0'];d=fields(h,cut);r1=cut/mu
    e=1e-3
    di=lambda x:(i1(x*(1+e))-i1(x*(1-e)))/(2*x*e);dk=lambda x:(k1(x*(1+e))-k1(x*(1-e)))/(2*x*e)
    # decaying mode: inward from r1. (linear background K=1 there)
    y0=np.array([k1(cut),-r1**2*dk(cut)]);dec=solve_ivp(d,[r1,R],y0,method='DOP853',rtol=rtol,atol=1e-30,dense_output=True)
    y=dec.y[:,-1];sc=y[0]
    # growing: outward from R with two starts; use P=0 start
    gr=solve_ivp(d,[R,r1],[1.,0.],method='DOP853',rtol=rtol,atol=[1e-12,1e-8],dense_output=True)
    assert dec.success and gr.success,(dec.message,dec.t[-1],gr.message,gr.t[-1])
    N=gr.y[0,-1]/i1(cut)      # normalise to unit free amplitude far away
    # inside regular mode: (r^2 J''sig')'=2 (J'/u) sig from centre
    def din(t,y):
        r=exp(t);u=ulaw(x0/r**2);return [y[1]/(r*Jpp(u)),2*Jp(u)/u*y[0]*r]
    ri=R/300;u=ulaw(x0/ri**2);b=[ri,Jpp(u)*ri*ri]
    ins=solve_ivp(din,[log(ri),log(R)],b,method='DOP853',rtol=rtol,atol=1e-14,dense_output=True)
    si,Pi=ins.y[:,-1]          # P with J''  = r^2 J'' sig'
    # combined flux: J'' sig_in' = phi_out' - [K_par sig' ...]_out ; phi_out=sig_R (R/r)^2 ; dF_r(out)=P/R^2 (sign: =fu*(-sig'/mu)+fS sig)
    # in units sig'/: J''sig'_in = -2 sig_R/R + mu*P_out/R^2
    # sig_out= g*G + c*D ; unknown a,c for g=1/N
    g0,Pg=1/N,0.;D,PD=y[0]/sc,y[1]/sc
    M=np.array([[si,-D],[Pi/R**2+2*si/R,-mu*PD/R**2]]);rh=np.array([g0,mu*Pg/R**2]);a,c=np.linalg.solve(M,rh)
    # note mu*P sign: dF_r=-(K sig')/mu => K sig' = -mu dF_r
    M2=np.array([[si,-D],[Pi/R**2+2*si/R,-mu*PD/R**2]])
    # careful: J''s' = phi'_out - K s'_out = -2 s/R + mu dF_r,out
    free=mu/3                 # central gradient of i1(mu r)
    out={}
    out['a_pinned']=a/free
    # purely 'Xi and its flux' matching without separate phi: K s' continuous (held side: K=1/(1+u)^2)
    u=h['uR'];sp=Pi/R**2/Jpp(u)
    M3=np.array([[si,-D],[sp/(1+u)**2,mu*PD/R**2]]);a3=np.linalg.solve(M3,[g0,-mu*Pg/R**2])[0];out['a_xi_only']=a3/free
    # edge gradients
    out['sig(R)/free']=a*si/i1(mu*R);out['grad in R-/free at centre']=a*sp/free
    for q in(.1,.3,.6):
        z=ins.sol(log(q*R));uu=ulaw(x0/(q*R)**2);out['grad %.1fR'%q]=a*z[1]/(q*R)**2/Jpp(uu)/free
    def tot(r):
        z=gr.sol(r)/N+c*dec.sol(r)/sc;return z[0]/i1(mu*r)
    out['sig/free at 1.5R,2R,4R,8R']=[round(float(tot(q*R)),4) for q in(1.5,2,4,8)]
    # free-falling galaxy: no regular mode; inside e*u0(r); frame accel A (sig units: phi_out=sig-Ar, b=0)
    u0=u;u0p=(ulaw(x0/(R*1.0001)**2)-ulaw(x0/(R*.9999)**2))/(.0002*R)
    # unknown e,c,A: e u0 = g0+cD ; phi: e u0 - A R =0 (CM origin); flux: J'' e u0p = -A?...
    # inertial phi_out=0 (no dipole) ; galaxy frame phi'=A r. J''(phi-part): phi'_in'-K s' = phi'_out' - K s'_out, s=phi' in: J''e u0p = A - K s'_out
    MM=np.array([[u0,-D,0],[u0,0,-R],[Jpp(u)*u0p,-mu*PD/R**2,-1]]);e_,c_,A_=np.linalg.solve(MM,[g0,0,mu*Pg/R**2])
    out['FREE FALL: A/free']=A_/free;out['offset e kpc per unit free grad (S/kpc)']=e_/free/1.
    return out
if __name__=='__main__':
    h=halo(.8,.01,1e10,'can')
    for kw in(dict(),dict(cut=15.),dict(rtol=1e-8,cut=23.)):print(kw,run(h,**kw))
