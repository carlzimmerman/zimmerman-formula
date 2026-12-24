"""JLY1, after the fact, no vote: can the push hold the shape by itself, with no extra energy and no number? Calm charge carries the push's lines with it (P is the pull-back of a fixed 2-form of the body, dP = rho_c by itself). No extra energy, no number. First order, order by order.
Energy = int J W(|F P0|/J) + gravity. Quadratic form per order l, L = l(l+1), displacement a P_l outwards, b dP_l/dtheta sideways:
 1/2 g0 P0 L b'^2 r^2 + 1/2 W'' P0^2 (2a - L b)^2 + g0' P0 r [a^2 - L a b + L b^2/2] + 1/2 rho r^2 [g0' a^2 + (g0/r) L b^2] + rho r^2 [a (p'+f') + L b (p+f)/r] + (f'^2 r^2 + L f^2)/(8 pi G)
  python3 -W ignore -B jly1_lines.py -> jly1_lines.out.   Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import sys; sys.argv=[sys.argv[0]]; from jly1_milky import *
def lines(J, share=1., keep=False):
    r=J.r; n=len(r); lr=np.log(r); rm=np.sqrt(r[1:]*r[:-1]); dr=np.diff(r); mid=lambda q: np.sqrt(np.abs(q[1:]*q[:-1])); wn=np.zeros(n); wn[1:]+=dr/2; wn[:-1]+=dr/2
    Dm=sp.diags([-1/dr,1/dr],[0,1],shape=(n-1,n)).tocsr(); Am=sp.diags([np.full(n-1,.5)]*2,[0,1],shape=(n-1,n)).tocsr(); vm,vn=rm**2*dr, r**2*wn
    P0=J.gc/C4; T0=J.g0*P0; Y=J.gc**2/(C4*J.along(J.x)); gp=np.gradient(J.g0,lr)/r; c=gp*P0*r; rc=J.rc; am=lambda q: .5*(q[1:]+q[:-1]); o={}; J.a,J.b,J.dr={}, {}, {}
    Ca=sp.diags(vm*mid(rc))@Dm; DD=Dm.T@sp.diags(vm)@Dm
    for l in range(2,J.lmax+1,2):
        L=l*(l+1); Yd=sp.diags(dr*mid(Y)); cd=dr*am(c)
        Kaa=sp.diags(4*dr*mid(Y)+2*cd+vm*mid(rc)*am(gp)); Kab=-2*L*Yd@Am-L*sp.diags(cd)@Am; Kbb=Dm.T@sp.diags(vm*mid(T0)*L)@Dm+L*L*Am.T@Yd@Am+sp.diags(L*c*wn+vn*rc*J.g0/r*L)
        Cb=sp.diags(vn*L*rc/r); bc=np.zeros(n); bc[-1]=(l+1)*r[-1]; bc[0]+=l*r[0]; t=vn*L/r**2+bc
        Kt=sp.bmat([[Kaa,Kab,Ca],[Kab.T,Kbb,Cb],[Ca.T,Cb.T,(DD+sp.diags(t))/C4]],format="csc"); rhs=-np.r_[Ca@J.pb[l],Cb@J.pb[l],np.zeros(n)]; sc=1/np.sqrt(np.abs(Kt).max(1).toarray().ravel()); S=sp.diags(sc); u=sc*splu((S@Kt@S).tocsc()).solve(sc*rhs); o[l]=u[2*n-1:]*share; J.a[l],J.b[l]=u[:n-1],u[n-1:2*n-1]
        if keep: J.dr[l]=-(np.gradient(r**2*rc*np.interp(r,rm,J.a[l]),r)/r**2-rc*L*J.b[l]/r)
    J.out=o; return J
_pl=pred
def pred(kind, foot, p, q=None, eps=.003):
    if not (isinstance(kind,tuple) and kind[0]=="lines"): return _pl(kind,foot,p,q,eps)
    return newton(p)+cold_at(lines(jelly(p,foot,eps)))
fit.__globals__["pred"]=pred
def jobl(a): k,f=a; return k,f,fit(k,f)
def known():
    # the quadratic form of the push's part against the full energy int J W(P0 |v| / J), by numbers
    J=jelly(PRI[0],"canonical"); r=np.linspace(2,40,1501); I=lambda q: np.interp(np.log(r),np.log(J.r),q); g0,gc,x=I(J.g0),I(J.gc),I(J.x); P0=gc/C4; a0=J.a0; eps=J.eps
    xs=np.geomspace(1e-4,1e4,20001); Ds=xs/(1+xs)+eps*xs; Ws=np.log1p(xs)-xs/(1+xs)+eps*xs**2/2; from scipy.interpolate import CubicSpline as C3; W=C3(np.log(Ds),np.log(Ws)); w=lambda P: a0**2/C4*np.exp(W(np.log(C4*P/a0)))
    m,wm=leggauss(40); th=np.arccos(m); 
    for l in (2,4):
        L=l*(l+1); P=legs(l+1,m); T=-l*(P[l-1]-m*P[l])/np.sin(th); dT=-L*P[l]-m/np.sin(th)*T; a=np.exp(-((r-15)/4)**2); b=.7*np.exp(-((r-17)/5)**2); d=lambda q: np.gradient(q,r)
        def E(e):
            A,B=e*a,e*b; ur=A[:,None]*P[l]; ut=B[:,None]*T; Frr=1+d(A)[:,None]*P[l]; Ftr=d(B)[:,None]*T; Frt=(A[:,None]*T-ut)/r[:,None]; Ftt=1+(ur+B[:,None]*dT)/r[:,None]; Fpp=1+(ur+ut*m/np.sin(th))/r[:,None]; Jv=(Frr*Ftt-Frt*Ftr)*Fpp; v=np.hypot(Frr,Ftr); return np.trapz(((Jv*w(P0[:,None]*v/Jv))@wm)*r*r,r)
        e=1e-3; num=(E(e)+E(-e)-2*E(0))/e**2; Y=gc**2/(C4*J.along(x)); gp=np.gradient(g0,r); Q=g0*P0*L*d(b)**2*r**2+Y*(2*a-L*b)**2+2*gp*P0*r*(a*a-L*a*b+L*b*b/2); ra=num/(np.trapz(Q,r)*2/(2*l+1)); check("the quadratic form against the full energy of the carried lines, order %d"%l, abs(ra-1)<1e-3, "ratio %.5f"%ra)
if __name__=="__main__":
    comps(); LOG.clear(); OK.clear(); P("JLY1, after the fact, no vote: calm charge that carries the push's own lines, no extra energy, no number")
    known()
    for f in FT:
        J=lines(jelly(PRI[0],f),keep=True); R=np.array([3.,5.,8.12,14.,20.]); t,q=J.strain(R,.02+0*R); a,b=(pred(k,f,PRI[0]) for k in (("lines",),("jelly",FLUID,0.))); P("  %-9s at the centre of the priors: %s km/s, the calm fluid %s; squeeze in the plane at 3, 5, 8, 14, 20 kpc %s, far too large for first order: the charge flattens at equal area for nothing"%(f,np.round(np.sqrt(a[:3]*RIN),1),np.round(np.sqrt(b[:3]*RIN),1),np.round(t,1)))
    with ProcessPoolExecutor(2) as ex:
        for k,f,o in ex.map(jobl,[(("lines",),f) for f in FT]): P("  %-9s question 1: %s"%(f,line(o)))
    P("\nchecks: %d of %d pass"%(sum(OK),len(OK))); P("JLY1; information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(os.path.join(HERE,"jly1_lines.out"),"w").write("\n".join(LOG)+"\n")
