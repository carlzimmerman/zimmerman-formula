"""E7: media around a flattened mass on the SHO23 grid (upper half; M = mass per cell). Each returns the full potential. The disc pulls as Newton says; the medium is a real mass with its own pull.
Rerun ideal discs: python3 e7_media.py > e7_media.out"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H)
for p in (L,os.path.join(L,"..","SHO23_disc_field_kappa")): sys.path.insert(0,p)
import numpy as np, sho23_solver as S
G=S.G
def shell(g,M): return 2*M.sum(1)                                     # both halves, per radial shell
def extra(gs,a0): return (S.nu_s(np.maximum(gs,1e-30)/a0)-1)*gs
def law_shells(g,M,a0):
    """medium mass per shell so that the enclosed baryons obey g_x (g_x + g_N) = a0 g_N at every shell edge"""
    mb=np.concatenate([[0],np.cumsum(shell(g,M))]); return np.diff(extra(G*mb/g.rf**2,a0)*g.rf**2/G)
def poisson(g,M): return g.newton(M)
def avg(g,P): return P@g.dc
def vol(g): return 2*np.pi*(g.rf[1:]**3-g.rf[:-1]**3)[:,None]/3*g.dc[None,:]     # upper half
def spread(g,m): return m[:,None]*g.dc[None,:]/2                       # shells made round, upper half
def round_extra(g,M,a0): return poisson(g,M+spread(g,law_shells(g,M,a0)))
def shaped(g,M,a0,tol=1e-6,info=None,**k):
    """medium density constant on surfaces of equal total potential; mass in each shell as the law asks (by hand), its flattening solved self-consistently"""
    m=law_shells(g,M,a0); V=vol(g); r1=np.maximum(m,0)/(2*V.sum(1)); P=round_extra(g,M,a0)
    for it in range(60):
        A=np.maximum.accumulate(avg(g,P)); A=A+np.arange(len(A))*1e-12*abs(A[0]); R=np.exp(np.interp(P,A,np.log(np.maximum(r1,1e-30)))); R*=(r1/np.maximum((R*V).sum(1)/V.sum(1),1e-300))[:,None]
        Q=poisson(g,M+R*V); d=np.abs(Q-P).max()/np.ptp(Q); P=.3*P+.7*Q
        if d<tol: break
    if info is not None: info.update(it=it,d=d,R=R)
    return P
def iso(g,M,a0,edge=5.889,tol=1e-6,info=None,**k):
    """isothermal medium, sigma^2 = sqrt(G M a0)/2 (the galaxy's total mass put in by hand), medium mass inside edge x r_M as the law asks"""
    Mt=2*M.sum(); rM=np.sqrt(G*Mt/a0); s2=np.sqrt(G*Mt*a0)/2; w=vol(g)*(g.rc<edge*rM)[:,None]; mx=Mt*(-.5+np.sqrt(.25+edge**2)); P=round_extra(g,M,a0)
    for it in range(400):
        e=np.exp(-(P-P.min())/s2)*w; e*=mx/(2*e.sum()); Q=poisson(g,M+e); d=np.abs(Q-P).max()/np.ptp(Q); P=.7*P+.3*Q
        if d<tol: break
    if info is not None: info.update(it=it,d=d,R=e/np.maximum(vol(g),1e-300))
    return P
def deep(g,M,a0):
    """published superfluid: Newton plus phonon pull sqrt(a0 g_N) (its field equation in the quasi-linear form)"""
    PN=g.newton(M); a,c=g.grads(PN); f=lambda q:np.sqrt(a0/np.maximum(q,1e-12)); return g.lu.solve(g.op(f(a),f(c))@PN.ravel()).reshape(PN.shape)
LAM=1.0*.6**2/(2.51*2.435e27)/1.97327e-7*3.0857e19                     # 1/kpc: sqrt(beta-1) m^2/(alpha M_Pl) with m 0.6 eV, alpha 2.51, beta 2 (1507.01019 eq. 46, 60, 75)
def bk(g,M,a0,lam=LAM):
    """the same plus the weight of the condensate, 4 pi G rho = lam x |phonon pull|"""
    C=deep(g,M,a0); a,c=g.grads(C); q=np.vstack([a[:1],(a[1:]+a[:-1])/2]); return g.newton(M)+C+(poisson(g,lam*q/(4*np.pi*G)*vol(g)) if lam else 0)
def bk0(g,M,a0): return bk(g,M,a0,0.)
def smooth_source(Lk):
    """extra pull from the round law on baryons spread over a length Lk (Plummer ball, exact for Lk >> disc)"""
    return lambda g,M,a0,R: extra(G*2*M.sum()*R/(R*R+Lk*Lk)**1.5,a0)
if __name__=="__main__":
    import s39_ideal as I, time; from scipy.interpolate import RectBivariateSpline as Sp
    A0=I.A0; Rd=3.; RR=np.array([.5,1,1.5,2,2.5,3,4,5,6,8]); t0=time.time(); print("ln V minus ln V_round, per cent, in the plane; R/Rd:"," ".join(f"{q:6.1f}" for q in RR),"  | extra vertical / extra in-plane pull at R 2.5 Rd, z 0.4 Rd")
    for y0 in (.03,.3,3.):
        M=y0*A0*Rd**2/G; g,m=I.disc("exp",Rd,.1*Rd,M,nr=160,nt=64); R=RR*Rd; PN=g.newton(m); gN=g.gplane(PN,R); base=S.nu_s(gN/A0)*gN; rM=np.sqrt(G*M/A0)
        def vert(P):
            f=Sp(g.xc,g.tc,P-PN); k=lambda a,b:f(.5*np.log(a*a+b*b),np.arctan2(a,b))[0,0]; a,b,h=2.5*Rd,.4*Rd,.02*Rd; return ((k(a,b+h)-k(a,b-h))/(k(a+h,b)-k(a-h,b)))
        for nm,q in (("action's own field",lambda i:g.aqual(m,A0)[0]),("round extra (enclosed mass)",lambda i:round_extra(g,m,A0)),("medium on equipotentials, mass by law",lambda i:shaped(g,m,A0,info=i)),("isothermal, edge 5.9 r_M",lambda i:iso(g,m,A0,info=i)),("isothermal, edge 10 r_M",lambda i:iso(g,m,A0,edge=10.,info=i)),("superfluid, phonons only",lambda i:bk0(g,m,A0)),("superfluid with its weight",lambda i:bk(g,m,A0))):
            i={}; P=q(i); print(f"GM/Rd2a0 {y0:<5g}{nm:38s}"," ".join(f"{100*v:+6.1f}" for v in .5*np.log(g.gplane(P,R)/base)),f"  | {vert(P):.2f}",f" it {i['it']} change {i['d']:.0e}" if i else "",flush=True)
        for lk in (1,3,10): print(f"GM/Rd2a0 {y0:<5g}{'source spread over '+str(lk)+' Rd':38s}"," ".join(f"{100*v:+6.1f}" for v in .5*np.log((gN+smooth_source(lk*Rd)(g,m,A0,R))/base)))
    print(f"LAM {LAM:.4f} per kpc; r_M/Rd {[round(q**.5,2) for q in (.03,.3,3.)]}; {time.time()-t0:.0f} s")
