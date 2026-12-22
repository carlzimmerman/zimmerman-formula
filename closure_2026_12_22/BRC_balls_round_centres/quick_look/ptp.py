"""Quick look: 'the stronger pull wins', decided at each SIZE round each PEAK of the ordinary matter (law part = SYN20's one-term-per-peak law).
Any round potential about a peak is a sum of Gaussians: phi(r) = -Int ds A(s) exp(-r^2/2s). Newton: A = 2 pi G rho_s(peak) exactly for a point and for rho ~ 1/r^2 (factor Gam(3/2)/(Gam(g/2)Gam((5-g)/2)) for slope g).
Energy per peak and size: V = Int_0^b [D x(beta) - K]_+ dbeta, x = d(beta^2 E)/dbeta, K = (2 pi)^(5/2) (k_s - mean), so that A = max(law, Newton of both)."""
import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
import sys,math,numpy as np
from scipy.interpolate import BSpline
G=4.30091e-6; KP=3.0857e19; FT={"canonical":9.3603e-11*KP/1e6,"alt":1.1312e-10*KP/1e6}; C3=(2*math.pi)**-1.5
KN=np.linspace(math.log(1e-13),math.log(1e6),86); HK=KN[1]-KN[0]; T=np.concatenate([KN[0]-HK*np.arange(3,0,-1),KN,KN[-1]+HK*np.arange(1,4)]); NB=len(T)-4
def solve():
    y=np.exp(np.linspace(math.log(1e-7),math.log(3e4),160)); r=y**-.5; ex=(np.sqrt(.25+1/y)-.5)*y; ls=np.linspace(math.log(1e-8),math.log(1e13),900); s=np.exp(ls); dl=ls[1]-ls[0]; b=C3*s**-1.5; u=b*np.sqrt(s); L=np.log(u); ok=(L>KN[0])&(L<KN[-1]); q=r[:,None]**2/s[None,:]; k=C3*(r[:,None]/s[None,:])*np.exp(-q/2)*s*dl*b
    A=np.zeros((len(r),NB))
    for j in range(NB):
        B=BSpline.basis_element(T[j:j+5],extrapolate=False); S=np.nan_to_num(B(L))*ok; S1=np.nan_to_num(B.derivative()(L))*ok; E=S/np.sqrt(u); uE=(S1-S/2)/np.sqrt(u); A[:,j]=(k*(4*E+uE-q*E)).sum(1)
    t=y+ex; R=np.diff(np.eye(NB),3,axis=0)*3e-4; X=np.linalg.lstsq(np.vstack([A/t[:,None],R]),np.concatenate([ex/t,np.zeros(len(R))]),rcond=None)[0]; print("one peak gives the law within %.1e"%(np.abs(A@X-ex)/t).max()); return X
if os.path.exists(os.path.join(os.path.dirname(os.path.abspath(__file__)),"E.npy")): X=np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)),"E.npy"))
else: X=solve(); np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)),"E.npy"),X)
_b=BSpline(T,X,3); UG=np.exp(np.linspace(KN[0]+.1,math.log(3e4),40000)); LG=np.log(UG); _S=_b(LG); _S1=_b.derivative()(LG); EG=_S/np.sqrt(UG); PG=UG**2*EG; XG=UG*(2*EG+(_S1-_S/2)/np.sqrt(UG))      # b^2E = A^2 P(u), x = A X(u), A = a0/(G sqrt s)
JM=int(np.argmax(XG)) if np.any(np.diff(XG)<0) else len(XG)-1
def law(gN,a0): return gN*(.5+np.sqrt(.25+a0/np.maximum(gN,1e-300)))
def extra(r,M,cold,a0,bbar=0.,mode="max",smin=1e-3,smax=None,dl=.05):
    """extra inward pull on ordinary matter and light at radii r, and extra pull on cold; cold(s) = smoothed cold density at the peak, less its mean"""
    r=np.atleast_1d(np.asarray(r,float)); smax=smax or (60*r.max())**2; s=np.exp(np.arange(2*math.log(min(smin,.02*r.min())),math.log(smax),dl)); g0=C3*s**-1.5; b=M*g0+bbar; A=a0/(G*np.sqrt(s)); u=b/A; D=(M*g0/b)**3; x=A*np.interp(np.log(u),LG,XG); P=A*A*np.interp(np.log(u),LG,PG); K=(2*math.pi)**2.5*cold(s) if mode=="max" else 0*s
    t=K/np.maximum(D*A,1e-300); u1=np.interp(t,XG[:JM+1],UG[:JM+1]); op=(t<XG[JM])&(u>u1); u1=np.where(K>0,u1,0.); P1=A*A*np.where(K>0,np.interp(np.log(np.maximum(u1,UG[0])),LG,PG),0.); Q=np.where(op,D*(P-P1),0.); Vb=np.where(op,np.maximum(D*x-K,0.),0.); Lb=np.where(op,b-A*u1,0.)
    # variation: db = g0 e^{-q/2}; d ln D = [(3-q)/(M g0) - 3/b] db ; V depends on D through D x > K : dV/dlnD = Q
    q=r[:,None]**2/s[None,:]; e=np.exp(-q/2); a0_=Vb+Q*(3/(M*g0)-3/b); a1=Q/(M*g0); w=G*C3*(r[:,None]/s[None,:])*e*s*dl      # phi=-G C3 Int ds e (a0_-q a1)
    return (w*(a0_+(2-q)*a1)).sum(1),-(G*2*math.pi*(r[:,None]/s[None,:])*e*s*dl*Lb).sum(1)
if __name__=="__main__":
    a0=FT["canonical"]; r=np.array([.5,3.,20.,200.,1000.]); 
    for M in (1e8,1e11): gN=G*M/r**2; print("control, lone point %.0e, total over the law:"%M,np.round((gN+extra(r,M,None,a0,mode="law")[0])/law(gN,a0),4))
    print("E at u=1e-6,1e-4,1e-2,1,100:",["%.4g"%np.interp(math.log(v),LG,EG) for v in (1e-6,1e-4,1e-2,1.,100.)]," x rises all the way:",JM==len(XG)-1)
    B=os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","..","BLW_window_law","BLW6_with_cold"); sys.path.insert(0,B); import blw6_lib as L6
    R=np.array([3,6,12,25,50,100,200,400.]); print("dex over the hand rule max(law, Newton of both) at",R)
    for ft,a0 in FT.items():
        for M in (1e9,1e10,6e10,2e11):
            M2=L6.m200(M); cs,cm=L6.shells(M2,0.); c=lambda s: (C3*s[:,None]**-1.5*np.exp(-cs[None,:]**2/(2*s[:,None]))*cm).sum(1); gb=G*M/R**2; N=G*(M+L6.coldin(M2,R,0.))/R**2; H=np.maximum(law(gb,a0),N)
            for bb in (0.,6.7): e,ec=extra(R,M,c,a0,bb); print("%-9s %.0e fog %.1f:"%(ft,M,bb),np.round(np.log10((N+e)/H),3),"" if bb else " law/Newton: %s"%np.round(law(gb,a0)/N,2),flush=True)
