"""D1: effects that change the mass distribution, solved in full. For each galaxy and each change: ln g of the action (AQUAL) and of the round relation before and after, mass-to-light 0.5, canonical a0. Stores parts/mass_GAL.npz: name -> (change of ln g round, change of ln g action).
python3 d1_mass.py K   (every 6th galaxy from K)"""
import sys,d1_core as D,numpy as np,os
from scipy.interpolate import RectBivariateSpline
import sho23_field as SF, sho23_solver as S, s39_gas as GA
F,C,Y=D.F,D.C,D.Y; a0=np.exp(F.L0)/S.ACC; U=.5
def layer(m,P,R,h):
    """pull averaged over a Gaussian layer of width h(R)"""
    g=m.g; t=np.concatenate([g.tc,np.pi-g.tc[::-1]]); f=RectBivariateSpline(g.xc,t,np.concatenate([P,P[:,::-1]],1),kx=3,ky=3); o=np.zeros(len(R)); e=.02
    for q in GA.QZ:
        z=h*q; v=[f(np.log(np.hypot(R*(1+s*e),z)),np.arctan2(R*(1+s*e),z),grid=False) for s in (1,-1)]; o+=(v[0]-v[1])/(2*e*R)/len(GA.QZ)
    return o
def run(n):
    x=F.NM[n]; m=Y.model(n); f=os.path.join(D.HERE,"parts","mass_"+n+".npz")
    if m is None or os.path.exists(f): return
    R,g,Rd=m.R,m.g,x["Rd"]; r=g.R.mean((2,3)); st=U*(m.Md+1.4*m.Mb); M0=m.Mg+st; Ms=st.sum()
    def lg(M,h=None,P0=None):
        PN=g.newton(M); P=g.aqual(M,a0,P=P0)[0]; q=(lambda P:g.gplane(P,R)) if h is None else (lambda P:layer(m,P,R,h)); gN=np.maximum(q(PN),1e-9); return np.log(S.nu_s(gN/a0)*gN),np.log(np.maximum(q(P),1e-9)),P
    b=lg(M0); o={}; add=lambda k,M,h=None:o.__setitem__(k,np.array([u-v for u,v in zip(lg(M,h,b[2])[:2],b[:2])]))
    ex=lambda L,w=.05:g.mass(lambda q,z:np.exp(-q/L-z*z/2/w/w)/w); H2=ex(.9*Rd); add("molecular gas 7 %",M0+H2/H2.sum()*Ms*.07*1.4); add("molecular gas 16 %",M0+H2/H2.sum()*Ms*.16*1.4)
    X=1/(.75-38.2*(2*Ms/1.5e24)**.22); add("helium and metals",M0+m.Mg*(X/1.33-1)); add("gas mass +10 %",M0+.1*m.Mg); o["X"]=X
    gr=lambda c:10**(-c*np.clip(r/Rd-1,-1,2))
    for c in (.03,.055,.005,-.02): add(f"gradient {c}",m.Mg+U*m.Md*gr(c)+1.4*U*m.Mb)
    for k,z in (("stars 1.5 x thicker",1.5),("stars half as thick",.5)):
        m2=SF.Model(Y._models[n],fzs=z); g2=lg(m2.Mg+U*m2.Md+1.4*U*m2.Mb,None,b[2]); o[k]=np.array([u-v for u,v in zip(g2[:2],b[:2])])
    s0=x["gas"][-1]*1e6; h=R[-1]/4; add("gas beyond the last point",M0+g.mass(lambda q,z:np.where(q>R[-1],s0*np.exp(-(q-R[-1])/h),0)*np.exp(-z*z/2/.3**2)/np.sqrt(2*np.pi)/.3))
    z=np.load(os.path.join(D.LANE,"cache","gas2_"+n+".npz")); rr,dr=GA.grid(R,GA.thinof(R)); hat=GA.hats(R,rr)@z["sig"]; sg=lambda q:np.interp(q,rr,hat,right=0)*1e6
    for k,w in (("thin",None),("h10",z["h10"]),("2h",2*z["h10"])):
        W=(lambda q:np.interp(q,R,w)) if w is not None else (lambda q:np.full(q.shape,GA.thinof(R)*2)); Mg=g.mass(lambda q,zz:sg(q)*np.exp(-zz*zz/2/W(q)**2)/np.sqrt(2*np.pi)/W(q)); q=lg(Mg+st,w,b[2]); o["layer "+k]=np.array([q[0],q[1]])
    o["base"]=np.array(b[:2]); np.savez(f,**o)
if __name__=="__main__":
    for n in D.N[int(sys.argv[1])::6]: run(n)
