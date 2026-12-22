"""E4 step 4: what each cloud does elsewhere. Milky Way-like baryons (stars 4.6e10, length 2.5, height 0.3 kpc; gas 1.2e10, length 5, height 0.1; no bulge), an LSB dwarf (3e8, length 1.5 kpc). Not a fit.
K_z/(2 pi G) in Msun/pc^2 at R 8.12, 1.1 kpc up; ln V against the round relation; enclosed mass at 30 kpc to 1 Mpc against the law's.   nice -n 10 python3 -B e4_other.py > e4_other.out"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.dirname(H)); sys.dont_write_bytecode=True
import numpy as np, s39_ideal as I; from scipy.interpolate import RegularGridInterpolator as RG
S=I.S; G=S.G; RC=136.
def run(nm,comps,Rs,Rk):
    for foot,a in (("canonical",.93603e-10),("alt",1.1312e-10)):
        a0=a/S.ACC; g=S.Grid(.02,5000,260,110); m=sum(g.mass(lambda R,z:M/(4*np.pi*l*l*h)*np.exp(-R/l-z/h)) for M,l,h in comps); Mb=2*m.sum(); PN=g.newton(m); P,res,_=I.solve(g,m,a0,0.); fa,fc=g.grads(PN); Q=g.op(S.nu_s(fa/a0),S.nu_s(fc/a0))@PN.ravel(); c=lambda q:np.concatenate([[0],2*q.sum(1).cumsum()])
        mph=c(Q.reshape(m.shape)/(4*np.pi*G))-c(m); ms=c(m); s=np.maximum(G*ms/g.rf**2,1e-12); mrs=ms*(S.nu_s(s/a0)-1); gN=np.maximum(g.gplane(PN,g.rf),1e-12); mv=g.rf**2*S.nu_s(gN/a0)*gN/G-ms; ex=lambda A:np.exp(-(P-P.min())/A)*g.w.sum((2,3))
        def cloud(mn): return np.interp(np.exp(g.xc),g.rf,G*mn/g.rf**2)
        def kz(pot,mn):
            f=RG((g.xc,g.tc),pot); p=lambda z:f((.5*np.log(Rk**2+z*z),np.arctan2(Rk,z))); k=(p(1.25)-p(.95))/.3; r=np.hypot(Rk,1.1); k=k+(G*np.interp(r,g.rf,mn)/r**2*1.1/r if mn is not None else 0); return float(k)/(2*np.pi*G)/1e6
        def iso(k,f): d=ex(k*np.sqrt(G*Mb*a0)); d=d*f*Mb/(2*d.sum()); return g.newton(d),c(d)
        rd=S.nu_s(np.maximum(g.gplane(PN,Rs),1e-12)/a0)*g.gplane(PN,Rs); rl=np.array([30,100,300,1000.]); law=np.interp(rl,g.rf,mrs+ms)
        out=[("round relation (plane only)",None,rd,None),("action alone",kz(P,None),g.gplane(P,Rs),law*0+np.interp(rl,g.rf,mph+ms))]
        for lab,mn in (("RM-v",mv),("RM-phi",mph),("RM-s",mrs)): out.append((lab,kz(PN,mn),g.gplane(PN,Rs)+G*np.interp(Rs,g.rf,mn)/Rs**2,np.interp(rl,g.rf,mn+ms)))
        for w in (3e5,1e6): mn=np.minimum(mph,4*np.pi/3*w*RC*g.rf**3); out.append((f"RM-phi, density <= {w:g}",kz(PN,mn),g.gplane(PN,Rs)+G*np.interp(Rs,g.rf,mn)/Rs**2,np.interp(rl,g.rf,mn+ms)))
        for f in (.1,.2,.4): p,mi=iso(2/9,f); out.append((f"action + isothermal {f:g} M_b",kz(P+p,None),g.gplane(P+p,Rs),np.interp(rl,g.rf,mph+ms+mi)))
        mi=5.41*Mb; R2=(3*6.41*Mb/(800*np.pi*RC))**(1/3); cc=5.71*(6.41*Mb/(2e12/.7))**-.084; mm=lambda u:np.log1p(u)-u/(1+u); mn=mi*mm(np.minimum(g.rf,R2)*cc/R2)/mm(cc); out.append(("action + NFW 5.41 M_b",kz(P,mn),g.gplane(P,Rs)+G*np.interp(Rs,g.rf,mn)/Rs**2,np.interp(rl,g.rf,mph+ms+mn)))
        print(f"{nm}, {foot}: V_round "+" ".join(f"{v:.1f}" for v in np.sqrt(rd*Rs))+f" km/s at R = {' '.join(f'{r:g}' for r in Rs)} kpc; baryons alone K_z {kz(PN,None):.1f}")
        for lab,k,gg,L in out: print(f"   {lab:28s} "+("K_z      " if k is None else f"K_z {k:5.1f}")+"  ln V/round "+" ".join(f"{v:+.3f}" for v in .5*np.log(gg/rd))+("" if L is None else "  mass over the law's at 30, 100, 300, 1000 kpc "+" ".join(f"{v:.3f}" for v in L/law)))
run("Milky Way-like",[(4.6e10,2.5,.3),(1.2e10,5.,.1)],np.array([1.,2,4,8.12,12,16,20,27]),8.12)
run("LSB dwarf",[(3e8,1.5,.2)],np.array([.5,1,1.5,3,4.5,6,9,12]),3.)
