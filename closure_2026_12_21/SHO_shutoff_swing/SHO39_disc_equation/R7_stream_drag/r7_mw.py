"""R7 step 3: the belts in the Milky Way. Real mass, so a true force field: Newton of the record's baryons + Newton of shells tipped into a belt of opening s (s = 1 round).
Amount: the law on the baryons inside r (as in r7_core.py). Vertical pull at 1.1 kpc and speed in the plane; footings side by side, never pooled. Not blind; nothing fitted.   r7_mw.py"""
import os,sys,json,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H); sys.dont_write_bytecode=True; sys.path[:0]=[os.path.join(L,"R4_milky_way_gates"),H]; sys.argv=[sys.argv[0]]
import r4_mw as M4
from scipy.special import ellipk,ellipe
C,PF,G,R0,CONV,FT=M4.C,M4.PF,M4.G,M4.R0,M4.CONV,M4.FT
def rR(R,a,z): d=(R+a)**2+z*z; m=4*R*a/d; return G/(np.pi*R*np.sqrt(d))*(ellipk(m)+(R*R-a*a-z*z)/((R-a)**2+z*z)*ellipe(m))
def rz(R,a,z): d=(R+a)**2+z*z; m=4*R*a/d; return 2*G/np.pi*z*ellipe(m)/(np.sqrt(d)*((R-a)**2+z*z))
class Belt:
    def __init__(s,m,rs=np.geomspace(.3,400,1200),nb=160):
        s.m=m; Mb=np.interp(rs,m.rs,m.Mb); Mc=np.maximum.accumulate((C.nu(G*Mb/rs**2/m.a0)-1)*Mb); s.r=np.sqrt(rs[1:]*rs[:-1]); s.dM=np.diff(Mc); s.r0,s.M0=rs[0],Mc[0]; s.b=(np.arange(nb)+.5)/nb
        gs=G*np.interp(s.r,m.rs,m.Mb)/s.r**2; n=C.nu(gs/m.a0); s.V=np.sqrt(n*gs*s.r); s.fd=1/n; s.torb=2*np.pi*s.r/s.V*67.4/1e3
    def pull(s,op,R,z):
        """(inward, down) at (R,z); op = opening per shell or a number"""
        o=np.broadcast_to(np.asarray(op,float),s.r.shape)[:,None]; sb=o*s.b[None]; a=s.r[:,None]*np.sqrt(1-sb**2); h=s.r[:,None]*sb; e=.02*s.r[:,None]
        def soft(f,Z,odd): Q=np.sqrt(Z*Z+e*e); return f(R,a,Q)*(Z/Q if odd else 1)
        i=.5*(soft(rR,z-h,0)+soft(rR,z+h,0)).mean(1); d=.5*(soft(rz,z-h,1)+soft(rz,z+h,1)).mean(1); r=np.hypot(R,z); p=G*s.M0/r**2; return float((s.dM*i).sum()+p*R/r),float((s.dM*d).sum()+p*z/r)
if __name__=="__main__":
    import r7_core as K
    g=C.Grid(dR=.1,R_u=20.,dz0=.01,fmax=3000.,growth=1.05,z_u=0.); _,sel=PF.select_census(); ROWS=[(l,t) for l,t in sel if t!="mcm"]; MOD={}
    for lab,tag in ROWS:
        rho,_=PF.census_density(tag); Mc=g.cell_mass(rho); fN=M4.grid_field(g,C.solve_newton(g,Mc,C.phi_newton_point(2*Mc.sum()))[0])
        for f in FT: MOD[f,lab]=M4.Mod(fN,fN,C.A0[f])
    OP=[("round, s = 1",1.)]+[(f"belt {x:g}",x) for x in (.9,.8,.7,.6,.5,.4,.3,.2)]
    for k,x,fo in (("orb",.0025,"rate"),("orb",.005,"rate"),("orb",.01,"rate"),("orb",.01,"sq"),("orb",.02,"sq"),("lump",2,"rate"),("lump",4,"rate"),("lump",2,"sq"),("lump",4,"sq"),("stream",.005,"rate"),("stream",.01,"sq")): OP.append((f"{k} {x:g} {fo}",(k,x,fo)))
    out={}
    for f in FT:
        print(f"== {f}: total K_z/(2 pi G) at the Sun, 1.1 kpc up (published 66.4 +- 2.2), rows light to heavy | speed at 8.1 / 12 / 16 kpc minus the round relation's, km/s, mean of rows | opening at 8 kpc")
        BL={l:Belt(MOD[f,l]) for l,_ in ROWS}
        for nm,op in OP:
            kz=[]; dv=[]; o8=[]
            for l,_ in ROWS:
                b=BL[l]; m=MOD[f,l]; o=op if isinstance(op,float) else np.clip(1-K.FORM[op[2]](K.uvar(op[0],op[1],b.r,b.V,b.fd,b.torb)),.02,1)
                N=m.fN(np.array([R0]),1.1); kz.append((N[1][0]+b.pull(o,R0,1.1)[1])*CONV); o8.append(float(np.interp(R0,b.r,np.broadcast_to(o,b.r.shape))))
                dv.append([np.sqrt(R*(m.fN(np.array([R]),0.)[0][0]+b.pull(o,R,0.)[0]))-m.V(R) for R in (R0,12.,16.)])
            out[f"{f} {nm}"]=dict(kz=kz,dv=np.array(dv).tolist(),open=o8); print(f"  {nm:22s} "+" ".join(f"{v:5.1f}" for v in kz)+"  errors "+" ".join(f"{(v-66.4)/2.2:+5.1f}" for v in kz)+" | "+" ".join(f"{v:+5.1f}" for v in np.mean(dv,0))+f" | {np.mean(o8):.2f}",flush=True)
    json.dump(out,open(os.path.join(H,"r7_mw.json"),"w"),indent=1)
