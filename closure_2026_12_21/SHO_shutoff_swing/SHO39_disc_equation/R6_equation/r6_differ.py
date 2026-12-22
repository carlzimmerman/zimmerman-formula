"""R6: where do "one orbit = 290 Myr", "2 kpc" and "one disc length" differ most? Predicted speeds only: set-A mass models at the middle mass-to-light node, a0 = 0.9e-10; the observed speed is not used. All three switches: share settled 1/(1+u^2).
Then a Milky Way-like model (E4's: stars 4.6e10, 2.5 kpc; gas 1.2e10, 5 kpc) and other ideal discs, with the vertical pull 1.1 kpc up, equation H included."""
import numpy as np, r6_score as Q, r6_make as K, s39_fit as F; from scipy.interpolate import RegularGridInterpolator as RG
E,Z,S=Q.E,Q.Z,K.S; G=S.G; H0=67.4; rows=[]
for n in F.names("A"):
    x=F.NM[n]; q=E.z(x); R=q["R"]; r=R[None,None]; c=Z.CLOUD["s"](q,r); t=Z.torb(q,r)/.02; e=q["act"]-q["gN"]; ok=F.C.used(x)
    v={}
    for k,u in (("orbit",t),("2kpc",np.broadcast_to(r/2,t.shape)),("length",np.broadcast_to(r/x["Rd"],t.shape))): w=1/(1+u*u); v[k]=np.sqrt(np.maximum(q["gN"]+w*e+(1-w)*c,1e-9)*r)[2,2]
    for a,b in (("orbit","2kpc"),("orbit","length"),("2kpc","length")):
        d=np.where(ok&(R>.3*x["Rd"]),v[a]-v[b],0); i=np.argmax(abs(d)/np.maximum(v[a],1)); rows.append((a+" - "+b,n,x["Rd"],R[i],R[i]/x["Rd"],v[a][i],d[i],100*d[i]/v[a][i],x["e"][i] if "e" in x else np.nan,x["incl"] if "incl" in x else np.nan))
print("largest differences in predicted speed, set A, beyond 0.3 disc lengths; km/s")
for p in ("orbit - 2kpc","orbit - length","2kpc - length"):
    print(p)
    for z in sorted([z for z in rows if z[0]==p],key=lambda z:-abs(z[7]))[:7]: print(f"   {z[1]:12s} Rd {z[2]:5.2f}  at R {z[3]:5.1f} kpc = {z[4]:.1f} Rd  V {z[5]:5.0f}  difference {z[6]:+5.1f} km/s = {z[7]:+.1f} %   point error {z[8]:.1f}")
def model(nm,comps,Rs):
    for foot,a in (("canonical",.93603e-10),("alt",1.1312e-10)):
        a0=a/S.ACC; g=S.Grid(.02,5000,220,90); o=K.Ops(g); M=sum(g.mass(lambda R,z:m/(4*np.pi*l*l*h)*np.exp(-R/l-z/h)) for m,l,h in comps); PN=g.newton(M); fa,fc=g.grads(PN); X=(g.op(S.nu_s(fa/a0),S.nu_s(fc/a0))@PN.ravel()).reshape(M.shape)/(4*np.pi*G)-M; psi=g.newton(X)
        r=g.rf; mb=np.concatenate([[0],2*M.sum(1).cumsum()]); mc=K.law(mb,r,a0); mc[0]=0; P=g.newton(K.shells(g,mc)); Rd=comps[0][1]; gN=g.gplane(PN,Rs); rd=S.nu_s(gN/a0)*gN; to=2*np.pi*np.sqrt(Rs/rd)*H0/1e3/.02
        def kz(pot,Rk): f=RG((g.xc,g.tc),pot); p=lambda z:float(f((.5*np.log(Rk**2+z*z),np.arctan2(Rk,z)))); return (p(1.25)-p(.95))/.3/(2*np.pi*G)/1e6
        gr=lambda pot:g.gplane(pot,Rs); A,C=gr(psi),gr(P); ka=np.array([kz(PN+psi,x) for x in Rs]); kc=np.array([kz(PN+P,x) for x in Rs]); print(f"{nm}, {foot}: R {Rs} kpc, V_round {np.round(np.sqrt(rd*Rs),1)}, orbit {np.round(to*.02/H0*977.8,2)} Gyr")
        L=[("action",1+0*Rs),("cloud",0*Rs),("orbit 290 Myr",1/(1+to**2)),("2 kpc",1/(1+(Rs/2)**2)),("one length",1/(1+(Rs/Rd)**2))]
        for lab,w in L: print(f"   {lab:14s} V "+" ".join(f"{v:6.1f}" for v in np.sqrt((gN+w*A+(1-w)*C)*Rs))+"   K_z "+" ".join(f"{v:5.1f}" for v in w*ka+(1-w)*kc))
        pt=psi-o.heat(psi-P,2.); print("   equation H, 2  V "+" ".join(f"{v:6.1f}" for v in np.sqrt((gN+gr(pt))*Rs))+"   K_z "+" ".join(f"{kz(PN+pt,x):5.1f}" for x in Rs),flush=True)
model("Milky Way-like",[(4.6e10,2.5,.3),(1.2e10,5.,.1)],np.array([4.,6,8.12,12,16]))
model("giant low surface brightness disc (1.5e11, 20 kpc)",[(1.5e11,20.,1.)],np.array([4.,8,12,20,40]))
model("tiny dwarf (1e7, 0.3 kpc)",[(1e7,.3,.1)],np.array([.15,.3,.6,1.,1.5]))
