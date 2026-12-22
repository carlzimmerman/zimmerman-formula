"""SYN18 R8 and R9: the Sun's planets with sizes below L* carrying no law, and how much of a halo's own field a small body feels at its own sizes.
python3 -B syn18_near.py -> syn18_near.out. Units: a = 1 length, a0 = 1. No data. Information only; kappa = 1/2 and L* FITTED; footings never pooled."""
import sys,json,numpy as np
sys.dont_write_bytecode=True
from syn18_round import Round,plummer,plummer_rho,law_extra,HERE
O=open(HERE+"/syn18_near.out","w"); BAD=0
def P(*x): print(*x,flush=True); print(*x,file=O,flush=True)
def ck(ok,m):
    global BAD; BAD+=not ok; P(("PASS " if ok else "FAIL ")+m)
PC=3.0857e16; AU=1.496e11; GMS=1.32712e20; A0=dict(canonical=9.3603e-11,alt=1.1312e-10); LST=dict(Q=dict(canonical=51.41,alt=54.75),A=dict(canonical=30.88,alt=32.0)); LINE=5.2e-27; SAT=6.9e-15; W={}
P("R8. The Sun on its own: a ball of scale 1 pc (all of it far inside L*, so only its mass counts); slope of the extra pull at the centre")
G=Round(lo=.05,hi=1e4,n=200,lmin=5.).newton(plummer_rho); r=G.r
for f in A0:
    y=GMS/(PC*PC*A0[f])
    for form in "QA":
        L=LST[form][f]; X=G.Q(y,L) if form=="Q" else G.A(plummer(r,y),y,lcut=L); i=np.argmin(abs(r-1.)); s=X[i]/r[i]*A0[f]/PC; V2=np.sqrt(GMS*A0[f])
        # the Galaxy: any extra field is a sum over sizes l >= L* of a filtered vector no longer than a0, so its slope is at most C a0 / L*
        P(f"   {f:9s} form {form} L* {L:6.2f} pc: Sun's own stretch {s:.2e} s^-2 = {s*(L*PC)**2/V2:.3f} sqrt(GM a0)/L*^2"); W[form,f]=s
from scipy.integrate import quad
# C: largest |d_n (P_1 V)| for |V| <= 1 is at most N times the integral of |third derivative tensor of the unit Gaussian| (Frobenius norm)
q=np.linspace(0,9,9001); H=np.sqrt((q**3-3*q)**2+6*(q**2-1)**2*0+3*2*q*q); N=np.sqrt(2.); C=N*np.trapz((2*np.pi)**-1.5*np.exp(-q*q/2)*H*4*np.pi*q*q,q)
for form in "QA":
    for f in A0:
        g=C*A0[f]/(LST[form][f]*PC); t=g+W[form,f]; st=t*9.58*AU; ck(t<LINE and st<SAT,f"{f:9s} form {form}: stretch at most {t:.1e} s^-2 with the Galaxy's share at its upper bound (line {LINE:.1e}); Sun to Saturn at most {st:.1e} m/s^2 (line {SAT:.1e})")
P(f"   (upper bound constant C = {C:.2f}; the Galaxy's true share is smaller, no galaxy fills a0 at every size)")
P("\nR9. A host ball of scale 1 and g_N/a0 = y at its scale; the host's own filtered field at distance D at the body's size l, over the host's full pull there (form A; form Q's is zero outside the matter)")
G=Round().newton(plummer_rho); r=G.r; top=0
for y in (.1,1.,10.):
    X=G.A(plummer(r,y),y); tot=plummer(r,y)+X
    for D in (30.,100.,300.):
        v=[]
        for q in (.03,.1,.3):
            i=np.argmin(abs(np.log(G.L/(q*D)))); g=abs(np.interp(np.log(D),np.log(r),y*G.pn[i]+G.M[i]@X)); v.append((G.L[i]/D,g/np.interp(np.log(D),np.log(r),tot)))
        P(f"   y {y:5.1f} D {D:5.0f}: "+"; ".join(f"l = {a:.3f} D: {b:.4f}" for a,b in v)); top=max(top,v[1][1])
ck(top<.1,f"R9 (votes only in the after-the-fact word): at l = D/10 a body feels at most {top:.3f} of the host's pull (line 0.1); the law that reads the pull at one point: 1")
P("ALL PASS" if not BAD else f"{BAD} FAIL")
