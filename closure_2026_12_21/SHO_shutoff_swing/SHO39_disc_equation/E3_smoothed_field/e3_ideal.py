"""ideal exponential discs: D = ln V - ln V_round for every member of the class. python e3_ideal.py > e3_ideal.out"""
import e3_core as E, numpy as np, s39_ideal as I; S=E.S; A0=I.A0; Rd=3.
L=[("quasi-linear",E.fixed(0))]
for l in (.05,.1,.2,.4,1.): L.append((f"smooth l={l}Rd",E.fixed(l*Rd)))
L+=[("smooth n=4 l=.2",E.fixed(.2*Rd,4)),("response only .2",E.fixed(.2*Rd,read=False)),("read only .2",E.fixed(.2*Rd,resp=False)),("sharpen 1.5 l=.2",E.fixed(.2*Rd,a=1.5)),("sharpen 1.5 l=.5",E.fixed(.5*Rd,a=1.5)),("sharpen 1.5 l=1",E.fixed(Rd,a=1.5)),("sharpen 2 l=.2",E.fixed(.2*Rd,a=2.)),("sharpen 2 l=.5",E.fixed(.5*Rd,a=2.))]
for k in ("pot","grad","mix","rM","low"): L+=[(f"{k} c={c}",E.local(k,c*(Rd if k=='low' else 1))) for c in (.1,.3,.6)]
print(" "*22+" ".join(f"{q:6.2f}" for q in I.RR))
for y in (.03,.3,3.):
    g,m=I.disc("exp",Rd,.1*Rd,y*A0*Rd**2/S.G); R=I.RR*Rd; N=g.gplane(g.newton(m),R); rd=S.nu_s(N/A0)*N; print("GM/Rd2a0",y)
    for n,e in L:
        with np.errstate(all="ignore"): print(f"{n:22s}"+" ".join(f"{q:+.3f}" for q in .5*np.log(g.gplane(e(g,m,A0),R)/rd)),flush=True)
