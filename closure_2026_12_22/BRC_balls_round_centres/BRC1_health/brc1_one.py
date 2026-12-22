"""BRC1 rows R1a, R1b: one body. python3 -B brc1_one.py [MUTATE] -> brc1_one[_MUTATE].out"""
import sys
from brc1_lib import *
MUT="MUTATE" in sys.argv; o=Out("brc1_one","_MUTATE" if MUT else ""); P=o.P
y=10**np.arange(-4,4.01,.5); t=tab1(MUT)
P("== R1a. T1 round a lone point, a0 = G = 1")
yy=np.exp(LY); m=(yy>1e-8)&(yy<1e8); P("   H over the law's extra pull at g_N/a0 = 1e-4, 1e-2, 1, 100, 1e4: "+", ".join(f"{t.k(np.array([a]))[0]/extra(a):.4f}" for a in (1e-4,1e-2,1.,1e2,1e4))+f" ; hand: 1 far out, {1/Pa(0.).real:.4f} close in")
P(f"   H > 0: {bool((t.K[m]>0).all())} ; rising in the mass: {bool((np.diff(t.K[m])>-1e-9).all())} (least step {np.diff(t.K[m]).min():.1e}; highest H {t.K[m].max():.4f} at y = {yy[m][t.K[m].argmax()]:.3g}); H never above the law's extra: {bool((t.K[m]<=extra(yy[m])*(1+1e-6)).all())}")
ly=np.arange(np.log(1e-10),np.log(1e9),.02); Mx=pushmat(ly); Y=np.exp(ly); k=t.k(Y); pull=k+Mx@k; e1=np.interp(np.log(y),ly,pull); err=np.abs((y+e1)/(y+extra(y))-1).max(); 
kf=np.maximum.accumulate(k); pf=kf+Mx@kf; ef=(Y+pf)/(Y+extra(Y))-1; j=(Y>1e-4)&(Y<1e4); z=np.where(j)[0][np.abs(ef[j]).argmax()]; xf=np.interp(np.log([10.,100.]),ly,pf/extra(Y))-1
o.row("R1a_rising",bool((np.diff(t.K[m])>-1e-9).all()),"the plan also asked that H rise with the mass. It overshoots and rings: tops and dips at y = "+", ".join(f"{np.exp(LY[i]):.3g} ({t.K[i]:.3f})" for i in t.seg()[1:5]))
P(f"   if H is forced to rise, as quick_look/var2.py does, the lone body has up to {100*np.abs(ef[j]).max():.1f} per cent too much total pull (at g_N = {Y[z]:.1f} a0), and its extra pull is {100*xf[0]:.0f} and {100*xf[1]:.0f} per cent too strong at 10 and 100 a0")
R1a=o.ck("R1a_sum",err<1e-3,f"pull of a lone point by a direct sum in ln r against the law: largest error of the total pull {err:.1e}")
bad=0.
for g in (1e-3,1e-1,1.,30.):
    v=(1e-3)**2; T=Term(1,1.,1.,L=3e-3,rmax=300.,step=.08,mut=MUT); x=np.array([[0,0,0],[1.,0,0]]); m_=np.array([g,1e-7*g]); T0,F,_=T.value(m_,x,np.array([v,v]),np.array([0,0]),breaks=(1-4e-3,1-1e-3,1.,1+1e-3,1+4e-3)); a=-F[1,0]/m_[1]; bad=max(bad,abs((a+g)/(g+extra(g))-1)); P(f"   lumps, a speck at distance 1 of a body with g_N = {g:g}: extra pull {a:.6f}, law {extra(g):.6f}")
o.ck("R1a_lumps",bad<1e-3,f"the same from the three-part variation on lumps: {bad:.1e} of the total pull")
P("\n== R1b. T2 round a lone point, sigma = 0.05")
t2=tab2(); Y,tau,K,pl,it,er=t2.info; N0=SIG/(1-SIG); d=(pl-tau)/Y; w=(Y>1e-5)&(Y<1e2); j=np.where(w)[0][np.abs(d[w]/(1+tau[w]/Y[w])).argmax()]; e2=np.abs(d[w]/(1+tau[w]/Y[w])).max(); P(f"   solved in {it} steps to {er:.0e}; asks nothing above g_N = {N0:.4f} a0; bracket open below {Y[K>1e-12].max():.4f} a0")
P("   pull asked, bracket, pull got (a0): "+" | ".join(f"y {a:g}: {np.interp(np.log(a),np.log(Y),tau):.5f} {np.interp(np.log(a),np.log(Y),K):.5f} {np.interp(np.log(a),np.log(Y),pl):.5f}" for a in (1e-4,1e-3,.01,.03,.045,.0526,.07,.1,.3,1.)))
o.row("R1b",e2<.05,f"largest miss {100*e2:.2f} per cent of the total pull, at g_N = {Y[j]:.3f} a0; it is a leftover pull inside, falling as distance^3 against Newton's: {100*np.interp(np.log(.3),np.log(Y),d):.2f} per cent at 0.3 a0, {100*np.interp(0,np.log(Y),d):.3f} at a0")
P("   both terms round a bare ordinary body, extra pull over the law's: "+", ".join(f"y {a:g}: {1+np.interp(np.log(a),np.log(Y),pl)/extra(a):.3f}" for a in (1e-5,1e-4,1e-3,.01,.05))+" (the speed squared far out is 1.22 of the law's; the two terms add)")
o.end()
