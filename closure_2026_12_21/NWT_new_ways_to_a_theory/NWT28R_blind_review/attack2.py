#!/usr/bin/env python3
"""NWT28R attacks, part 2: the discs' own evidence, a law of finite reach in discs and lenses, the unclipped lowest budget, and baryons kept as gas in the lump. Own code. Footings never pooled."""
import io, contextlib
import numpy as np
with contextlib.redirect_stdout(io.StringIO()): import attack as K
from attack import *
J["lgM200"]["low0"]=None
lo=np.array(J["table"]["low_unclipped"]); sh=np.array(J["show"]); J["lgM200"]["low0"]=list(LB+np.interp(LB,sh,np.log10(lo)))
g=np.linspace(0,1.6,81); y=np.array([sparc(0.,"a","cosmic",s=x) for x in g]); sN=g[y.argmin()]
print(f"9. Discs, no law: best share of the lane's (a) is {sN:.2f} (rms {y.min():.4f}); a common concentration x 0.67: "+", ".join(f"{(lambda z:(round(g[z.argmin()],2),round(z.min(),4)))(np.array([sparc(0.,'a','cosmic',cf=.67,s=x) for x in g]))}" for _ in (0,)))
for q,a in A0.items(): print(f"   law on top of that lump [{q}]: {sparc(a,'a','cosmic',s=sN):.4f}; of 0.6 of (a) {sparc(a,'a','cosmic',s=.6):.4f}; of half of (a) {sparc(a,'a','cosmic',s=.5):.4f}")
def sp(a0,rc,s,b="a"):
    num=den=0
    for r,go,gb,w,M in S:
        ok=(gb>0)&(go>0)[:,None]; gp=np.maximum(gb,1e-30); k=max(int(np.searchsorted(r,rc)),0); ex=np.sqrt(gp**2/4+gp*a0)-gp/2; r2=r[:,None]
        if k<len(r): kk=max(k-1,0); ex=np.where(r2>rc,(ex[kk]*r[kk]**2)[None,:]*min(rc/r[kk],1.)/r2**2,ex)        # extra weight frozen beyond r_c (isothermal inside r_c if there is no point)
        e=np.where(ok,np.log10(np.maximum(go,1e-30))[:,None]-np.log10(gp+ex+(s if not callable(s) else s(M)[None,:])*G*cold(b,M[None,:],r2,0.,1.,"cosmic")/r2**2),0); W=np.where(ok,w[:,None],0); q=(W*e*e).sum(0)/np.maximum(W.sum(0),1e-30); i=q.argmin(); num+=(W*e*e).sum(0)[i]; den+=W.sum(0)[i]
    return np.sqrt(num/den)
print("10. Law whose extra weight stops at r_c, with the counted lump: discs (rms; line 0.0660) and lenses to 400 kpc (chi2 of 20 points; masses as corrected), canonical / alt")
I4=[j for j in range(n) if 80<=RD[j]<=400]; id4=np.array([i*n+j for i in range(4) for j in I4]); C4=np.linalg.inv(C[np.ix_(id4,id4)]); c4=lambda m:(lambda r:r@C4@r)((D-m)[:,I4].ravel()); sL=np.array(SN["own no law",400])[:,None]*CO["a"]/CO["ac"]
print(f"   points {len(id4)}; no law: whole lump {c4(NEW+CO['ac']):.0f}, lens-weighed lump {c4(NEW+sL*CO['ac']):.0f}; law alone "+" / ".join(f"{c4(LAW[q]):.0f}" for q in A0)+"; law + lens-weighed lump "+" / ".join(f"{c4(LAW[q]+sL*CO['ac']):.0f}" for q in A0))
for rc in (1.,3.,5.,10.,20.,30.,60.,100.):
    o=[st(lambda M,r:law(M,np.minimum(r,rc),a)) for a in A0.values()]
    print(f"   r_c {rc:5.0f} kpc: discs + whole lump "+" / ".join(f"{sp(a,rc,1.):.4f}" for a in A0.values())+", + 0.6 lump "+" / ".join(f"{sp(a,rc,.6):.4f}" for a in A0.values())+", no lump "+" / ".join(f"{sp(a,rc,0.):.4f}" for a in A0.values())+" | lenses + whole "+" / ".join(f"{c4(m+CO['ac']):.0f}" for m in o)+", + lens-weighed "+" / ".join(f"{c4(m+sL*CO['ac']):.0f}" for m in o)+", no lump "+" / ".join(f"{c4(m):.0f}" for m in o))
print("11. Lowest budget NOT clipped at 6.41 (lane's 2.6 to 1.6 M_b row), own graders: canonical / alt")
m=st(lambda M,r:np.maximum(cold("low0",M,r,.3),0)); print("   G10a "+" / ".join(f"{sparc(a,'low0'):.4f}" for a in A0.values())+"; G11a above the law alone "+" / ".join(f"{chi(LAW[q]+m)-chi(LAW[q]):+.1f}" for q in A0)+"; same for 6.41 "+" / ".join(f"{chi(LAW[q]+CO['f'])-chi(LAW[q]):+.1f}" for q in A0))
def sm(b,cv): return st(lambda M,r:cold(b,M,r,.3,1.,cv))
for x in (3.,4.,5.): m=sm(x,"lane"); print(f"   ratio {x:.0f}: G10a "+" / ".join(f"{sparc(a,x):.4f}" for a in A0.values())+"; G11a "+" / ".join(f"{chi(LAW[q]+m)-chi(LAW[q]):+.1f}" for q in A0))
print("12. Fair share kept as gas spread like the lump and feeding the law, own projection:")
for fr in (.1,.3,1.):
    def F(M,r,a):
        x=ratio("a",M)*M; sh=nfw(x,r,.3)/x; mg=max(fr*(x/6.41-M),0)*sh; return law(M+mg,r,a)+FC*x*sh
    print(f"   {fr:.0%} of the missing baryons still there: "+" / ".join(f"{chi(st(lambda M,r:F(M,r,a))):.0f}" for a in A0.values()))
print(f"13. If all galaxies are 0.2 dex heavier than their counted mass, the mean M/M_b of host lumps 11 to 13 falls from 27 to {27/1.6:.0f}")
print("14. Discs with the lump the lenses weigh (share 1.29, 0.94, 0.61, 0.60 at lg M_b 10.21, 10.73, 10.97, 11.15, held outside), law stopping at r_c; and the best common share s, law stopping at r_c")
lw=lambda M:np.interp(np.log10(M),[10.21,10.73,10.97,11.15],SN["own no law",400])
for rc in (0.01,5.,10.,15.,20.,30.,40.,60.,1e9):
    o=[]
    for a in A0.values(): gs=np.linspace(0,1.4,29); y=np.array([sp(a,rc,x) for x in gs]); ok=gs[y<=.066]; o.append(f"{sp(a,rc,lw):.4f}; best s {gs[y.argmin()]:.2f} ({y.min():.4f}), passes for s "+(f"{ok.min():.2f} to {ok.max():.2f}" if len(ok) else "none"))
    print(f"   r_c {rc:.4g} kpc: "+" | ".join(o))
