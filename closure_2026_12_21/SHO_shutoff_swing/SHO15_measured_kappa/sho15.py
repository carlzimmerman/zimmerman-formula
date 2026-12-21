"""SHO15 summary: error table, combination, windows, closed forms, checks. Reads sho15_fit.json. --mutate: wrong gas factor in route A's direct
inversion and the wrong density; both must be caught."""
import json,sys
import numpy as np, sho15_core as c
MUT="--mutate" in sys.argv; R=json.load(open("sho15_fit.json")); bad=0
def chk(n,ok):
    global bad; bad+=not ok; print(f"  {'PASS' if ok else 'FAIL'}  {n}")
b=np.array(R["base"]); st=np.array(R["stat"]); Cst=np.outer(st,st)*np.array([[1,R["corr"]],[R["corr"],1]])
def comb(S,Cst=Cst,w=None):
    T=Cst+S.T@S; d=T[0,0]+T[1,1]-2*T[0,1]
    if w is None: w=float(np.clip((T[1,1]-T[0,1])/d,0,1))
    W=np.array([w,1-w]); pull=abs(b[0]-b[1])/d**.5; f=max(1,pull)
    return w,float(W@b),f*(W@Cst@W)**.5,f*(W@S.T@S@W)**.5,f*(W@T@W)**.5,pull
names=list(R["sys"]); S=np.array([R["sys"][n]["v"] for n in names]); w,y,s1,s2,s,pull=comb(S)
k=lambda x,f="canonical":float(c.kap(x,f))
print("1. ROUTES (kappa canonical | alt; errors in per cent of kappa)")
for i,n in enumerate(("A outer gas-dominated","B whole relation")):
    print(f"  {n:22s} a0 {np.exp(b[i]):.3e}  kappa {k(b[i]):.3f} | {k(b[i],'alt'):.3f}   stat {100*st[i]:.1f}  sys {100*(S[:,i]**2).sum()**.5:.1f}   galaxies, points {R['nA' if i==0 else 'nB']}")
print(f"  correlation of the two statistical errors {R['corr']:.2f}; difference {pull:.2f} sigma; weight of A {w:.3f}; fitted floor B {100*R['fB']:.1f} %, extra scatter A {R['s_int_A']:.3f} dex")
print("\n2. SYSTEMATIC ITEMS (shift of ln kappa, per cent)\n  item                                     A       B    combined   sigma without it")
for i,n in enumerate(names):
    o=comb(np.delete(S,i,0)); print(f"  {n:36s} {100*S[i,0]:+6.1f}  {100*S[i,1]:+6.1f}   {100*(w*S[i,0]+(1-w)*S[i,1]):+6.1f}      {100*o[4]:.1f}")
o=comb(S,Cst=Cst*0); print(f"  {'(statistical error removed)':36s} {'':22s}      {100*o[4]:.1f}")
print("\n3. FINAL")
W={}
for f in ("canonical","alt"):
    v=k(y,f); W[f]=[v]+[v*np.exp(z*s) for z in (-1,1,-1.96,1.96)]
    print(f"  {f:9s} kappa = {v:.3f} +- {v*s1:.3f} (stat) +- {v*s2:.3f} (sys), total {v*s:.3f} ({100*s:.1f} %)   68 %: {W[f][1]:.3f} to {W[f][2]:.3f}   95 %: {W[f][3]:.3f} to {W[f][4]:.3f}   1/2 is {np.log(.5/v)/s:+.2f} sigma away")
A=np.abs(S); jg=names.index("disc geometry"); S2=S.copy(); S2[jg]=A[jg]; o=comb(S2); print(f"  if disc geometry had the same sign in both routes: {k(o[1]):.3f}, total {100*o[4]:.1f} %, weight of A {o[0]:.2f}")
print(f"  plain half and half: {k(comb(S,w=.5)[1]):.3f}, total {100*comb(S,w=.5)[4]:.1f} %;  route B with the planned error weights: {k(R['base_B_planned_weights']):.3f}")
z=np.array(R["all_onesided"]); print(f"  all one-sided effects applied together: A {k(z[0]):.3f}, B {k(z[1]):.3f}, combined {k(w*z[0]+(1-w)*z[1]):.3f} canonical, {k(w*z[0]+(1-w)*z[1],'alt'):.3f} alt")
print("\n4. H0:  power of kappa in H0 (65 to 70)")
for n,v in R["H0_power"].items(): print(f"  {n:8s} A {v[0]:+.2f}   B {v[1]:+.2f}")
z=np.array(R["base_H0_73"]); h=w*z[0]+(1-w)*z[1]; print(f"  at H0 = 73 everywhere: canonical {c.kap(h,'canonical',73.0):.3f}, alt {c.kap(h,'alt',73.0):.3f}")
print("\n5. BESIDE (kappa canonical; A, B; galaxies)")
for n,v in R["beside"].items(): print(f"  {n:66s} "+"  ".join("  -  " if q is None else f"{k(q):.3f}" for q in v[:2])+f"   {v[2]}, {v[3]}")
print("\n6. CLOSED FORMS BY CHANCE")
V=set()
for p in range(1,9):
    for q in range(1,9):
        for e in np.arange(-2,2.1,.5):
            for t in (0,1):
                for u in (0,1): V.add(round(p/q*np.pi**e*2**(t/2)*3**(u/2),10))
V=np.array([v for v in V if .1<=v<=10]); rate=lambda a,d:float(((V>=a)&(V<=d)).mean()); r0=rate(.47,.71)
print(f"  {len(V)} distinct values; window 0.47 to 0.71: {100*r0:.1f} % (1 in {1/r0:.1f})")
for f in W:
    for l,i in (("68",1),("95",3)):
        r=rate(W[f][i],W[f][i+1]); print(f"  {f:9s} {l} %: {100*r:.1f} % (1 in {1/r:.1f});  the criteria's 1 in 7 becomes 1 in {7*r0/r:.1f}")
print("\n6b. AFTER THE RESULT (DEPARTURES.md, item 2; not used for the final number)")
j=names.index("stellar mass-to-light x1.2/x0.8"); S3=S.copy(); S3[j,1]=-0.19; o=comb(S3)
print(f"  if the fit may not pull the common mass-to-light back (B moves 19 % for 20 %, sho15_old.out chain 1): {k(o[1]):.3f} canonical, {k(o[1],'alt'):.3f} alt, total {100*o[4]:.1f} %, weight of A {o[0]:.2f}")
print(f"     68 % windows {k(o[1])*np.exp(-o[4]):.2f} to {k(o[1])*np.exp(o[4]):.2f} canonical, {k(o[1],'alt')*np.exp(-o[4]):.2f} to {k(o[1],'alt')*np.exp(o[4]):.2f} alt")
t=np.array([x[2] for x in R["ML_scan"]]); print("  -2lnL of route B against the common mass-to-light factor:",", ".join(f"{x[0]:.1f}: +{x[2]-t.min():.0f}" for x in R["ML_scan"]))
print("\n7. CHECKS")
chk(f"unit c sqrt(G rho): canonical {c.unit('canonical'):.5e}, alt {c.unit('alt'):.5e}; equal to c H0 sqrt(3 Omega/(8 pi))",abs(c.unit("canonical")/(c.C*67.4e3/c.MPC*np.sqrt(3*c.OL/8/np.pi))-1)<1e-12)
chk(f"route B likelihood equals SHO7's code at a common setting ({R['sho7_check'][0]:.4f}, {R['sho7_check'][1]:.4f})",abs(np.subtract(*R["sho7_check"]))<1e-3)
chk("grid and direct maximum of route B agree",abs(R["gridB"]-b[1])<0.01)
# direct inversion of the law, no fit: a0 = g^2/gN - g per galaxy
raw=c.start(); g=c.prepare(raw,gas=1/1.33 if MUT else 1.0); sel=c.selA(raw); a=[]
for x in g:
    if x["name"] in sel:
        q=sel[x["name"]]; gN=(x["g"]+.5*x["d"]+.7*x["b"])[q]/x["R"][q]*c.ACC; go=x["V"][q]**2/x["R"][q]*c.ACC; w_=1/np.maximum(x["e"][q]/x["V"][q],.03)**2
        lg=(w_*np.log(go)).sum()/w_.sum(); ln=(w_*np.log(gN)).sum()/w_.sum(); a.append(np.exp(2*lg-ln)-np.exp(lg))
a=np.array(a); m=np.median(a); v=R["sys"]["error model"]["runs"][1][0]
chk(f"route A median by direct inversion {m/c.unit('canonical'):.3f} against the median fit {k(v):.3f} (limit 5 %)",abs(np.log(m)-v)<0.05)
u=c.unit("alt" if MUT else "canonical"); chk(f"kappa = 1/2 canonical is a0 = 9.36e-11: {0.5*u:.3e}",abs(.5*u/9.36e-11-1)<1e-3)
print(f"  {bad} of 5 fail"); sys.exit(1 if bad else 0)
