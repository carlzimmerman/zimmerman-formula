"""SHO23 summary: controls, budget, combination, windows, closed forms, ladder against flow. Reads sho23_fit.json and tables/.
MUTATE: the disc correction is set to zero in the controls (round relation passed off as the disc field) and kappa = 1/2 is read with the wrong density."""
import sys,os,json
import numpy as np, sho23_core as K
MUT="MUTATE" in sys.argv[1:2]; R=json.load(open("sho23_fit.json")); bad=0; nchk=0; c=K.c
def chk(n,ok):
    global bad,nchk; bad+=not ok; nchk+=1; print(f"  {'PASS' if ok else 'FAIL'}  {n}")
raw=K.load(); z0=0. if MUT else 1.
def poly(x,U,a): u,v,_=K.uv(U,np.log(a),1.0); return z0*(K.basis(u,v)@x["C"]["T"])/c.LN10
print("1. CONTROLS OF THE FIELD"); H=[];Fi=[];Q8=[];Qt=[];AL=[];TR=[]; names=sorted(f[:-11] for f in os.listdir(os.path.join(c.DATA,"sparc_data")) if f.endswith("_rotmod.dat"))
res=0
for x in raw:
    z=np.load(os.path.join(K.F.TD,x["name"]+".npz")); k=x["keep"]; res=max(res,float(z["res"]))
    if "held" in z: H.append(np.concatenate([(poly(x,.4,1.1e-10)-z["held"][0])[k],(poly(x,.63,.75e-10)-z["held"][1])[k]])); Fi.append(((z["fine"]-z0*z["base2"])[:,k]).ravel())
    q=np.load(os.path.join(c.ROOT,"closure_2026_11_06/QX8_sparc_exact_field/parts/canonical",f"{names.index(x['name']):03d}.npz"))["T"][2]
    n=np.loadtxt(os.path.join(c.DATA,"sparc_data",x["name"]+"_rotmod.dat"),ndmin=2); n=(n[:,0]>0)&(n[:,1]>0); Q8.append((poly(x,.6,9.3603e-11)-q[n])[k]); TR.append(q[n][k])
    Qt.append((z["Tq"][2,2]-z["T"][2,2])[k]); AL.append(z["T"][2,2][k])
p=lambda a,q=95:float(np.percentile(np.abs(np.concatenate(a)),q)); al=np.concatenate(AL)
chk(f"residual of every solution below 1e-6: largest {res:.1e}",res<1e-6)
chk(f"polynomial against direct solutions, 12 galaxies: median {p(H,50):.4f}, 95th percentile {p(H):.4f}, largest {p(H,100):.4f} dex (limit 0.005 at 95 %)",p(H)<.005)
chk(f"grid doubled to 320 x 96: median {p(Fi,50):.4f} (limit 0.002), 95th percentile {p(Fi):.4f} (limit 0.01), largest {p(Fi,100):.4f} dex",p(Fi,50)<.002 and p(Fi)<.01)
chk(f"record's QX8 tables: median |difference| {p(Q8,50):.4f}, 95th percentile {p(Q8):.4f} dex; size of the correction itself: median {p(TR,50):.4f}, 95th {p(TR):.4f}; limit 0.01 on the median and below half the correction at 95 %",p(Q8,50)<.01 and p(Q8)<.5*p(TR))
print("  correction T (dex) at mass-to-light 0.5, a0 = 0.9e-10, percentiles 5 16 50 84 95: "+" ".join(f"{v:+.4f}" for v in np.percentile(al,[5,16,50,84,95])))
print(f"  quasi-linear minus non-linear: median |.| {p(Qt,50):.4f}, 95th {p(Qt):.4f} dex.  points dropped {R['dropped'][0]} of {R['dropped'][1]}")
chk(f"this code without the disc and without the dropped-point rule gives SHO15's a0: {np.exp(R['sho15_repro'][0]):.4e}, {np.exp(R['sho15_repro'][1]):.4e} (9.337e-11, 1.026e-10)",abs(np.exp(R['sho15_repro'][0])/9.337e-11-1)<2e-3 and abs(np.exp(R['sho15_repro'][1])/1.026e-10-1)<2e-3)
u=c.unit("alt" if MUT else "canonical"); chk(f"kappa = 1/2 canonical is a0 = 9.36e-11: {.5*u:.3e}",abs(.5*u/9.36e-11-1)<1e-3)
b=np.array(R["base"]); st=np.array(R["stat"]); Cst=np.outer(st,st)*np.array([[1,R["corr"]],[R["corr"],1]]); k=lambda x,f="canonical":float(c.kap(x,f))
def comb(S,Cst=Cst,w=None,b=b):
    T=Cst+S.T@S; d=T[0,0]+T[1,1]-2*T[0,1]; w=float(np.clip((T[1,1]-T[0,1])/d,0,1)) if w is None else w; W=np.array([w,1-w]); pull=abs(b[0]-b[1])/d**.5; f=max(1,pull)
    return w,float(W@b),f*(W@Cst@W)**.5,f*(W@S.T@S@W)**.5,f*(W@T@W)**.5,pull
nm=list(R["sys"]); S=np.array([R["sys"][n]["v"] for n in nm]); w,y,s1,s2,s,pull=comb(S); r=np.array(R["round_same_points"]); r0=np.array(R["sho15_repro"])
print("\n2. ROUTES (kappa canonical | alt)")
for i,n in enumerate(("A gas-dominated","B whole sample")):
    print(f"  {n:16s} SHO15 {k(r0[i]):.3f} | {k(r0[i],'alt'):.3f}   round, same points {k(r[i]):.3f} | {k(r[i],'alt'):.3f}   disc field {k(b[i]):.3f} | {k(b[i],'alt'):.3f} ({100*(np.exp(b[i]-r[i])-1):+.1f} %)   a0 {np.exp(b[i]):.3e}   stat {100*st[i]:.1f} %  sys {100*(S[:,i]**2).sum()**.5:.1f} %   {R['nA' if i==0 else 'nB']}")
print(f"  correlation {R['corr']:.2f}; difference {pull:.2f} sigma; weight of A {w:.3f}; floor B {100*R['fB']:.1f} %, extra scatter A {R['s_int_A']:.3f} dex; round relation with the same weight {k(w*r[0]+(1-w)*r[1]):.3f} canonical")
print("\n3. SYSTEMATIC ITEMS (shift of ln kappa, per cent)\n  item                                     A       B    combined   total without it")
for i,n in enumerate(nm): print(f"  {n:36s} {100*S[i,0]:+6.1f}  {100*S[i,1]:+6.1f}   {100*(w*S[i,0]+(1-w)*S[i,1]):+6.1f}      {100*comb(np.delete(S,i,0))[4]:.1f}")
print(f"  statistical {100*s1:.1f}; without it {100*comb(S,Cst=0*Cst)[4]:.1f}")
geo=[nm.index(n) for n in ("star thickness x2/x0.5","gas thickness x2/x0.5","gas beyond the data, length x2/x0.5","gas rings unsmoothed","quasi-linear equation")]; W=np.array([w,1-w])
print(f"  what is left of the disc-geometry error (five items in quadrature): {100*np.sqrt(((S[geo]@W)**2).sum()):.1f} % (SHO15: 7.3)")
print("\n4. FINAL"); Wi={}
for f in ("canonical","alt"):
    v=k(y,f); Wi[f]=[v*np.exp(z*s) for z in (-1,1,-1.96,1.96)]
    print(f"  {f:9s} kappa = {v:.3f} +- {v*s1:.3f} (stat) +- {v*s2:.3f} (sys), total {v*s:.3f} ({100*s:.1f} %)   68 %: {Wi[f][0]:.3f} to {Wi[f][1]:.3f}   95 %: {Wi[f][2]:.3f} to {Wi[f][3]:.3f}   1/2 is {np.log(.5/v)/s:+.2f} sigma away")
o=comb(np.delete(S,nm.index("distance method (ladder only)"),0)); print(f"  without the new distance-method item (like SHO15's budget): {k(o[1]):.3f} | {k(o[1],'alt'):.3f}, stat {100*o[2]:.1f}, sys {100*o[3]:.1f}, total {100*o[4]:.1f} %")
S3=S.copy(); S3[nm.index("stellar mass-to-light x1.2/x0.8"),1]=-.19; o=comb(S3); print(f"  planned beside, common mass-to-light not pulled back in B: {k(o[1]):.3f} | {k(o[1],'alt'):.3f}, total {100*o[4]:.1f} %")
z=np.array(R["all_onesided"]); print(f"  all one-sided effects together: A {k(z[0]):.3f}, B {k(z[1]):.3f}, combined {k(w*z[0]+(1-w)*z[1]):.3f} canonical")
z=np.array(R["H0_73"]); h=w*z[0]+(1-w)*z[1]; print(f"  H0 = 73 everywhere: {c.kap(h,'canonical',73.):.3f} | {c.kap(h,'alt',73.):.3f}")
chk(f"systematic part {100*s2:.1f} % below 50 %",s2<.5)
print("\n5. BESIDE (kappa canonical; A, B; galaxies)")
for n,v in R["beside"].items(): print(f"  {n:36s} "+"  ".join("  -  " if q is None else f"{k(q):.3f}" for q in v[:2])+f"   {v[2]}, {v[3]}")
print("\n6. LADDER AGAINST FLOW (gap of ln a0, ladder minus flow)")
for n,v in R["ladder_flow"].items():
    print(f"  {n:8s} {v['n']} galaxies: gap {v['gap']:+.3f} +- {v['err']:.3f} ({v['gap']/v['err']:.1f} sigma); random relabelling: spread {v['perm_sd']:.3f}, chance {v['p']:.4f}")
    print(f"           gap after removing 1..5: {', '.join(f'{q:+.3f}' for q in v['greedy'])}; removed {', '.join(a+(' (ladder)' if l else ' (flow)') for a,l in v['who'])}")
    print(f"           share of {v['nchance']} chance splits of that size that shrink at least as far with 3 removals: {v['chance3']};  median distance {v['D']} Mpc, relative error {np.round(v['eD'],2).tolist()}, median gN {v['gN'][0]:.1e}, {v['gN'][1]:.1e}")
print(f"  common factor on flow distances that closes the gap: {R['flow_factor']}")
print("\n7. CLOSED FORMS ON RECORD"); V=set()
for a in range(1,9):
    for q in range(1,9):
        for e in np.arange(-2,2.1,.5):
            for t in (0,1):
                for u_ in (0,1): V.add(round(a/q*np.pi**e*2**(t/2)*3**(u_/2),10))
V=np.array([v for v in V if .1<=v<=10])
for f in Wi:
    q=Wi[f]; sh=[100*float(((V>=a)&(V<=d)).mean()) for a,d in ((q[0],q[1]),(q[2],q[3]))]
    print(f"  {f}: "+"; ".join(f"{v} {np.log(v/k(y,f))/s:+.2f} sigma ({'in 68 %' if q[0]<=v<=q[1] else 'in 95 %' if q[2]<=v<=q[3] else 'outside 95 %'})" for v in (.5,.505,.55,.59,.713,.756))+f".  chance share of 1179 forms: 68 % window {sh[0]:.1f} %, 95 % window {sh[1]:.1f} %")
print(f"  {bad} of {nchk} checks fail"); sys.exit(1 if bad else 0)
