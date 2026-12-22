#!/usr/bin/env python3
"""NWT28R step 2 and 3: independently written G10a and G11a at the counted budget, then the attacks. Uses this folder's blind code; from the lane only the committed
budget table and stored model vectors. Information only; footings never pooled."""
import os, json, glob
import numpy as np
import blind_budget as BB, blind_room as BR
from blind_room import G, A0, law, nfw, esd, D, C, RD, L, EDG, n, R0
HERE=os.path.dirname(os.path.abspath(__file__)); LN=os.path.join(HERE,"..","NWT28_halo_budget"); J=json.load(open(os.path.join(LN,"nwt28_budget.json"))); LB=np.array(J["lgMb"])
own=json.load(open("blind_budget.json")); FC=own["fc"]
def ratio(b,M):
    l=np.log10(M)
    if isinstance(b,(int,float)): return b*np.ones_like(l)
    if b=="own": return 10**np.interp(l,own["grid"],own["lg_ratio"])
    return 10**np.interp(l,LB,np.array(J["lgM200"][b])-LB)
def cold(b,M,r,z=0.,cf=1.,conv="lane"):                # lane: M200 - M_b ; cosmic: the cold share of M200 only
    x=ratio(b,M); return nfw(x*M,r,z,cf)*((x-1)/x if conv=="lane" else FC)
T={}
for l in open(os.path.join(R0,"SPARC_Lelli2016c.mrt")):
    w=l.split()
    if len(w)==19:
        try: T[w[0]]=(float(w[7]),float(w[13]))
        except ValueError: pass
U=np.arange(.3,1.2001,.01); S=[]
for fn in sorted(glob.glob(os.path.join(R0,"sparc_data","*_rotmod.dat"))):
    a=np.atleast_2d(np.loadtxt(fn)); L36,MHI=T[os.path.basename(fn)[:-11]]; r=a[:,0]; gb=(a[:,3]*abs(a[:,3]))[:,None]+U*(a[:,4]**2)[:,None]+1.4*U*(a[:,5]**2)[:,None]
    S.append((r,a[:,1]**2/r,gb/r[:,None],(np.maximum(a[:,1],1)/np.maximum(a[:,2],1))**2,1e9*(U*L36+1.33*MHI)))
def sparc(a0,b=None,conv="lane",cf=1.,s=1.,add=None):
    num=den=0
    for r,go,gb,w,M in S:
        ok=(gb>0)&(go>0)[:,None]; gp=np.maximum(gb,1e-30); g=gp/2+np.sqrt(gp**2/4+gp*a0) if a0 else gp
        if b is not None: g=g+s*G*cold(b,M[None,:],r[:,None],0.,cf,conv)/r[:,None]**2
        e=np.where(ok,np.log10(np.maximum(go,1e-30))[:,None]-np.log10(g),0); W=np.where(ok,w[:,None],0); q=(W*e*e).sum(0)/np.maximum(W.sum(0),1e-30); k=q.argmin(); num+=(W*e*e).sum(0)[k]; den+=W.sum(0)[k]
    return np.sqrt(num/den)
print("1. G10a, own grader (line 0.0660). canonical / alt / no law")
for nm,b,cv,cf in (("law alone",None,"lane",1),("6.41 M_b",6.41,"lane",1),("lane's (a)","a","lane",1),("lane's (a), cold share only","a","cosmic",1),("own budget, cold share only","own","cosmic",1),("lane's (a), 2 sigma lower","rss","lane",1)): print(f"  {nm:30s} "+" / ".join(f"{sparc(a,b,cv,cf):.4f}" for a in (*A0.values(),0.)))
# ---- lenses with the record's corrected masses (+0.095, early types +0.15 more), all 12 radii beyond 80 kpc, no neighbours
IX=[i for i in range(n) if RD[i]>=80]; HB=np.arange(8.,12.6,.1); HC=.5*(HB[1:]+HB[:-1]); lg=np.log10(L["Mgal"])+.095+.15*(L["typ"]==1); WB=[];Z=[];MED=[]
for i in range(4): m=(L["logM"]>=EDG[i])&(L["logM"]<EDG[i+1]); WB.append(np.histogram(lg[m],HB)[0]/m.sum()); Z.append(.3); MED.append(np.median(lg[m]))
def st(F): return np.array([sum(WB[i][j]*esd(lambda r:F(10**HC[j],r)) for j in range(len(HC)) if WB[i][j]>1e-4) for i in range(4)])
cid=np.array([i*n+k for i in range(4) for k in IX]); CI=np.linalg.inv(C[np.ix_(cid,cid)])
def chi(m,d=None): r=((D if d is None else d)-m)[:,IX].ravel(); return r@CI@r
NEW=st(lambda M,r:np.full_like(r,M)); LAW={q:st(lambda M,r:law(M,r,a)) for q,a in A0.items()}; CO={k:st(lambda M,r:cold(b,M,r,.3,1.,cv)) for k,(b,cv) in dict(a=("a","lane"),ac=("a","cosmic"),own=("own","cosmic"),f=(6.41,"lane")).items()}
print("\n2. G11a, own projection, 48 points, no neighbour term (lane: law 127 / 95, floor 131 / 149, (a) 1393 / 1589, Newton + (a) 506)")
for k,v in dict(LAW,Newton=NEW).items(): print(f"  {k:9s}: alone {chi(v):.0f}, + 6.41 {chi(v+CO['f']):.0f}, + (a) {chi(v+CO['a']):.0f}, + (a) cold share only {chi(v+CO['ac']):.0f}, + own budget {chi(v+CO['own']):.0f}")
# ---- 3. the sample's own evidence
print("\n3. What the lenses themselves ask of the lump: best share s of the lane's (a), by lens bin (points 80 to 400 kpc; then all)")
Zv=np.load(os.path.join(LN,"nwt28_vec.npz")); V=lambda k:Zv[k].reshape(4,n)
def fit(base,dm,i,rmax,d=None):
    k=[j for j in IX if RD[j]<=rmax]; ci=np.linalg.inv(C[np.ix_([i*n+j for j in k],[i*n+j for j in k])]); x,y=dm[i,k],((D if d is None else d)-base)[i,k]; A=x@ci@x; s=x@ci@y/A; r=y-s*x; return s,1/np.sqrt(A),r@ci@r
vN=V("NEWTON + (a)|canonical")-(V("(a) counting|canonical")-V("law alone|canonical")); SN={}
for lab,base,dm in [("harness no law",vN,V("(a) counting|canonical")-V("law alone|canonical"))]+[(f"harness {q}",V(f"law alone|{q}"),V(f"(a) counting|{q}")-V(f"law alone|{q}")) for q in A0]+[("own no law",NEW,CO["a"])]+[(f"own {q}",LAW[q],CO["a"]) for q in A0]:
    for rm in (400,3000): o=[fit(base,dm,i,rm) for i in range(4)]; SN[lab,rm]=[x[0] for x in o]; print(f"  {lab:18s} to {rm} kpc: "+"  ".join(f"{s:.2f}+-{e:.2f} ({c:.0f})" for s,e,c in o))
sN=np.array(SN["harness no law",400])[:,None]; print("  lump of the weight the lenses ask for with no law, then the law on top: "+", ".join(f"{q} {chi(V(f'law alone|{q}')+sN*(V(f'(a) counting|{q}')-V(f'law alone|{q}'))):.0f} (law alone {chi(V(f'law alone|{q}')):.0f})" for q in A0)+f"; no law {chi(vN+sN*(V('(a) counting|canonical')-V('law alone|canonical'))):.0f}")
print("\n4. Data level moved by the 20 per cent by which the two stacks differ: chi2 law alone / law + (a); best common share")
for f in (.8,1.,1.2):
    o=[]
    for q in A0:
        b=V(f"law alone|{q}"); dm=V(f"(a) counting|{q}")-b; d=D*f; x=dm[:,IX].ravel(); y=(d-b)[:,IX].ravel(); s=x@CI@y/(x@CI@x); o.append(f"{q} {chi(b,d):.0f} / {chi(b+dm,d):.0f}, s {s:.2f}")
    print(f"  data x {f}: "+"; ".join(o))
# ---- 5. reach
print("\n5. A law whose extra weight stops growing at r_c, plus the whole counted lump (cold share only), own projection: chi2 (canonical / alt); G10a does not see r_c beyond the discs")
for rc in (30.,50.,100.,200.,300.,1000.,1e9):
    o=[st(lambda M,r:law(M,np.minimum(r,rc),a)) for a in A0.values()]; x=CO["ac"][:,IX].ravel(); ss=[]
    for m in o: ss.append((x@CI@(D-m)[:,IX].ravel())/(x@CI@x))
    print(f"  r_c {rc:.0f} kpc: law alone "+" / ".join(f"{chi(m):.0f}" for m in o)+", + lump "+" / ".join(f"{chi(m+CO['ac']):.0f}" for m in o)+", best s "+" / ".join(f"{s:.2f}" for s in ss)+", there "+" / ".join(f"{chi(m+s*CO['ac']):.0f}" for m,s in zip(o,ss)))
# ---- 6. baryons kept
print("\n6. Could galaxies keep more baryons? Mean over ALL lumps, no ranking")
H=BB.hmf(); LMb=BB.LB; p=BB.bmf(); rb=np.sum(p*10**LMb)*.02; M=BB.M
for lo,hi in ((11,13),(11.5,13),(12,13)):
    k=(BB.LM>=lo)&(BB.LM<hi); rh=np.sum((H*M)[k])*.02; print(f"  host lumps lg M {lo} to {hi}: matter {rh:.2e} Msun/Mpc3; fair share of baryons {rh/6.41:.2e}; baryons in ALL galaxies {rb:.2e} = {100*rb/(rh/6.41):.0f} per cent of it, so M/M_b is at least {rh/rb:.0f} on average even if every galaxy's baryons sit in these lumps")
print("  cosmic baryon density "+f"{BB.rho_m/6.41:.2e}: galaxies hold {100*rb/(BB.rho_m/6.41):.1f} per cent")
# ---- 7. contraction, reach of the share, Milky Way
print("\n7. A 6e10 Msun galaxy, lane's (a) and own budget, cold share only; contraction after Cautun et al. 2020 (form from memory, PROVISIONAL), Newton's pull only")
Mb=6e10; Rd=3.
def disc(r): x=r/Rd; return Mb*(1-(1+x)*np.exp(-x))
for b in ("a","own"):
    for r in (10.,20.,30.,100.,300.):
        m=float(cold(b,Mb,r,0.,1.,"cosmic")); hb=disc(r)/(m/FC*(1-FC)); m2=m*(.45+.38*(hb+1.16)**.53); v=lambda x:np.sqrt(G*x/r); s=""
        for q,a in A0.items(): l=float(law(disc(r),r,a)); s+=f" | {q}: law {v(l):.0f}, + lump {v(l+m):.0f}, contracted {v(l+m2):.0f}"
        print(f"  {b:4s}{r:5.0f} kpc: lump {m/Mb:.2f} M_b, contracted x {m2/m:.2f}, no law {v(disc(r)+m):.0f}"+s)
v20=dict(canonical=(200,256),alt=(207,262))
for q,(l,t) in v20.items(): print(f"  Milky Way at 20 kpc [{q}]: 217.9 +- 2.8 leaves {100*(217.9**2-l*l)/(t*t-l*l):.0f} per cent of the lump (2 sigma: up to {100*(223.5**2-l*l)/(t*t-l*l):.0f}); lane's sealed law speed {l}, with the lump {t}")
# ---- 8. missing shares by radius
print("\n8. Share of the lump that must be missing (cold share only, lane's (a) shape). Discs: a common share s with own G10a line; lenses: shells 0-100 and 100-300 kpc free, corrected masses, points to 400 kpc")
for q,a in A0.items():
    for b in ("a","own"):
        g=np.linspace(0,1,51); y=np.array([sparc(a,b,"cosmic",s=x) for x in g]); print(f"  discs [{q}] budget {b}: best s {g[y.argmin()]:.2f} ({y.min():.4f}), at most {g[np.where(y<=.066)[0]].max():.2f} -> missing inside 30 kpc at least {100*(1-g[np.where(y<=.066)[0]].max()):.0f} per cent")
for b in ("a","own"):
    p=[st(lambda M,r:cold(b,M,np.clip(r,lo,hi),.3,1.,"cosmic")-(cold(b,M,lo,.3,1.,"cosmic") if lo>1 else 0)) for lo,hi in ((.5,100.),(100.,300.),(300.,1e5))]
    for q in A0:
        for i in range(4):
            k=[j for j in IX if RD[j]<=400]; k=[j for j in range(n) if RD[j]<=400]; ci=np.linalg.inv(C[np.ix_([i*n+j for j in k],[i*n+j for j in k])]); X=np.array([p[0][i,k],p[1][i,k]+p[2][i,k]]).T; F=X.T@ci@X; s=np.linalg.solve(F,X.T@ci@(D-LAW[q])[i,k]); cv=np.linalg.inv(F); Mm=10**MED[i]
            c100,c300=(float(cold(b,Mm,x,.3,1.,"cosmic")) for x in (100.,300.)); w=np.array([c100/c300,1-c100/c300]); t=w@s; print(f"  lenses [{q}] budget {b} bin {i+1} (lg M_b {MED[i]:.2f}): present inside 100 kpc {s[0]:.2f}+-{cv[0,0]**.5:.2f}, inside 300 kpc {t:.2f}+-{(w@cv@w)**.5:.2f}")
