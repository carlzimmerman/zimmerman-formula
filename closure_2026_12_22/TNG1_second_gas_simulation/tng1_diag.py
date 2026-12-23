"""TNG1, how the fault of the first reading was found (amendment A1). After the fact, no vote. python3 -W ignore -B tng1_diag.py -> tng1_diag.out. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.argv=["x"]; sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__))); from tng1_core import *
# 1. does M200 = 200 rho_c 4/3 pi R^3 in my units? 2. sigma/V200 of all satellites in heavy hosts against the known DM value 0.66 (Evrard et al. 2008), by satellite mass
for nm in ("TNG300-1_84","TNG300-1_99"):
    L,h,om,a=SIMS[nm]; d=np.load(f"{EXT}/tng1/{nm}.npy"); d=d[d["Subhalo_Flag"]]; g=lambda n:d[n].astype(float); M2=g("Group_M_Crit200")*1e10/h; R2=g("Group_R_Crit200")*a/h; rc=Z.rhoc(h,om,a); k=M2>1e12; print(nm,"M200/(200 rho_c V):",np.median(M2[k]/(200*rc*4/3*math.pi*R2[k]**3)).round(4))
    i_=d["Subhalo_id"]; cen=i_==d["Group_FirstSub"]; s=np.argsort(i_); w=np.clip(np.searchsorted(i_[s],d["Group_FirstSub"]),0,len(s)-1); hh=np.where(i_[s[w]]==d["Group_FirstSub"],s[w],-1); ok=~cen&(hh>=0)&(M2>1e12); i=np.flatnonzero(ok); j=hh[i]; X=np.stack([g("Subhalo_Pos_"+c) for c in "xyz"],1); W=np.stack([g("Subhalo_Vel_"+c) for c in "xyz"],1); D=X[i]-X[j]; D-=L*np.round(D/L); D*=a/h; r=np.sqrt((D**2).sum(1)); x=r/R2[i]; H=100*h*math.sqrt(om/a**3+1-om)/1e3; v=W[i]-W[j]+H*D; V2=G*M2[i]/R2[i]; u=(v**2).sum(1)/3/V2; vr=(v*D).sum(1)/r; ms=np.log10(g("Subhalo_MassInRadType_stars")[i]*1e10/h); mc=np.log10(g("Subhalo_MassInRadType_stars")[j]*1e10/h)
    # speed against the mean of the halo's other satellites instead of the centre
    o=(x<1)&(x>.05); idx=j[o]; N=np.bincount(idx,minlength=len(d)); mv=np.stack([np.bincount(idx,W[i][o][:,c],len(d)) for c in range(3)],1)/np.maximum(N,1)[:,None]
    for a1,b1 in ((12.5,13),(13,13.5),(13.5,14),(14,15.3)):
        lh=np.log10(M2[i]); q=(lh>=a1)&(lh<b1); print(f"  hosts {a1}-{b1}:"," | ".join(f"stars {m0}-{m1} n {int((q&o&(ms>=m0)&(ms<m1)).sum())} sigma/V200 {np.sqrt(u[q&o&(ms>=m0)&(ms<m1)].mean()):.3f}" for m0,m1 in ((9.2,9.6),(9.6,10),(10,10.4),(10.4,12))), "| mean radial / V200", (vr[q&o]/np.sqrt(V2[q&o])).mean().round(3))
    q=(np.log10(M2[i])>14)&o&(N[j]>=20); sd=W[i]-mv[j]; print("   centre's own motion against its satellites' mean, hosts above 14 with 20 and more, 1D over V200:", np.sqrt((((W[j]-mv[j])[q]**2).sum(1)/3/V2[q]).mean()).round(3))
print()
import sys; sys.argv=["x"]; sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__))); from tng1_core import *
U=Z.um(); Sb=Z.simba()[0]; T={"UM with halo":(U,~U["orp"]),"UM lost":(U,U["orp"]),"Simba":(Sb,None),"TNG300 z.2":(gas("TNG300-1_84")[0],None),"TNG300 z0":(gas("TNG300-1_99")[0],None),"TNG100":(gas("TNG100-1_84")[0],None),"EAGLE":(gas("RefL0100N1504_26")[0],None)}
print("speed over the halo's own speed, one direction, satellites 0.35 to 1 r200c; (number)")
for a,b in ((12.4,12.8),(12.8,13.2),(13.2,13.7),(13.7,15.2)):
    print(f"hosts {a}-{b}")
    for n,(S,w) in T.items():
        k=(S["x"]>.35)&(S["x"]<1)&(S["lM"]>=a)&(S["lM"]<b)&(True if w is None else w); print(f"   {n:14s}"+"  ".join(f"ls {p}-{q}: {np.sqrt(S['vv'][z].mean()):.3f} ({z.sum()})" if (z:=k&(S['ls']>=p)&(S['ls']<q)).sum()>9 else f"ls {p}-{q}:   -  " for p,q in ((9.95,10.2),(10.2,10.6),(10.6,11),(11,12))))
print("\nmedian and tail: class P outer bin, |v|/V200 percentiles 10 25 50 75 90 99")
for n,(S,w) in T.items(): k=kind(S,"P")&(S["x"]>.6)&(True if w is None else w); print(f"   {n:14s}",np.round(np.sqrt(3*np.percentile(S["vv"][k],[10,25,50,75,90,99])),2), "median lM",np.median(S["lM"][k]).round(2))
print()
# Simba holds the central galaxy's velocity AND the whole halo's: how much does the choice change the satellites' speeds?
import sys, h5py; sys.argv=["x"]; sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__))); from tng1_core import *
import inspect; F=h5py.File(EXT+"/simba_m100n1024_s50_caesar/m100n1024_140.hdf5","r"); g=F["galaxy_data"]; h=F["halo_data"]; print([k for k in g.keys() if 'vel' in k or 'pos' in k], [k for k in h.keys() if 'vel' in k or 'pos' in k], [k for k in h["dicts"].keys() if 'vel' in k][:20])
print({k:str(v)[:80] for k,v in g["vel"].attrs.items()}, {k:str(v)[:80] for k,v in h["vel"].attrs.items()})
src=inspect.getsource(Z.simba); vh=src.replace('def simba','def simbaH').replace('v = vel[i] - vel[h] + H * D','v = vel[i] - HV[p[h]] + H * D'); assert vh!=src; ns=dict(vars(Z)); ns['HV']=h["vel"][:]; exec(vh,ns); S0=Z.simba()[0]; S1=ns['simbaH']()[0]
vo=src.replace('def simba','def simbaC').replace('v = vel[i] - vel[h] + H * D','v = (HV[p[h]] - vel[h]) * 1.'); ns2=dict(vars(Z)); ns2['HV']=h["vel"][:]; exec(vo,ns2); S2=ns2['simbaC']()[0]
for c in "PAF": k=kind(S0,c); b=np.digitize(S0["x"][k],XB)-1; m=lambda S:np.sqrt(np.bincount(b,S["vv"][k],4)/np.bincount(b,minlength=4)); print("class",c,"speed/V200 against the central galaxy",f2(m(S0)),"| against the whole halo",f2(m(S1)),"| ratio",f2(m(S1)/m(S0)),"| galaxy against its halo",f2(m(S2)))
for a,b in ((12.4,12.8),(12.8,13.2),(13.2,13.7),(13.7,15.2)):
    k=lambda p,q:(S0["x"]>.35)&(S0["x"]<1)&(S0["lM"]>=a)&(S0["lM"]<b)&(S0["ls"]>=p)&(S0["ls"]<q); print(a,b," ".join(f"{p}-{q}: {np.sqrt(S0['vv'][k(p,q)].mean()):.3f} -> {np.sqrt(S1['vv'][k(p,q)].mean()):.3f}" for p,q in ((9.95,10.2),(10.2,10.6),(10.6,11))))
print()
