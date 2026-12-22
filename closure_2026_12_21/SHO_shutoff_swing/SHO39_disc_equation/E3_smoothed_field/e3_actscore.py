"""scores with the smooth gas. python e3_actscore.py look | act A|B | settle A|B|rings   A: every curve keeps SPARC's own V_gas in its round part and only ln(g/g_round) comes from the smooth disc; B: the smooth disc's own in-plane pull in both theories.
Points kept are the ones the shared mask keeps with the old tables. s39_try.T is replaced by the smooth T, so 'action' and 'leftover T' in the rows mean the smooth one"""
import e3_core as E, e3_gas as Q, sys, os, io, contextlib, numpy as np, s39_try as Y; F=Y.F; C=F.C; A=F.names("A"); mask={n:C.used(F.NM[n]) for n in A}; Z={n:dict(np.load(os.path.join(Q.OUT,f"e3act_{n}.npz"))) for n in A if os.path.exists(os.path.join(Q.OUT,f"e3act_{n}.npz"))}; T0=Y.T
bad={}
def fill(t,x): b=~np.isfinite(t).all((0,1)); bad[x["n"]]=int((b&mask[x["n"]]).sum()); t=t.copy(); t[:,:,b]=x["T"][:,:,b]; return t
def Ts(x): return fill(Z[x["n"]]["T"],x)
def base(v):
    old=C.used; C.used=lambda x,cut=None:mask[x["n"]]&cut(x) if cut else mask[x["n"]]
    if v=="B":
        for n in A: F.NM[n]["g"]=np.where(np.isfinite(Z[n]["g2"]),Z[n]["g2"],F.NM[n]["g"])
def without3(r): e=sorted(r["each"].values(),key=abs,reverse=True); return sum(e)-sum(e[:3])
def show(r):
    for z in r: e=sorted(r[z]["each"].items(),key=lambda t:-abs(t[1])); print(f"   {z}: without the three largest contributions either way {without3(r[z]):+.1f}; largest "+", ".join(f"{n} {v:+.1f}" for n,v in e[:5]))
if __name__=="__main__":
    W,v=sys.argv[1],(sys.argv[2:] or ["A"])[0]
    if W=="look":
        q=np.array([.5,1,1.5,2,3,4,5]); D={k:[] for k in ("stored T","rings here","smooth","rings fitted to the smooth disc")}; d=[]; gr=[]
        for n in A:
            x=F.NM[n]; z=Z[n]; k=mask[n]; R=x["R"][k]/x["Rd"]; g=np.maximum(x["g"],0)[k][-1]/(x["g"]+x["d"]+x["b"])[k][-1]; gr.append(g); t=[x["T"][2,2][k],z["own"][k],z["T"][2,2][k],z["mock"][k]]
            for a,b in zip(D,t): D[a].append(np.interp(q,R,b/2,left=np.nan,right=np.nan))
            d.append([np.nanmax(abs(t[1]-t[0]))/2,np.sqrt(np.nanmean((t[2]-t[0])**2))/2,np.sqrt(np.nanmean((t[3]-t[2])**2))/2,np.nanmean(t[2]-t[0])/2])
        d=np.array(d); gr=np.array(gr); print("T/2 at R/Rd".ljust(34)," ".join(f"{a:6.1f}" for a in q))
        for lab,s in (("all",gr>-1),("gas share of the pull at the end > 0.6",gr>.6)): print(lab,s.sum()); [print("  "+a.ljust(32)," ".join(f"{u:+.3f}" for u in np.nanmedian(np.array(D[a])[s],0))) for a in D]
        print("in ln V: largest difference of my ring solution from the stored T: median, worst",np.median(d[:,0]).round(5),d[:,0].max().round(5),"| rms smooth against stored: median, worst",np.median(d[:,1]).round(4),d[:,1].max().round(4),"| rms rings-on-a-smooth-disc against truth",np.median(d[:,2]).round(4),d[:,2].max().round(4)); print("largest residual of the solver",max(z["res"] for z in Z.values()).round(8))
        i=np.argsort(-d[:,1])[:10]; [print(f"  {A[j]:10s} rms {d[j,1]:.3f} mean {d[j,3]:+.3f} | stored",np.round(D['stored T'][j],3),"smooth",np.round(D['smooth'][j],3),"ring test",np.round(D['rings fitted to the smooth disc'][j],3)) for j in list(i)+[A.index("UGC00731")]]
    if W=="act":
        base(v); Y.T=Ts; r=Y.score(f"action, smooth gas, base {v}",Ts,"E3 smooth gas",constants="none",log="E3"); show(r)
        if v=="A": r=Y.score("action, smooth gas, base A, no gradient",Ts,"E3 smooth gas",constants="gam 0",log="E3",gam=0.); show(r)
        print("radii without a solution, filled with the old T",{k:b for k,b in bad.items() if b})
    if W=="settle":
        os.chdir(E.LANE); import s39_settle as L
        if v!="rings":
            base(v); Y.T=Ts
            for n in A: q=L.E.z(F.NM[n]); q.update({k:np.where(np.isfinite(Z[n][k]),Z[n][k],q[k]) for k in ("gN","act","msph")}); q["Mb"]=Z[n]["Mb"]; q["M"]=q["Mb"][:,:,None]
        r=Y.score(f"settling s sq .02, gas {v}",L.settle("s","sq",.02),"E3 smooth gas",constants="tau=0.02 (lead's)",log="E3"); show(r)
