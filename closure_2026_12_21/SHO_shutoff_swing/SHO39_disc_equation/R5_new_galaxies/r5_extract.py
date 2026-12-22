"""R5 step 1: LITTLE THINGS curves (Oh et al. 2015) with their star and gas parts, read from the vector figures of the arXiv source (already on disk) and calibrated on the published table of the total curve.
No law of gravity is used. r5_extract.py FIGURE_DIR -> data/oh2015_components.tsv, data/things_curves.tsv (needs the corpus json as second argument)"""
import os,sys,json,re,fitz,numpy as np
H=os.path.dirname(os.path.abspath(__file__)); D=os.path.join(H,"data"); FIG,CORP=sys.argv[1],sys.argv[2]
def tsv(f):
    L=[l.rstrip("\n").split("\t") for l in open(os.path.join(D,f)) if l.strip() and l[0]!="#"]; return [dict(zip(L[0],[c.strip() for c in l])) for l in L[3:]] if set(L[2][0])=={"-"} else [dict(zip(L[0],[c.strip() for c in l])) for l in L[2:]]
key=lambda n:re.sub("[ _-]","",n).lower()
tot={}
for r in tsv("oh2015_rotdmbar.tsv"):
    if r["Type"]=="Data": tot.setdefault(key(r["Name"]),[]).append([float(r["R0.3"])*float(r["R"]),float(r["V0.3"])*float(r["V"]),float(r["V0.3"])*float(r["e_V"])])
dm={}
for r in tsv("oh2015_rotdm.tsv"):
    if r["Type"]=="Data": dm.setdefault(key(r["Name"]),[]).append([float(r["R0.3"])*float(r["R"]),float(r["V0.3"])*float(r["V"])])
def pts(d): return np.array([[q.x,q.y] for it in d["items"] for q in it[1:] if hasattr(q,"y") and not hasattr(q,"x0")])
def line(ds):
    p=np.concatenate([pts(d) for d in ds]); u,i=np.unique(np.round(p[:,0],2),return_inverse=True); return u,np.array([p[i.ravel()==k,1].mean() for k in range(len(u))])
def marks(ds,box,col=None,wmax=7):
    o=[]
    for d in ds:
        r=d["rect"]
        if d["type"]=="f" and r.x0>box[0] and r.x1<box[2] and r.y0>box[1] and r.y1<box[3] and r.width<wmax and d["fill"][0]<.95 and (col is None or abs(d["fill"][0]-col)<.05): o.append([(r.x0+r.x1)/2,(r.y0+r.y1)/2])
    return np.array(o).reshape(-1,2)
def calib(m,t):
    """linear maps x -> R and y -> V from the plotted totals; the table and the figure list the same points in the same order"""
    n=min(len(m),len(t)); best=None
    for off in range(0,abs(len(m)-len(t))+1):
        a=m[off:off+n] if len(m)>len(t) else m; b=t if len(m)>len(t) else t[off:off+n]
        px=np.polyfit(a[:,0],b[:,0],1); py=np.polyfit(a[:,1],b[:,1],1); s=np.std(np.polyval(py,a[:,1])-b[:,1]); sx=np.std(np.polyval(px,a[:,0])-b[:,0])
        if best is None or s<best[2]: best=(px,py,s,sx)
    return best
if __name__=="__main__":
    out=open(os.path.join(D,"oh2015_components.tsv"),"w"); out.write("name\tR_kpc\tV\teV\tVgas_signed\tVstar\tSigma_star_shape\tsigma_drift\n")
    for g in tsv("oh2015_galaxies.tsv"):
        k=key(g["Name"]); f=[x for x in os.listdir(FIG) if x.startswith("rMD_DH") and key(x[18:-4])==k]
        if not f: print(k,"no figure"); continue
        ds=fitz.open(os.path.join(FIG,f[0]))[0].get_drawings(); t=np.array(tot[k]); t=t[np.argsort(t[:,0])]; box=(80,436,274,566); m=marks(ds,box,.588); m=m[~((m[:,1]<449)&(m[:,0]<101))]; m=m[np.argsort(m[:,0],kind="stable")]
        px,py,s,sx=calib(m,t); inb=lambda d:d["type"]=="s" and d["rect"].x0>80 and d["rect"].x1<274 and d["rect"].y0>436 and d["rect"].y1<572.5 and len(d["items"])>1
        gl=[d for d in ds if inb(d) and abs(d["width"]-1.3333)<.01]; sl=[d for d in ds if inb(d) and (d["dashes"] or "").count(".")==4 and abs(d["width"]-.8333)<.01]
        x=lambda R:(R-px[1])/px[0]; gx,gy=line(gl) if gl else (None,None); Vg=np.polyval(py,np.interp(x(t[:,0]),gx,gy)); Vs=np.zeros(len(t))
        if sl: sx_,sy=line(sl); Vs=np.polyval(py,np.interp(x(t[:,0]),sx_,sy))
        c=marks(ds,(322,172,414.5,262)); S=np.full(len(t),np.nan)
        if len(c)>5: c=c[np.argsort(c[:,0])]; q=np.polyfit([x(t[0,0]),x(t[-1,0])],[0,1],1); i0=np.interp(t[:,0],np.interp(np.linspace(0,1,2),[0,1],[t[0,0],t[-1,0]]),[c[0,0],c[-1,0]]); S=-np.interp(i0,c[:,0],c[:,1])
        d=np.array(dm.get(k,[[0,np.nan],[99,np.nan]])); d=d[np.argsort(d[:,0])]; vb=np.interp(t[:,0],d[:,0],d[:,1])**2+Vg*abs(Vg)+Vs**2; j=t[:,1]>5
        a=[x_ for x_ in os.listdir(FIG) if x_.startswith("rrotcur") and key(x_[15:-4])==k]; ad=fitz.open(os.path.join(FIG,a[0]))[0].get_drawings(); bx=(78,391,172,474); mm=marks(ad,bx); cols=[d_["fill"][0] for d_ in ad if d_["type"]=="f" and d_["rect"].x0>bx[0] and d_["rect"].x1<bx[2] and d_["rect"].y0>bx[1] and d_["rect"].y1<bx[3] and d_["rect"].width<7 and d_["fill"][0]<.95]; cols=np.round(cols,2); uc=sorted(set(cols)); sd=np.full(len(t),np.nan); s2=np.nan
        blk=mm[cols==uc[0]]; gry=mm[cols==uc[-1]]; blk=blk[np.argsort(blk[:,0],kind="stable")]
        if len(uc)>1 and len(blk)>4: p2x,p2y,s2,_=calib(blk,t); o=np.argsort(gry[:,0]); sd=np.interp(t[:,0],np.polyval(p2x,gry[o,0]),np.polyval(p2y,gry[o,1]))
        print(f"{k:9s} points table {len(t)} figure {len(m)} | total curve residual {s:.2f} km/s {sx:.3f} kpc | V2 = DM2+gas2+star2: rms {np.sqrt(np.mean((np.sqrt(np.maximum(vb[j],0))-t[j,1])**2)):.2f} km/s | Vgas max {Vg.max():.1f} Vstar max {Vs.max():.1f} star line {len(sl)} | shades {uc} drift res {s2:.2f}, max {np.nanmax(sd) if np.isfinite(sd).any() else np.nan:.1f}")
        for i in range(len(t)): out.write("\t".join([k]+[f"{v:.4f}" for v in (*t[i],Vg[i],Vs[i],S[i],sd[i])])+"\n")
    C=json.load(open(CORP))["galaxies"]; C=C if isinstance(C,list) else list(C.values()); o=open(os.path.join(D,"things_curves.tsv"),"w"); o.write("# de Blok et al. 2008 curves of galaxies not in SPARC, as tabulated in the corpus Zenodo 10.5281/zenodo.19563417 (CC BY 4.0)\nname\tD_Mpc\tinc\tR_kpc\tV\teV\n")
    for g in C:
        if g["survey"]=="THINGS" and g.get("data") and g["galaxy"] in ("NGC925","NGC4736","NGC3627","NGC3031","NGC3621","NGC4826"):
            i=[g[q] for q in g if q.startswith("incl")]; print(g["galaxy"],g["distance_Mpc"],i,len(g["data"]),g["data"][:2])
            for r in g["data"]: o.write("\t".join(str(v) for v in (g["galaxy"],g["distance_Mpc"],i[0] if i else "nan",r["Rad"],r["Vrot"],r["e_Vrot"]))+"\n")
