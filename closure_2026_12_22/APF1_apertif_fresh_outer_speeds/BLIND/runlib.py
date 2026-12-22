from sample import *
HAL=("counted","tuned")
def key(k,foot=None): return ("law",A0[foot]) if k=="law" else (k,)
def run(s,nm=300,seed=1,berkson=False,halos=HAL,quiet=False,kinds=None,label="",sc=None,keep=False):
    """kinds: dict name->forecast tuple. returns measured, expected, words"""
    K={"law_canonical":("law",A0["canonical"]),"law_alt":("law",A0["alt"])}
    for h in halos: K[h if isinstance(h,str) else "_".join(str(q) for q in h)]=(h,) if isinstance(h,str) else h
    real={k:grade(v,s) for k,v in K.items()}; rng=np.random.default_rng(seed)
    mock={}
    for t in K:
        st=real[t]["s"] if sc is None else sc
        rr={g:[] for g in K}
        for i in range(nm):
            o=fake(K[t],s,st,rng,berkson)
            for g in K:
                if g==t or g.startswith("law") or t.startswith("law"):
                    f=grade(K[g],o); rr[g].append((f["A"],f["B"],f["s"],f["L0"]))
        mock[t]={g:np.array(v) for g,v in rr.items() if v}
    res=dict(n=len(s.r),label=label,forecasts={},gaps={},lane={})
    for k in K:
        m=mock[k][k]; ma,sa,mb,sb=m[:,0].mean(),m[:,0].std(ddof=1),m[:,1].mean(),m[:,1].std(ddof=1)
        za,zb=(real[k]["A"]-ma)/sa,(real[k]["B"]-mb)/sb
        w="HOLDS" if max(abs(za),abs(zb))<=2 else ("BREAKS" if max(abs(za),abs(zb))>3 else "STRAINED")
        res["forecasts"][k]=dict(A=real[k]["A"],B=real[k]["B"],eA_listed=real[k]["eA"],eB_listed=real[k]["eB"],own_scatter=real[k]["s"],own_scatter_asitstands=real[k]["s0"],L0=real[k]["L0"],L1=real[k]["L1"],A_expected=ma,A_sd=sa,B_expected=mb,B_sd=sb,zA=za,zB=zb,word=w)
    for l in ("canonical","alt"):
        lk="law_"+l
        for h in K:
            if h.startswith("law"): continue
            gp=real[h]["L0"]-real[lk]["L0"]; gh=mock[h][h][:,3]-mock[h][lk][:,3]; gl=mock[lk][h][:,3]-mock[lk][lk][:,3]
            hi,lo=np.percentile(gh,97.5),np.percentile(gl,2.5)
            w="LAW NEARER" if gp>6 and gp>hi else ("HALO NEARER" if gp<-6 and gp<lo else "CANNOT TELL")
            res["gaps"][l+":"+h]=dict(gap=gp,halo_true_mean=gh.mean(),halo_true_975=hi,law_true_mean=gl.mean(),law_true_025=lo,word=w,p_halo_ge=float((gh>=gp).mean()),p_law_le=float((gl<=gp).mean()))
        lw=res["forecasts"][lk]["word"]; gw=res["gaps"].get(l+":counted",{}).get("word")
        res["lane"][l]="FORECAST BREAKS" if lw=="BREAKS" or gw=="HALO NEARER" else ("FORECAST REPEATS" if lw=="HOLDS" and gw=="LAW NEARER" else "NOT DECIDED")
    if keep: res["_mock"]=mock
    if not quiet: show(res)
    return res
def show(res):
    print("== %s  n=%d  lane: %s / %s"%(res["label"],res["n"],res["lane"]["canonical"],res["lane"]["alt"]))
    for k,f in res["forecasts"].items(): print("   %-14s A %+.3f (exp %+.3f+-%.3f; %+.1f)  B %+.3f (exp %+.3f+-%.3f; %+.1f) s %.3f  %s"%(k,f["A"],f["A_expected"],f["A_sd"],f["zA"],f["B"],f["B_expected"],f["B_sd"],f["zB"],f["own_scatter"],f["word"]))
    for k,g in res["gaps"].items(): print("   gap %-18s %+.1f  (halo true %+.1f, 97.5%% %+.1f; law true %+.1f, 2.5%% %+.1f)  %s"%(k,g["gap"],g["halo_true_mean"],g["halo_true_975"],g["law_true_mean"],g["law_true_025"],g["word"]))
    import sys; sys.stdout.flush()
