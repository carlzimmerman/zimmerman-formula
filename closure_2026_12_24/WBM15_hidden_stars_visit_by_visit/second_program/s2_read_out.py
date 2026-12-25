"""Second program, step 5: the reading, once. python3 -B s2_read_out.py   Gate G4, parts A, B, C, D.
 python3 -B s2_read_out.py KIND k   the same on made-up sky k of KIND in place of the real pairs (known answer), nothing real is shown"""
from s2_lib import *
import json, glob
from scipy.optimize import linear_sum_assignment, minimize
from scipy.stats import poisson
J={}; A=load(True); X=design(A); G=A["S_phot_g_mean_mag"]; S=dict(np.load(os.path.join(OUT,"stars.npz"))); I,Jj=A["i"],A["j"]; pr=A["pair"]; NP=len(pr); say=lambda *a:print(*a,flush=True)
two=lambda v:np.stack([v[I],v[Jj]],1)
Z={k[7:]:v[pr] for k,v in np.load(os.path.join(ROOT,"_external_data/wbm_shared/pairs.npz")).items() if k.startswith("U_main|")}; M=Z["M1_msun"]+Z["M2_msun"]; sp=Z["v_perp_kms"]/(29.7847*np.sqrt(M/(Z["sep_kAU"]*1e3))); g2=np.sort(two(G),1); PR=np.stack([g2[:,0],g2[:,1],5*np.log10(Z["d_pc"]),3*np.log10(Z["sep_kAU"]),4*np.log10(M)],1)
D2,F2,DC2=two(S["D"]),two(S["firm"]),two(S["Dc"]); D=D2.max(1); bend=D>LINE; fbend=((D2>LINE)&(F2>FIRM)).any(1)
SK={}
for kind in ("none","C","slow30","LO","HI"):
    f=[dict(np.load(x)) for x in sorted(glob.glob(os.path.join(OUT,"sky_%s_*.npz"%kind)))]; K={k:np.concatenate([x[k] for x in f]) for k in f[0]}; K["d"]=K["D"].max(2); K["fb"]=((K["D"]>LINE)&(np.nan_to_num(K["firm"])>FIRM)).any(2); K["sp"]=K["s"][:,0]; SK[kind]=K
FAKE=len(sys.argv)>1
if FAKE: K=SK[sys.argv[1]]; q=int(sys.argv[2]); D2,F2,DC2,sp=K["D"][q],K["firm"][q],K["Dc"][q],K["sp"][q]; D=D2.max(1); bend=D>LINE; fbend=((D2>LINE)&(np.nan_to_num(F2)>FIRM)).any(1)
BINS=np.array([13.8,20,30,50,100,200,1e9]); H=lambda d:np.array([np.histogram(x,BINS)[0] for x in np.atleast_2d(d)]).mean(0)
turn=S["T"][:,:]; TP=np.maximum(turn[:,I],turn[:,Jj]); ch_turn=H(TP); ch=H(SK["none"]["d"]); obs=H(D)
if not FAKE:
    say("== G4: change of motion, DR3 minus DR4")
    W=dict(np.load(os.path.join(ROOT,"real_research/data/widebinaries/dr4_extract_bulk/pma1/pma1_stars.npz"))); sys.path.insert(0,os.path.join(ROOT,"closure_2026_12_23/WBJ2_why_the_halves_disagree")); import wbj2 as B
    o=np.argsort(W["source_id"]); q=np.minimum(np.searchsorted(W["source_id"][o],A["ids"]),len(o)-1); q=o[q]; hit=W["source_id"][q]==A["ids"]; a3,d3=B.unframe(G,A["S_ra"],A["S_dec"],W["pm3a"][q],W["pm3d"][q]); dm=np.stack([a3-A["S_pmra"],d3-A["S_pmdec"]],1); c3=W["cov3"][:,q]; e3=np.sqrt(np.maximum(np.stack([c3[0]**2-A["S_pmra_error"]**2,c3[1]**2-A["S_pmdec_error"]**2],1),1e-6))
    iv=S["use"]/(A["e"]**2+S["s"][:,None]**2); path=lambda p:A["t"]**2/2*(p[:,5:6]*A["s"]+p[:,6:7]*A["c"])
    def line(w,v,q): Y=X[q][...,:5]*v[q][...,None]; K=np.matmul(np.swapaxes(Y,1,2),X[q][...,:5])+1e-9*np.eye(5); return np.linalg.solve(K,np.einsum("nvi,nv->ni",Y,w[q])[...,None])[...,0][:,2:4]
    star_firm=(S["D"]>LINE)&(np.nan_to_num(S["firm"])>FIRM); end=2014.5624+34/12-2017.5
    def g4(lab,m):
        q=np.flatnonzero(m&hit&np.isfinite(dm).all(1)); w=path(S["p7"]); f=line(w,iv*(A["t"]<end),q)-line(w,iv,q); y=dm[q]; e=e3[q]; ok=np.abs(y)<1e3
        wt=1/(e**2+(.3*f)**2); sl=(wt*f*y).sum()/(wt*f*f).sum(); g=np.random.default_rng(3); bs=[]
        for _ in range(500): r=g.integers(0,len(q),len(q)); bs.append((wt[r]*f[r]*y[r]).sum()/(wt[r]*f[r]**2).sum())
        big=np.abs(f)>3*e; say("  %-28s stars %d  slope %.3f +- %.3f   middle of ratios where foretold > 3 errors %.3f (%d)"%(lab,len(q),sl,np.std(bs),np.median((y/f)[big]) if big.any() else np.nan,big.sum())); return [len(q),float(sl),float(np.std(bs))]
    J["G4"]={"firm":g4("firm bends",star_firm),"firm_not_huge":g4("firm, D below 100",star_firm&(S["D"]<100)),"bends_not_firm":g4("bends, not firm",(S["D"]>LINE)&~star_firm)}; J["G4"]["passes"]=bool(abs(J["G4"]["firm"][1]-1)<=.25)
say("== A: how many bend"); say(" ladder D from",BINS[:-1]); say("  real",obs,"\n  chance, turned noise with bend power matched",np.round(ch,1),"\n  chance, plain sign turns",np.round(ch_turn,1))
def ladder(K,L,c,bent=None):
    w=np.where(K["d"]>L,1-c,1.); w=w*NP/w.sum(1,keepdims=True); return np.array([np.histogram(d,BINS,weights=x)[0] for d,x in zip(K["d"],w)]).mean(0),w
def fitcut(K,obs,free=True):
    best=None
    for L in (30,50,100,200,1e9):
        for c in (np.linspace(0,1,41) if L<1e8 else [0]):
            m=ladder1(K,L,c); s=m-ch
            for a in (np.linspace(.1,2.5,97) if free else [1.]):
                mu=np.maximum(ch+a*s,.05); ll=(obs*np.log(mu)-mu).sum()
                if best is None or ll>best[0]: best=(ll,L,float(c),float(a))
    return best
def ladder1(K,L,c):
    h=K.setdefault("_h",{}).setdefault("base",(np.array([np.histogram(d,BINS)[0] for d in K["d"]]).mean(0))); cut=BINS[:-1]>=min(L,1e8) if L<1e8 else np.zeros(6,bool); w=np.where(cut,1-c,1.); return h*w*NP/(NP-(h*cut).sum()*c)
FT={}
for kind in ("C","slow30","LO","HI"):
    K=SK[kind]; ft=fitcut(K,obs); FT[kind]=ft; m=ladder1(K,ft[1],ft[2]); F=(obs[:2].sum()-ch[:2].sum())/(m[:2].sum()-ch[:2].sum()); den=m[:2].sum()-ch[:2].sum(); eF=np.sqrt(obs[:2].sum()+(ch[:2].sum()/3)**2)/den; eF=np.hypot(eF,.15*F) ; eF1=np.hypot(np.sqrt(obs[:2].sum()+(ch[:2].sum()/3)**2)/den,.15); F2_=(obs[:2].sum()-ch_turn[:2].sum())/den
    word="FEWER" if F+3*eF1<1 else "MORE" if F-3*eF1>1 else "AS MANY" if abs(F-1)<2*eF1 else "CANNOT TELL"; J["A "+kind]=dict(F=round(float(F),3),err=round(float(eF1),3),word=word,F_plain_turns=round(float(F2_),3),cut_L=ft[1],cut_c=ft[2],amplitude=ft[3],made_up=np.round(m,1).tolist(),made_up_before_cut=np.round(ladder1(K,1e9,0),1).tolist(),hide=float(K["has"].any(2).mean())); say(" ",kind,J["A "+kind])
J["A counts"]=dict(real=obs.tolist(),chance=ch.tolist(),chance_turns=ch_turn.tolist(),bends=int(bend.sum()),firm=int(fbend.sum())); say("  pairs that bend",bend.sum(),"firm",fbend.sum(),"; above 1.5 x line",int((D>20.7).sum()))
def twins(P,f,k,nt=4):
    """one joint assignment: every fast pair gets nt slow ones, none twice (own version; WBM6 goes round by round)"""
    C=np.sqrt(((P[f][:,None]-P[k][None])**2).sum(2)).astype(np.float32); near=np.unique(np.argpartition(C,80,1)[:,:80]); a,b=linear_sum_assignment(np.repeat(C[:,near],nt,0)); return k[near[b]].reshape(len(f),nt)
g=np.random.default_rng(8)
def eps(b,f,T):
    x=b[f].astype(float); y=b[T].mean(1); r=g.integers(0,len(f),(4000,len(f))); e=(x-y)[r].mean(1).std(); return float(x.mean()),float(y.mean()),float((x-y).mean()),float(e)
def made(kind,L,c,bend_of,fast=1.2,slow=.8,m=None,m1=None):
    """in the cut made-up skies: shares of fast and slow pairs that bend, fast pairs per bending fast pair"""
    K=SK[kind]; w=np.where(K["d"]>L,1-c,1.); w=w*NP/w.sum(1,keepdims=True); 
    if m is not None: w=w*m
    b=bend_of(K); f=K["sp"]>fast; s=K["sp"]<slow; pf,ps=(w*f*b).sum()/(w*f).sum(),(w*s*b).sum()/(w*s).sum(); N0=SK["none"]["sp"]>fast; n0=(N0 if m1 is None else N0*m1).sum(1).mean(); nf=(w*f).sum(1).mean(); hid=K["has"].any(2); nfb=(w*f*b).sum(1).mean(); return dict(fast_bend=float(pf),slow_bend=float(ps),fast=float(nf),newton=float(n0),by_hidden=float(nf-n0),per=float((nf-n0)/max(nfb-ps*nf,1e-9)),bend_that_are_fast=float((w*f*b*hid).sum()/(w*b*hid).sum()))
say("== B: do the fast pairs bend"); f0=np.flatnonzero(sp>1.2); T0=twins(PR,f0,np.flatnonzero(sp<.8)); say("  fast pairs",len(f0))
RU=two(A["S_ruwe"]).max(1); nb=np.load(os.path.join(OUT,"neigh5.npy")); mult=(A["multi"]&A["ok"]).sum(1); clean5=~(two((nb>0)).any(1)); 
# two-peaked visits left out: finder again for stars that have some
q=np.flatnonzero(mult>0); Aq={k:(v if k in("pair","i","j") else v[q]) for k,v in A.items()}; Aq["ok"]=Aq["ok"]&~Aq["multi"]; good=Aq["ok"].sum(1)>20; Dm=S["D"].copy(); Dm[q[good]]=(go(Aq,X[q],np.where(Aq["ok"],Aq["w"],0))["D"]/S["k"][bins(G)[q]])[good]; bm=bend if FAKE else two(Dm).max(1)>LINE; say("  stars with two-peaked visits",len(q),"pairs without a near neighbour",clean5.sum())
bo={"bends":lambda K:K["d"]>LINE,"firm":lambda K:K["fb"]}
def rowE(lab,b,bof,m=None,fast=1.2,slow=.8,T=None,mm=None):
    k=np.ones(NP,bool) if m is None else m; f=np.flatnonzero((sp>fast)&k); t=T if T is not None else twins(PR,f,np.flatnonzero((sp<slow)&k)); x,y,E,e=eps(b,f,t); mk={kd:made(kd,FT[kd][1],FT[kd][2],bof,fast,slow,k if mm is None else mm(SK[kd])&k,k) for kd in FT}; c=mk["C"]; pE=c["fast_bend"]-c["slow_bend"]; nN=c["newton"]; ex=len(f)-nN; Hk={kd:(x-y)*len(f)*mk[kd]["per"]/ex for kd in mk}
    # error of H: counting, fitted cut (skies with L, c within 1 of the best log likelihood), spread of the four mixes
    cu=[made("C",L,cc,bof,fast,slow,k if mm is None else mm(SK["C"])&k,k)["per"] for L,cc in NEARC]; eH=np.sqrt((e*len(f)*c["per"]/ex)**2+(Hk["C"]*np.sqrt(len(f))/ex)**2+(np.std(cu)*E*len(f)/ex)**2+np.std(list(Hk.values()))**2); h=Hk["C"]
    word="SEEN" if E>4*e else "NOT SEEN" if (E<2*e and E+3*e<pE) else "CANNOT TELL"; wh="MOST" if h-2*eH>.5 else "A PART" if (h+2*eH<.5 and word=="SEEN") else "HOW MUCH CANNOT BE TOLD"; r=dict(fast=len(f),bend=round(x,4),twins=round(y,4),E=round(E,4),err=round(e,4),errors=round(E/max(e,1e-9),2),mix_foretells=round(pE,3),word=word,H=round(h,3),H_err=round(float(eH),3),H_by_mix={a:round(v,3) for a,v in Hk.items()},H_word=wh,n_bending=int(b[f].sum())); say("  %-26s"%lab,r); return r
mlad=[]
for L in (30,50,100,200,1e9):
    for c in (np.linspace(0,1,41) if L<1e8 else [0]):
        s=ladder1(SK["C"],L,c)-ch; mlad.append((max((obs*np.log(np.maximum(ch+a*s,.05))-np.maximum(ch+a*s,.05)).sum() for a in np.linspace(.1,2.5,97)),L,c))
top=max(x[0] for x in mlad); NEARC=[(L,c) for l,L,c in mlad if l>top-1][::3]; say("  cuts within 1 of the best fit",len(NEARC),"L",sorted({x[0] for x in NEARC}))
R={}; R["bends"]=rowE("bends",bend,bo["bends"],T=T0); R["firm"]=rowE("firm bends",fbend,bo["firm"],T=T0)
if R["bends"]["word"]=="SEEN" and R["firm"]["word"]!="SEEN": J["B word"]="CANNOT TELL"
else: J["B word"]=R["bends"]["word"]
say("  WORD",J["B word"]); L20=lambda x:(lambda K:K["d"]>x)
R["line at 20"]=rowE("line at 20",D>20,L20(20),T=T0); R["line at 20.7 (G3)"]=rowE("1.5 x line (G3)",D>20.7,L20(20.7),T=T0); cb_=lambda K:(K["d"]>LINE)|(K["Dc"].max(2)>18.47); R["change of bend too"]=rowE("change of bend too",bend|(DC2.max(1)>18.47),cb_,T=T0); R["fast from 1.4"]=rowE("fast from 1.4",bend,bo["bends"],fast=1.4)
R["both RUWE < 1.1"]=rowE("both RUWE < 1.1",bend,bo["bends"],m=RU<1.1,mm=lambda K:K["ruwe"].max(2)<1.1); R["both G < 15"]=rowE("both G < 15",bend,bo["bends"],m=two(G).max(1)<15); R["no neighbour 5 arcsec"]=rowE("no neighbour 5 arcsec",bm,bo["bends"],m=clean5); R["twins below 1.0"]=rowE("twins below 1.0",bend,bo["bends"],slow=1.0); J["B"]=R; J["made up"]={k:made(k,FT[k][1],FT[k][2],bo["bends"]) for k in FT}; say("  made-up skies with the fitted cut",json.dumps(J["made up"]))
say("  by speed: ",[(a,z,int(((sp>a)&(sp<=z)).sum()),round(float(bend[(sp>a)&(sp<=z)].mean()),3),round(float(fbend[(sp>a)&(sp<=z)].mean()),3)) for a,z in ((0,.4),(.4,.8),(.8,1),(1,1.2),(1.2,1.4),(1.4,1.8),(1.8,9))])
say("== C: pairs without WBM6's signs"); di=np.load(os.path.join(ROOT,"_external_data/wbm6/signs.npz"))["U_dirty_2"][pr]; cl=~di; f=np.flatnonzero((sp>1.2)&cl); t=twins(PR,f,np.flatnonzero((sp<.8)&cl)); x=eps(bend,f,t); xf=eps(fbend,f,t); none=cl&~bend; fr=none.mean(); NN={k:(SK["none"]["s"][:,i]>1.2) for i,k in enumerate(("N","canonical","alt"))}; J["C"]=dict(clean_fast=len(f),bend=x,firm=xf,fast_no_sign=int((none&(sp>1.2)).sum()),pairs_no_sign=int(none.sum()),expected_same_pairs={k:round(float((v&none).sum(1).mean()),1) for k,v in NN.items()},expected_all_pairs={k:round(float(v.sum(1).mean()),1) for k,v in NN.items()}); say(" ",J["C"])
fd=np.flatnonzero((sp>1.2)&di); say("  fast pairs with a sign: %d, bend %.3f"%(len(fd),bend[fd].mean()))
say("== D: middle speed of weak against strong pairs, all and without bends (no vote)")
gN=6.6743e-11*M*1.98847e30/(Z["sep_kAU"]*1.495978707e14)**2
for foot,a0 in (("canonical",9.3603e-11),("alt",1.13e-10)):
    wk,st=gN<a0,gN>4*a0; i=1 if foot=="canonical" else 2; f=lambda s,k:np.log(np.median(s[wk&k])/np.median(s[st&k])); al=np.ones(NP,bool); boost=np.mean([f(SK["none"]["s"][q,i],al)-f(SK["none"]["s"][q,0],al) for q in range(len(SK["none"]["s"]))]); r=(f(sp,~bend)-f(sp,al))/boost; mk=[(f(SK["C"]["s"][q,0],SK["C"]["d"][q]<=LINE)-f(SK["C"]["s"][q,0],al))/boost for q in range(len(SK["C"]["s"]))]; J["D "+foot]=dict(weak=int(wk.sum()),strong=int(st.sum()),law_boost_ln=round(float(boost),4),real_shift=round(float(r),3),made_up=[round(float(np.mean(mk)),3),round(float(np.std(mk)),3)]); say(" ",foot,J["D "+foot])
json.dump(J,open(os.path.join(HERE,"s2_result.json") if not FAKE else os.path.join(OUT,"fake_%s_%s.json"%tuple(sys.argv[1:3])),"w"),indent=1,default=float)
