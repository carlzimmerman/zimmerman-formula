"""lead check: the registered catalogue's last cut (error of the scaled speed, 212 random trials, one seed) redone with other seeds and with many trials;
the value read by the frozen pipeline's own command line. argv: OUT list of jobs 'seedoffset:trials'"""
import sys; sys.dont_write_bytecode=True
import json,os,csv,numpy as np
from multiprocessing import get_context
ROOT="REPO"; REL=ROOT+"/dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"; EXT=ROOT+"/real_research/data/widebinaries/dr4_extract"
for p in ("prep_2026/gaia_dr4_prep","prep_2026/gaia_dr4_prep/catalog_builder","prep_2026/gaia_dr4_prep/dr4_ready_1","closure_2026_12_23/WBJ1_two_samples_ordinary_causes"): sys.path.insert(0,os.path.join(ROOT,p))
import build_catalog as B, wbj1 as W
W1="WORK/wbaudit/work_B4/flags.npy"
S=dict(np.load(EXT+"/stage_A.npz")); bj=json.load(open(REL+"/G8_primary_build.json")); F=dict(np.load(os.path.join(ROOT,bj["stage_F_dir"],"stage_F.npz")))
S.setdefault("non_single_star",np.zeros(len(S["ra"]),int)); sid=S["source_id"]; key={(x,y):i for i,(x,y) in enumerate(zip(sid[F["a"]].tolist(),sid[F["b"]].tolist()))}
cand=[(int(r["source_id1"]),int(r["source_id2"])) for r in csv.DictReader(open(REL+"/candidates_dr4.csv"))]; ci=np.array(sorted(key[c] for c in cand)); idx=ci[~np.load(W1)]
corr=dict(np.load(EXT+"/stage_G_corr_primary.npz")); z=np.load(EXT+"/AV_sfd98.npz"); a,b,th=F["a"][idx],F["b"][idx],F["th"][idx]
R=F["R"][idx] if "R" in F else np.zeros(len(a)); KE,FL,T=B.frozen_cuts(S,a,b,R,{"third":np.zeros(len(a),bool)})
M=T["M1_msun"]+T["M2_msun"]; vt=T["v_perp_kms"]*1e3/np.sqrt(W.H.G*M*W.H.MSUN/(T["sep_kAU"]*W.H.KAU)); av=(z["av"][a]<.5)&(z["av"][b]<.5)
reg={(int(r["source_id1"]),int(r["source_id2"])) for r in csv.DictReader(open(REL+"/wide_binaries_dr4.csv"))}
bias={int(r["source_id"]):float(r["tentative_parallax_bias"]) for r in csv.DictReader(open(W.BIAS))}
cU,sU=W.load("U"); bU={n:np.array([bias[i] for i in cU["source_id"+n]]) for n in "12"}
st={f+n:S[f][k].astype(float) for n,k in(("1",a),("2",b)) for f in("parallax","phot_g_mean_mag","bp_rp","ra","dec")}; pb=W.predicted(sU,bU,st,False)
def one(x):
    j,nt=x; sig=B.vt_error_mc(S,a,b,th,corr,n_trials=nt,seed=B.SEED+j); return sig
def fit(x):
    tag,m,cor=x; c={k:np.asarray(T[k])[m] for k in W.COLS}
    if cor: c=W.corrected(c,{k:v[m] for k,v in st.items()},{n:pb[n][m] for n in "12"})
    z=W.cli(c,f"WORK/wbaudit/lead/{tag}.csv"); os.remove(f"WORK/wbaudit/lead/{tag}.csv")
    return tag,int(m.sum()),[z[f]["g"] for f in("canonical","alt")],[round(z[f]["kap"],3) for f in("canonical","alt")]
if __name__=="__main__":
    out=sys.argv[1]; jobs=[tuple(map(int,x.split(":"))) for x in sys.argv[2:]]
    with get_context("fork").Pool(8) as P:
        sg=P.map(one,jobs,chunksize=1)
        big=[s for s,(j,n) in zip(sg,jobs) if n>=1000]; sel={f"s{j}_n{n}":av&(s<=.1*np.maximum(1,vt/2)) for s,(j,n) in zip(sg,jobs)}
        if big: sel["many"]=av&(np.sqrt(np.mean(np.square(big),0))<=.1*np.maximum(1,vt/2))
        res=P.map(fit,[(t+c,m,c=="_cor") for t,m in sel.items() for c in(("","_cor") if (t in("many","s0_n212")) else ("",))],chunksize=1)
    mine={(x,y) for x,y in zip(np.asarray(T["source_id1"])[sel.get("s0_n212",av)].tolist(),np.asarray(T["source_id2"])[sel.get("s0_n212",av)].tolist())}
    print("candidates",len(a),"registered",len(reg),"mine with the registered seed",len(mine),"common",len(mine&reg))
    if big: m=sel["many"]; print("kept by many trials",int(m.sum()),"near the line (error within 8 per cent of it)",int((av&(abs(np.sqrt(np.mean(np.square(big),0))/(.1*np.maximum(1,vt/2))-1)<.08)).sum()))
    for r in res: print(*r)
    json.dump(res,open(out,"w"))
