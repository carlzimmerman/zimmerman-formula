"""Second program, step 3: finder on the real positions; gates G1 to G3 only. No bend is counted here, no pair speed is read.   -> stars.npz (large folder), s2_gates.json"""
from s2_lib import *
import json
A=load(True); X=design(A); G=A["S_phot_g_mean_mag"]; b=bins(G); o=go(A,X,A["w"],True); n,m=A["ok"].shape; J={}
da=np.r_[(o["p5"][:,2]-A["S_pmra"])/A["S_pmra_error"],(o["p5"][:,3]-A["S_pmdec"])/A["S_pmdec_error"]]; J["G1"]=dict(signed_middle=[float(np.median(da[:n])),float(np.median(da[n:]))],middle_size=float(np.median(np.abs(da))),passes=bool(np.median(np.abs(da))<.5))
k=middle(o["D"],b); kc=np.array([np.median(o["Dc"][b==i])/3.3567 for i in range(10)]); D=o["D"]/k[b]
f=firm(X,A["w"],A["e"],o,A["blk"],np.flatnonzero(D>LINE),k[b])
r=o["r9"]/np.sqrt(np.clip(1-o["lev"],.3,1)); g=np.random.default_rng(77); T=[];kt=[]
for i in range(12):
    sg=np.take_along_axis(g.choice([-1.,1.],(n,m)),A["blk"],1); t=go(A,X,np.where(A["ok"],r*sg,0)); q=middle(t["D"],b); kt.append(q); T.append((t["D"]/q[b]).astype(np.float32))
T=np.array(T); J["G2"]=dict(noise_factor=np.round(k,3).tolist(),noise_factor_sign_turns=np.round(np.mean(kt,0),3).tolist(),turns_pass=float((T>LINE).mean()),turns_pass_with_real_factor=float(((T*np.array(kt)[:,b]/k[b])>LINE).mean()),passes=bool(k.min()>.8 and k.max()<3 and (T>LINE).mean()<=.005))
s=np.sqrt(np.einsum("nii->ni",o["cb"])*k[b][:,None]); z=o["p7"][:,5:7]/s; i,j=A["i"],A["j"]; 
def G3(q): return [round(float(q.mean()),4),round(float(q.std()/np.sqrt(len(q))),4)]
pr=(z[i]*z[j]).sum(1)/2; quiet=np.maximum(D[i],D[j])<LINE; cl=(np.clip(z[i],-4,4)*np.clip(z[j],-4,4)).sum(1)/2; gb=bins(np.maximum(G[i],G[j])); J["G3"]=dict(all_pairs=G3(pr),clipped_at_4=G3(cl),pairs_without_a_bend=G3(pr[quiet]),by_brightness_quiet=[G3(pr[quiet&(gb==a)]) for a in range(10)])
sh=(o["p7"][i,5:7]+o["p7"][j,5:7])/2; J["G3"]["shared_mean_bend_mas_yr2_quiet"]=np.round(np.median(sh[quiet],0),6).tolist(); J["G3"]["passes"]=bool(all(abs(J["G3"][a][0])<3*J["G3"][a][1] for a in ("all_pairs","clipped_at_4","pairs_without_a_bend")))
# own yardstick for RUWE: scatter of single CCD positions around the straight path
Nc=(A["n"]*A["ok"]).sum(1); S2=((A["ss"]+A["n"]*o["r5"]**2)*A["ok"]).sum(1)/(Nc-5); med=np.array([np.median(S2[b==a]) for a in range(10)]); lc=np.array([np.median(G[b==a]) for a in range(10)]); own=np.sqrt(S2/np.exp(np.interp(G,lc,np.log(med)))); J["ruwe"]=dict(G=np.round(lc,2).tolist(),one_ccd_scatter_mas=np.round(np.sqrt(med),4).tolist(),rank_correlation=float(np.corrcoef(np.argsort(np.argsort(own)),np.argsort(np.argsort(A["S_ruwe"])))[0,1]))
hi=A["S_ruwe"]>1.15; J["ruwe"]["own_when_Gaia_above_1.15"]=[float(np.median(own[hi])),float(np.median(A["S_ruwe"][hi]))]
np.savez(os.path.join(OUT,"stars.npz"),D=D,Dc=o["Dc"]/kc[b],firm=f,s=o["s"],use=o["use"],p5=o["p5"],p7=o["p7"],cb=o["cb"],k=k,kt=np.mean(kt,0),kc=kc,r=r.astype(np.float32),T=T,S2med=np.exp(np.interp(G,lc,np.log(med))),own=own)
json.dump(J,open(os.path.join(HERE,"s2_gates.json"),"w"),indent=1); print(json.dumps(J,indent=1)); print("extra error per visit, middle by brightness bin (mas)",[round(float(np.median(o["s"][b==a])),4) for a in range(10)])
