from lib import *
import pickle, collections
def star_light(A,i):
    g=A["g_mag_sb26"][i]; r=A["r_mag_sb26"][i]; e=A["ebv"][i]
    if not (g>0 and r>0): return None
    gr=(g-3.214*e)-(r-2.165*e)
    f=10**(0.4*(22.5-(r-2.165*e)))
    ft=A["flux_r"][i]; broken=abs(math.log10(10**(0.4*(22.5-r))/ft)) if ft>0 else 9
    return gr,f,broken
def build():
    A=load_sga(); sp=sparc_names(); out=[]; why=collections.Counter()
    # --- Apertif
    g=viz(BASE+"input/apf1_apertif/galaxies.tsv")
    kin=collections.defaultdict(list); den=collections.defaultdict(list)
    for x in viz(BASE+"input/apf1_apertif/kinem.tsv"): kin[x["AWES"]].append(x)
    for x in viz(BASE+"input/apf1_apertif/density.tsv"): den[x["AWES"]].append(x)
    apos=[]
    for x in g:
        n=x["AWES"]; ra,de=fl(x["RAJ2000"]),fl(x["DEJ2000"]); apos.append((ra,de))
        inc=fl(x["IncKin"]); D=fl(x["Dcf4-1"]); D2=[fl(x["Dcf4-2"]),fl(x["Dcf4-3"])]
        if x["AccepFlag"] not in("1","2") : why["A flag"]+=1; continue
        if x["Inter"]=="1": why["A interacting"]+=1; continue
        if not 40<=inc<=80: why["A tilt"]+=1; continue
        if not D>0 or any(abs(math.log10(d/D))>0.1 for d in D2 if d>0): why["A distance"]+=1; continue
        k=kin[n]; R=np.array([fl(q["rad-arcsec"]) for q in k]); V=np.array([fl(q["Vcirc"]) for q in k]); eV=np.array([fl(q["e_Vcirc"]) for q in k])
        o=np.argsort(R); R,V,eV=R[o],V[o],eV[o]
        ok=np.isfinite(V)&(V>0)
        INC=np.array([fl(q["inc"]) for q in k])[o][ok]; PA=np.array([fl(q["PA"]) for q in k])[o][ok]
        R,V,eV=R[ok],V[ok],eV[ok]
        if len(R)<3: why["A rings"]+=1; continue
        near=np.where((np.abs(A["dec"]-de)<0.15)&(np.abs((A["ra"]-ra+180)%360-180)<0.15/np.cos(np.radians(de))))[0]
        s=sep_arcsec(ra,de,A["ra"][near],A["dec"][near])
        c=[(si,j) for si,j in zip(s,near) if si<=max(20,0.25*60*A["d26"][j]) and abs(A["z_leda"][j]*299792.458-fl(x["Vsyskin"]))<600]
        if not c: why["A no atlas"]+=1; continue
        si,j=min(c)
        nm={norm(x["AName1"]),norm(x["AName2"]),norm(str(A["galaxy"][j]))}
        if nm&sp: why["A SPARC"]+=1; continue
        L=star_light(A,j)
        if L is None or not -0.3<L[0]<1.6 or not A["r_sma50"][j]>0: why["A light"]+=1; continue
        d=den[n]; rd=np.array([fl(q["rad-arcsec"]) for q in d]); S=np.array([fl(q["SigmaHI"]) for q in d]); o=np.argsort(rd); rd,S=rd[o],S[o]
        ok=np.isfinite(S)
        if ok.sum()<2: why["A density"]+=1; continue
        out.append(dict(sv="A",name=n,alt=str(A["galaxy"][j]),D=D,eD=fl(x["e_Dcf4-1"]),inc=inc,flag=int(x["AccepFlag"]),R=R,V=V,eV=eV,INC=INC,PA=PA,rd=rd[ok],S=S[ok],
          MHI=fl(x["MHI"])*1e9,bmaj=fl(x["bmaj"]),bmin=fl(x["bmin"]),gr=L[0],fr=L[1],broken=L[2],rs=KS*A["r_sma50"][j],re=A["r_sma50"][j],sersic=A["sersic"][j],ba=A["ba"][j],morph=str(A["morph"][j]),d26=A["d26"][j],sep=si,nres=fl(x["Nres"]),sn=fl(x["meanS/N"])))
    why["A in"]=len(out)
    # --- WALLABY
    best={}
    def tr(s): m=re.search(r"TR\s*(\d+)",s); return int(m.group(1)) if m else 0
    for rel,kf,cf in [(2,"AS102.wallaby_pdr2_kinematic_models_v01.csv","AS102.wallaby_pdr2_sourcecatalogue_v01.csv"),(1,"AS102.wallaby_pilot_dr1_kinmodel_cat_v01.csv","AS102.wallaby_pilot_dr1_sourcefind_cat_v01.csv")]:
        cat={}
        for q in csv.DictReader(open(BASE+"input/wallaby/"+cf)):
            cat[(q["name"],q["team_release"].replace(" ",""))]=q; cat.setdefault(q["name"],q)
        for q in csv.DictReader(open(BASE+"input/wallaby/"+kf)):
            c=cat.get((q["name"],q["team_release"].replace(" ","")),cat.get(q["name"]))
            key=(rel,tr(q["team_release_kin"]))
            if q["name"] not in best or key>best[q["name"]][0]: best[q["name"]]=(key,q,c)
    why["W models"]=len(best); seen=[]
    arr=lambda s: np.array([fl(z) for z in s.split(",")])
    for n,(key,q,c) in sorted(best.items()):
        if c is None: why["W no cat"]+=1; continue
        ra,de=fl(q["ra_model"]),fl(q["dec_model"])
        inc=fl(q["inc_model"])
        if fl(q["qflag_model"]) not in (0.0,1.0): why["W flag"]+=1; continue
        near=np.where((np.abs(A["dec"]-de)<0.05)&(np.abs((A["ra"]-ra+180)%360-180)<0.05/np.cos(np.radians(de))))[0]
        s=sep_arcsec(ra,de,A["ra"][near],A["dec"][near])
        cc=[(si,j) for si,j in zip(s,near) if si<=60 and (A["z_leda"][j]<=-1 or not np.isfinite(A["z_leda"][j]) or abs(A["z_leda"][j]*299792.458-fl(q["vsys_model"]))<600)]
        if len(cc)==0: why["W no atlas"]+=1; continue
        if len(cc)>1: why["W not unique"]+=1; continue
        if not 35<=inc<=80: why["W tilt"]+=1; continue
        si,j=cc[0]
        if any(sep_arcsec(ra,de,np.array([a]),np.array([b]))[0]<60 for a,b in apos): why["W in Apertif"]+=1; continue
        if any(sep_arcsec(ra,de,np.array([a]),np.array([b]))[0]<30 for a,b in seen): why["W double"]+=1; continue
        if norm(str(A["galaxy"][j])) in sp: why["W SPARC"]+=1; continue
        R,V,eV=arr(q["rad"]),arr(q["vrot_model"]),arr(q["e_vrot_model"])
        ok=np.isfinite(V)&(V>0); R,V,eV=R[ok],V[ok],eV[ok]
        if len(R)<3: why["W rings"]+=1; continue
        L=star_light(A,j)
        if L is None or not -0.3<L[0]<1.6 or not A["r_sma50"][j]>0: why["W light"]+=1; continue
        rd=arr(q["rad_sd"]); S=arr(q["sd_fo_model"]); ok=np.isfinite(S)
        if ok.sum()<2: S=arr(q["sd_model"])*math.cos(math.radians(inc)); ok=np.isfinite(S); why["W sd from sd_model"]+=1
        lm=c.get("log_m_hi_corr"); lm=fl(lm) if lm else float("nan")
        if not np.isfinite(lm): lm=fl(c["log_m_hi"])
        seen.append((ra,de))
        out.append(dict(sv="W",name=n,alt=str(A["galaxy"][j]),D=fl(c["dist_h"]),eD=0.1*fl(c["dist_h"]),inc=inc,flag=int(fl(q["qflag_model"])),R=R,V=V,eV=eV,INC=np.full(len(R),inc),PA=np.full(len(R),0.),rd=rd[ok],S=S[ok],
          MHI=10**lm,bmaj=30.,bmin=30.,gr=L[0],fr=L[1],broken=L[2],rs=KS*A["r_sma50"][j],re=A["r_sma50"][j],sersic=A["sersic"][j],ba=A["ba"][j],morph=str(A["morph"][j]),d26=A["d26"][j],sep=si,nres=float("nan"),sn=float("nan")))
    why["W in"]=sum(o["sv"]=="W" for o in out)
    return out,why
if __name__=="__main__":
    o,w=build(); pickle.dump(o,open(BASE+"work/sample.pkl","wb"))
    print(dict(w))
    sel=collections.Counter(); rm=[]
    for q in o:
        L=10**(C0+C1*(q["gr"]-0.6))*q["fr"]*q["D"]**2; Ms=0.5*L; m=math.log10(Ms+1.33*q["MHI"]); q["m"]=m
        k=q["D"]*1e3/206264.8
        RR,SS=gas_nodes(q["rd"]*k,q["S"]); rm.append(nodes_mass(RR,SS)/q["MHI"])
        ins=(q["R"]>=q["rs"])&(q["R"]<=0.5*q["R"][-1])
        big=m>9; sel[q["sv"]+" m>9"]+=big; sel[q["sv"]+" m>9 light"]+=big and q["broken"]<0.15; sel[q["sv"]+" all"]+=big and q["broken"]<0.15 and ins.sum()>0
        if q["sv"]=="W": print(q["name"],q["alt"],round(m,2),round(q["broken"],2),"n_in",ins.sum(),round(q["rs"],1),q["R"][0],q["R"][-1])
    print(sel); rm=np.array(rm); sv=np.array([q["sv"] for q in o])
    for s in "AW": print(s,"gas from profile / catalogue: 16,50,84",np.percentile(rm[sv==s],[16,50,84]).round(2))
