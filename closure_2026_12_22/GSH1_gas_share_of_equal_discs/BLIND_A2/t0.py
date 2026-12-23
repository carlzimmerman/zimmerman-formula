from lib import *
# checks: Freeman against cone sum; Kepler limit
R=np.linspace(0,12,600); S=np.exp(-R)*1e6; S[-1]=0
r=np.array([0.5,1,2.2,4,8])
print(lin_disc(r,R,S)/freeman(r,2*np.pi*1e6,1.0))
A=load_sga()
print(len(A["ra"]), {k:(np.nanmin(A[k]),np.nanmax(A[k]),np.isnan(A[k]).sum()) for k in ["z_leda","g_mag_sb26","r_mag_sb26","flux_r","ebv","sersic","r_sma50","d26"]})
s=sparc_names(); print(len(s),sorted(s)[:40])
g=viz(BASE+"input/apf1_apertif/galaxies.tsv"); print(len(g),g[0])
import collections
for f in ["AS102.wallaby_pdr2_kinematic_models_v01.csv","AS102.wallaby_pilot_dr1_kinmodel_cat_v01.csv"]:
    k=list(csv.DictReader(open(BASE+"input/wallaby/"+f)))
    print(f,len(k),len(set(x["name"] for x in k)),collections.Counter((x["team_release_kin"],x["qflag_model"]) for x in k))
    print(collections.Counter(round(np.diff([float(y) for y in x["rad"].split(",")])[0],1) if "," in x["rad"] else -1 for x in k))
    print([ (x["rad"][:20],x["rad_sd"][:20]) for x in k if not x["rad"].startswith("7.5")][:8])
for f in ["AS102.wallaby_pdr2_sourcecatalogue_v01.csv","AS102.wallaby_pilot_dr1_sourcefind_cat_v01.csv"]:
    k=list(csv.DictReader(open(BASE+"input/wallaby/"+f)))
    print(f,len(k),len(set(x["name"] for x in k)),k[0].keys(),collections.Counter(x["team_release"] for x in k))
