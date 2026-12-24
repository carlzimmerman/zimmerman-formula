from lib import *
import t1geom as T, csv
CL={"near":("/real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv","/real_research/data/widebinaries/dr4_extract/stage_A.npz"),"far":("/_external_data/dr4pz1_inputs/asx1_sample_V_copy.csv","/real_research/data/widebinaries/dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract/stage_A.npz")}
COL=['ra','dec','parallax','parallax_error','pmra','pmdec','pmra_error','pmdec_error','phot_g_mean_mag','bp_rp','ruwe','radial_velocity','radial_velocity_error']
def close(s):
    p=O+"/close_%s.npz"%s
    if os.path.exists(p): z=np.load(p); return {k:z[k] for k in z.files}
    rows=list(csv.DictReader(open(ROOT+CL[s][0]))); A=np.load(ROOT+CL[s][1]); sid=A['source_id'];o=np.argsort(sid); S={}
    for n in '12':
        x=np.array([int(r['source_id'+n]) for r in rows]); k=o[np.searchsorted(sid[o],x)]; assert (sid[k]==x).all(); S['source_id'+n]=x
        S['_k'+n]=k
    for c in COL:
        a=A[c]
        for n in '12': S[c+n]=a[S['_k'+n]].astype(float)
    for n in '12': del S['_k'+n]; S['parallax_offset'+n]=np.full(len(rows),-.060)
    S['sepcat']=np.array([float(r['sep_kAU']) for r in rows]); np.savez(p,**S); return S
if __name__=="__main__":
  for s in("near","far"):
    S=close(s); D0=derive(S,0); print(s,len(D0['d']),"max dev sep",np.max(abs(D0['sep']/S['sepcat']-1)))
