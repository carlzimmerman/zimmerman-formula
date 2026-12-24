# data-side: chance pairs, magnitudes, moving groups, evolved, metallicity proxy, plus jackknife of cuts
from lib import *
import t1geom as T, csv
def rch(s):
    W=ROOT+"/real_research/data/widebinaries/"
    p=H.CAT250 if s=="near" else W+"dr4cs1_post/aug/wide_binaries_cs1_shell_aug.csv"
    return {(int(r['source_id1']),int(r['source_id2'])):float(r['R_chance']) for r in csv.DictReader(open(p))}
for s in("near","far"):
    S=load(s); D=derive(S); ct=T.geom(S,D)[0]; D=derive(S,dm=D['dm']-ct); M=D['M1']+D['M2']; k=4.74047*D['d']/1000
    q=rch(s); R=np.array([q[(int(a),int(b))] for a,b in zip(S['source_id1'],S['source_id2'])]); g,v=gv(D['sep'],D['v'],M); ly=np.log10(g/9.36e-11)
    b=fitD(D); show(s+" base (geometry corrected)",b); n=len(M)
    print("  sum R_chance per bin",[round(float(R[(ly>=a)&(ly<c)].sum()),2) for a,c in zip(wbp.EDGES[:-1],wbp.EDGES[1:])])
    print("  frac vt>1.41 per bin",[round(float((v[(ly>=a)&(ly<c)]>1.4142).mean()),3) for a,c in zip(wbp.EDGES[1:-1],wbp.EDGES[2:])])
    vp=k*np.hypot(S['pmra1'],S['pmdec1']); G1,G2=S['phot_g_mean_mag1'],S['phot_g_mean_mag2']; 
    MG=[S['phot_g_mean_mag'+x]-5*np.log10(D['d']/10) for x in'12']; C=[S['bp_rp'+x].astype(float) for x in'12']
    # main-sequence ridge: running median colour->MG from all stars
    X=np.r_[C[0],C[1]];Y=np.r_[MG[0],MG[1]]; ok=np.isfinite(X); e=np.quantile(X[ok],np.linspace(0,1,41)); xm=.5*(e[1:]+e[:-1]); ym=np.array([np.median(Y[ok&(X>=a)&(X<c)]) for a,c in zip(e[:-1],e[1:])])
    dM=[y-np.interp(np.nan_to_num(x,nan=1.),xm,ym) for x,y in zip(C,MG)]
    ev=(MG[0]<3.5)&(C[0]>0.75); print("  evolved primaries",ev.sum(),"by MG<4:",(MG[0]<4).sum())
    er=[np.hypot(S['pmra_error'+x],S['pmdec_error'+x])*k/np.sqrt(H.G*M*H.MSUN/(D['sep']*H.KAU))*1e3 for x in'12']; en=np.hypot(*er)
    rw=np.maximum(S['ruwe1'],S['ruwe2']); ipd=np.maximum(S['ipd_frac_multi_peak1'],S['ipd_frac_multi_peak2'])
    sub={"R<0.003":R<.003,"R<0.001":R<.001,"drop evolved":~ev,"M_G1>4 (no turn-off)":MG[0]>4,"v_perp>15 km/s (no young)":vp>15,"v_perp>30":vp>30,"v_perp<40":vp<40,
     "both below ridge+0.3 (no overlum)":(dM[0]>-.3)&(dM[1]>-.3),"both |dMG|<0.3":(abs(dM[0])<.3)&(abs(dM[1])<.3),"ruwe<1.1":rw<1.1,"ipd=0":ipd==0,"dG<3":G2-G1<3,"dG<2":G2-G1<2,"G1>12":G1>12,"G1>13 both same CCD regime":G1>13,"G2<15.5":G2<15.5,"noise vt<.05":en<.05*np.sqrt(2),"no colour nan":np.isfinite(C[0])&np.isfinite(C[1]),"sep>8arcsec":D['th']>8,"sep>12arcsec":D['th']>12,"|b|>30":abs(S['b1'])>30,"Mtot<1.6":M<1.6,"Mtot>1.2":M>1.2,"vt<1.42":v<1.42}
    r=np.random.default_rng(3)
    for nm,m in sub.items():
        x=fitD(D,m,nb=4); show("  %s (%d)"%(nm,m.sum()),x,b)
        # random subsets of equal size -> expected scatter
        z=[]
        if n-m.sum()>30:
            for t in range(24):
                mm=np.zeros(n,bool); mm[r.permutation(n)[:m.sum()]]=1; w=fitD(D,mm,nb=1,seed=t); z.append([w[f][0]-b[f][0] for f in F])
            z=np.array(z); print("      random-drop sd %.3f %.3f"%tuple(z.std(0)))
