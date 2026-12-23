from model import *
import sys
V={
'base':{},
'v1 SDSS stars McGaugh':dict(star='M'),'v2 SDSS stars Taylor':dict(star='T'),'v3 tilt from atlas':dict(tilt='atlas'),'v4 tilt 60-80':dict(imin=60),
'v5 ring x0.7':dict(fr=0.7),'v6 ring x1.4':dict(fr=1.4),'v7 distances x1.039':dict(fD=1.039),'v8 above 9.5':dict(mlo=9.5),'v9 below 11':dict(mhi=11.0),
'v10 star drift 0.09':dict(pb=0.09),
'v11 width SPARC alone':dict(width=dict(p0=-0.045,p1=0.904,cov=np.diag([0.014**2,0.051**2]))),
'v12 width Apertif alone':dict(width=dict(p0=-0.047,p1=0.883,cov=np.diag([0.006**2,0.039**2]))),
'v13 blue only':dict(blue=True)}
if __name__=='__main__':
    res={}
    for rd in ('logmean','meanlog'):
        for nm,o in V.items():
            q=Run(rd,o).go(nmock=40,nbig=160); res[rd+'|'+nm]=q; s=f"{rd:8s} {nm:24s} n {q['n']:4d}"
            for ft in FOOT:
                R=q['foot'][ft]; s+=f" | {ft[:5]} {R['big']['lane'][:9]:9s} (w40 {R['w40']['lane'][:6]}) "+' '.join(f"{q['G'][ft][h]:+.0f}{R['big'][h]['word'][0]}" for h in HAL)+f" law {R['law']['chi2'] if 'law' in R else R['big']['law']['chi2']:.0f}/{R['big']['law']['limit']:.0f} {R['big']['law']['word'][:4]}"
            print(s,flush=True); json.dump(res,open(os.path.join(HERE,'variants.json'),'w'))
