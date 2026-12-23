from core import *
src=open('40_resolved.py').read(); exec(src[src.index('def resid'):src.index("if __name__=='__main__'")])
A=pd.read_pickle('apertif.pkl'); S=pd.read_pickle('sparc.pkl'); s=pd.read_pickle('sga.pkl'); BAD='AHCJ021623.5+320013'
# same fault elsewhere in Apertif? isophotal against total light
s=s[(s.g_mag_sb26>0)&(s.r_mag_sb26>0)].reset_index(drop=True); worst=[]
for _,g in A.iterrows():
    k=np.where((np.abs(s.dec-g.dec)<.05)&(np.abs(s.z_leda*299792.458-g.cz)<600))[0]
    if len(k)==0: continue
    d=np.hypot((s.ra[k]-g.ra)*np.cos(np.radians(g.dec)),s.dec[k]-g.dec); j=k[np.argmin(d)]; e=s.ebv[j]
    G0=22.5-2.5*np.log10(max(s.flux_g[j],1e-9))-3.214*e; R0=22.5-2.5*np.log10(max(s.flux_r[j],1e-9))-2.165*e
    lt=3.4215195257945465+(22.5-R0)/2.5+.7547362145700331*(G0-R0-.6)+2*np.log10(g.D)-np.log10(2); worst.append((abs(lt-g.ms),g['name'],round(g.ms,2),round(lt,2)))
worst.sort(reverse=True); print('largest gaps between isophotal and total star mass in Apertif:',worst[:4]); fix={w[1]:w[3] for w in worst}[BAD]
R=A.copy(); q=R.name==BAD; R.loc[q,'vs']=R.vs[q]*10**(fix-R.ms[q]); R.loc[q,'ms']=fix; r=R[q].iloc[0]; print('repaired log star mass',fix,'x',r.mg-r.ms-usual(np.log10(10**r.ms+10**r.mg)))
cut=lambda A:A[(A.inc>=50)&(A.inc<=75)&(np.abs(A.inc-A.inop)<=10)]; w4=lambda A:A[(A.inc>=40)&(A.inc<=80)]
sets={'with':A,'without':A[A.name!=BAD],'repaired':R}; out={}
for ft in A0:
    fits={'SPARC':S}
    for l,a in sets.items(): fits['Apertif '+l]=cut(a); fits['both '+l]=pd.concat([S,cut(a)]); fits['both, tilts 40-80, '+l]=pd.concat([S,w4(a)])
    for nme,d in fits.items():
        b,e,sc=fit(*rbeta(d,ft,es=.12,eg=.06)[:2]); f=lambda **k: huber(*rbeta(d,ft,**{**dict(es=.12,eg=.06),**k})[:2])[0][-1]
        sy=[(f(ds=.1)-f(ds=-.1))/2,(f(dg=.06)-f(dg=-.06))/2,(f(es=.16)-f(es=.08))/2]; t=np.sqrt(e*e+sum(v*v for v in sy)); main,me={'canonical':(-.0729,.0227),'alt':(-.0751,.0223)}[ft]; j=abs(b-main)/np.hypot(t,me)
        out.setdefault(ft,{})[nme]=dict(n=len(d),beta=round(b,4),chance=round(float(e),4),err=round(float(t),4),errors_from_zero=round(abs(b)/t,2),joint_errors_from_new_sample=round(float(j),2))
        print(ft,nme,out[ft][nme],flush=True)
json.dump(out,open('resolved_again.json','w'),indent=1)
