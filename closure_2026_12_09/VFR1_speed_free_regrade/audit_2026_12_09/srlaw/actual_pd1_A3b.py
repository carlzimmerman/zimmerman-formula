from pathlib import Path
import contextlib
import io
import json
import sys

import numpy as np
import pandas as pd

repo=Path.cwd()
lane=repo/'deepseek_push/AGENTS_2026_12_09_WAVE5/SR_LAW'
sys.path.insert(0,str(lane))
import srdata as S
import sr_law_eval as E
p=repo/'closure_2026_11_09/PD1_phantom_is_dust/pd1.py'
src=p.read_text()
prefix=src[:src.index('# ---------------- gates')]
start=prefix.index('GALS = Q8.load_sparc();')
stop=prefix.index('lU, lN =')
# The omitted cluster/lensing imports are unused by the standalone PD1 P2 SPARC grader.
prefix=prefix[:start]+'GALS = Q8.load_sparc()\n'+prefix[stop:]
PD={'__file__':str(p),'__name__':'pd1_p2_audit'}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(prefix,str(p),'exec'),PD)
text=src[src.index('def sparc('):src.index('def cl_points(')]
exec(compile(text,str(p),'exec'),PD)
old='ge = np.where(inside, glaw(g, a0), gout) + (np.array([G * m_left(r_, left, rms) / r_ ** 2 for r_ in Rm])[:, None] if left > 0 else 0.0)'
new='core = np.where(inside, glaw(g, a0), gout); lf = (np.array([G * m_left(r_, left, rms) / r_ ** 2 for r_ in Rm])[:, None] if left > 0 else 0.0); ge = core + lf; CAPTURE(q, g + lf * 10 ** Tf, core * 10 ** Tf - g)'
assert text.count(old)==1
caps={}
PD['CAPTURE']=lambda q,n,x:caps.__setitem__(q['name'],(q,n,x))
exec(compile(text.replace(old,new).replace('def sparc(','def capture_sparc('),str(p),'exec'),PD)
meta=json.loads(p.with_suffix('.json').read_text())
hud,sp=S.load_table()
extended={r['name']:r for r in sp}
for r in S.K.load_sparc(require_lowq=False):
    if r['name'] in extended:
        continue
    Ms, Mg = .5*r['L36']*1e9,1.33*r['MHI']*1e9; M=Ms+Mg
    v=float(np.interp(r['Reff'],r['R'],r['Vo']/1e3)); gmean=np.mean(r['gNv'])
    extended[r['name']]=dict(lgb=np.log10(gmean/1e-10),lsig=np.log10(M/(2*np.pi*r['Reff']**2)/1e7),lj=np.log10(v*r['Reff']),fg=Mg/M,lmb=np.log10(M/1e8),lr=np.log10(np.mean(r['R'])),lreff=np.log10(r['Reff']),lv=np.log10(max(v,1e-3)/10),nu=S.K.nu(gmean/S.A0C),nualt=S.K.nu(gmean/S.A0A))
front=pd.read_csv(lane/'front_all.csv'); front=front[front.error.isna()]
for foot in ('canonical','alt'):
    a0=PD['A0'][foot]; tab=meta[foot]['share_tables']['z0.0']
    got=PD['capture_sparc'](foot,a0,tab)['all']['rms']
    ref=PD['sparc'](foot,a0,tab)['all']['rms']
    print('faithful PD1 originals/capture',foot,ref,got,'N Gal',len(caps),'have F',sum(n in extended for n in caps),flush=True)
    assert abs(ref-got)<1e-15 and abs(ref-(.05627 if foot=='canonical' else .05583))<3e-5
    def grade(Fs, mode):
        new, old, shifts, cross, ws, ups, upsold = [], [], [], [], [], [], []
        for name,(q, n, ph) in caps.items():
            lr=np.log10(q['GO'])[:,None]-np.log10(np.maximum(n+ph,1e-300)); W=np.where(q['OK'],q['W'][:,None],0.)
            f=Fs.get(name,0.0)
            if mode=='global S':
                z=extended.get(name,{}).get('nu' if foot=='canonical' else 'nualt',2.0)
                ff=E.suppress(f,z)
            else:
                bare=q['GB']; z=(bare+ph)/np.maximum(bare,1e-300)
                valid_z=np.where(z>1,z,2.0)
                ff=np.where(z>1,E.suppress(f,valid_z),1.0)
            up=np.log10(np.maximum(n+ph,1e-300))-np.log10(np.maximum(n+ff*ph,1e-300))
            r0=np.where(q['OK'],lr,0); shift=np.where(q['OK'],up,0)
            EN=W.sum(0); E0=(W*r0*r0).sum(0); shift2=(W*shift**2).sum(0); cr=(2*W*r0*shift).sum(0)
            with np.errstate(divide='ignore',invalid='ignore'):
                k0=np.argmin(E0/np.maximum(EN,1e-300)); kn=np.argmin((E0+shift2+cr)/np.maximum(EN,1e-300))
            old.append(E0[k0]); new.append(E0[kn]+shift2[kn]+cr[kn]); shifts.append(shift2[k0]); cross.append(cr[k0]); ws.append((EN[k0],EN[kn])); ups.append(PD['Q8'].UPS[kn]); upsold.append(PD['Q8'].UPS[k0]);
        w0,w1=np.sum(ws,axis=0)
        return np.sqrt(sum(new)/w1), np.sqrt((sum(old)+sum(shifts)+sum(cross))/w0), np.median(ups),np.sqrt(sum(shifts)/w0),sum(cross)/w0
    ident=grade({},'global S')
    print('S=1 control ref',ref,'both fixed and refit',ident,flush=True)
    assert abs(ref-ident[0])<1e-13 and abs(ref-ident[1])<1e-13
    for mode in ('global S','local multiplier'):
        out=[]
        for _,g in front[front.foot==foot].iterrows():
            feats=g.feats.split(','); names=[n for n in caps if n in extended]; X=np.array([[extended[n][f] for f in feats] for n in names]); fun=E.compile_eq(g.equation,len(feats))
            with np.errstate(all='ignore'):
                aa=np.broadcast_to(np.asarray(fun(*X.T)),(len(names),)); aa=np.clip(aa,-6,3)
            Fs={n:a for n,a in zip(names,aa) if np.isfinite(a)}
            rr=grade(Fs,mode)
            passed=rr[0]<=.066 and .5<=rr[2]<=.8
            out.append((rr[0],rr[1],rr[2],rr[3],rr[4],bool(g.A1 and g.A2 and g.A3 and g.A5 and g.A6 and g.A7 and g.A3b),g.run,g.equation,float(g.after_hud),int(len(names)-len(Fs)),passed))
        for ob in out:
            if ob[5] and ob[-1]:
                print('A3b_joint',foot,mode,ob,flush=True)
        print('mode',foot,mode,'true RMS min',min(out),'number true A4 pass',sum(o[-1] for o in out),'joint',sum(o[-1] and o[5] for o in out),'best other gates',min([o for o in out if o[5]],default=None),flush=True)
