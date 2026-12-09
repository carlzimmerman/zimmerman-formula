from pathlib import Path
import sys
import numpy as np
import pandas as pd

lane=Path.cwd()/'deepseek_push/AGENTS_2026_12_09_WAVE5/SR_LAW'
sys.path.insert(0,str(lane))
import srdata as S
import sr_law_eval as E
import sr_law_fit as B
hud,sp=S.load_table(); rows=hud+sp
h=np.array([r['sample']=='HUD' for r in rows]); f=np.array([r.get('subset',{}).get('faint',False) for r in rows])
for i in range(3):
    tr=B.make_split(hud,sp,i)
    assert np.array_equal(tr,np.load(lane/('mask_r%d.npy'%[1,3,4][i])))
    print('split',i,'gas-rich train test',int(sum(r.get('subset',{}).get('gasrich',False) and t for r,t in zip(rows,tr))),int(sum(r.get('subset',{}).get('gasrich',False) and not t for r,t in zip(rows,tr))))
for key in ('gasrich','faint'):
    print('n',key,sum(r['subset'][key] for r in sp))
print('ever train counts all three',np.bincount(np.sum([B.make_split(hud,sp,i) for i in range(3)],axis=0)))
print('r1 test and others train',sum((~B.make_split(hud,sp,0)) & (B.make_split(hud,sp,1)|B.make_split(hud,sp,2))))
raw_sp=S.K.load_sparc()
print('SPARC Reff below available 3-point range',sum(q['Reff']<min(q['R']) for q in raw_sp),len(raw_sp),'faint',sum(q['Reff']<min(q['R']) and z['subset']['faint'] for q,z in zip(raw_sp,sp)))
geom=np.array([q['lgb']+2*q['lr']-q['lmb']-np.log10(S.K.G*S.K.MSUN*1e8/S.K.KPC**2/1e-10) for q in rows]);
for m in (h,~h,f):
 print('geometry quantiles',np.quantile(geom[m],[0,.05,.5,.95,1]),'SD',np.std(geom[m]))
print('geometry identity AUC',E.auc(-abs(geom[h]),-abs(geom[f])),E.auc(-abs(geom[h]),-abs(geom[~h])))
for i in range(3):
 m=~B.make_split(hud,sp,i)
 print('geometry AUC held out',i,E.auc(-abs(geom[h&m]),-abs(geom[f&m])))
front=pd.read_csv(lane/'front_all.csv'); front=front[front.error.isna()]
print('valid front',len(front))
for foot in ('canonical','alt'):
    errors=[]; numer=[]
    for _,g in front[front.foot==foot].iterrows():
        names=g.feats.split(','); X=np.array([[q[n] for n in names] for q in rows])
        fn=E.compile_eq(g.equation,len(names))
        with np.errstate(all='ignore'):
            F=np.broadcast_to(np.asarray(fn(*X.T)),(len(rows),)); F=np.clip(F,-6,3)
        d=np.array([q['D' if foot=='canonical' else 'Dalt'] for q in rows]); n=np.array([q['nu' if foot=='canonical' else 'nualt'] for q in rows]); e=E.corrected(d,n,F)
        p0=np.mean(d[~h]**2); a=np.mean((e[~h]-d[~h])**2); cross=2*np.mean(d[~h]*(e[~h]-d[~h])); actual=np.sqrt(p0+a+cross)
        assert abs(actual-g.rms_after_sparc)<1e-12
        errors.append((actual,cross,np.sqrt(a),g.run,g.equation,float(g.after_hud),bool(g.A1),bool(g.A2),bool(g.A3),bool(g.A5),bool(g.A6)))
        numer.append(cross)
    print('cross moment and min actual',foot,np.min(numer),np.max(numer),'negative',np.count_nonzero(np.array(numer)<0),'count',len(numer),min(errors))
print('scale-constant analytic test RMS baseline=.0563 shift=.05 correlated cancel=.0063, quadrature=',np.hypot(.0563,.05))
