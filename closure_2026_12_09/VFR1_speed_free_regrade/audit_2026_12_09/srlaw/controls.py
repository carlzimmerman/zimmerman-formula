from pathlib import Path
import sys
import numpy as np
from scipy.special import expit
sys.path.insert(0,str(Path.cwd()/'deepseek_push/AGENTS_2026_12_09_WAVE5/SR_LAW'))
import sr_law_eval as E
import srdata as S

X=np.random.default_rng(17).uniform(-.5,.5,(2000,2))
fn=lambda a,b: -.65*expit(10000*(a-.01))+.02*b
ww=E.widths(fn,X,['lgb','lsig'],2)
print('planted steep 10-90 width',2*np.log(9)/10000,'actual returned widths',ww,'accepted A6',min(x for x in ww.values() if x>1e-9)>=.2)
print('physical scoring projection: F_H=1, F_S=2, both give S',E.suppress(np.array([1.,2.]),np.array([5.,5.])))
hs,ss=S.load_table(); g0=np.log10(S.K.G*S.K.MSUN*1e8/S.K.KPC**2/1e-10)
print('minimum abs geometry tag in SPARC',min(abs(r['lgb']+2*r['lr']-r['lmb']-g0) for r in ss))
print('HUD at line before any change',sum(r['D']>=-.1 for r in hs),sum(r['Dalt']>=-.1 for r in hs))
