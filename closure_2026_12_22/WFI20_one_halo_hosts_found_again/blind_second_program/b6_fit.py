"""WFI20 blind, step 5: the joint fit to the sky's nine numbers."""
import numpy as np
from b4_lib import *
np.set_printoptions(precision=3,suppress=True,linewidth=160)
T={w:Table(w) for w in 'ACK'}; G=('light','pull','companions')
sky=lambda sm:[SKY['light'],SKY[sm][0],SKY[sm][1]]
def show(tag,t,sm,**k):
    r=fit(t,sm,sky(sm),**k); d=9 if 'use' not in k else 3*len(k['use'])
    print('%-34s %-5s chi2 %5.1f for %d, chance %.2g  %-24s D %s q %.2f'%(tag,sm,r['chi2'],d-4,r['p'],word(r['p']),r['D'],r['q'])); return r
for w in 'ACK':
    print('\n=== way',w,'(extra, no vote)' if w=='K' else ''); t=T[w]
    for sm in SH:
        r=show('all nine',t,sm); C=cov(sm); R=np.array(sky(sm))-r['model']
        for g in range(3): print('     %-10s sky %s  best %s  chi2 part %.1f'%(G[g],np.array(sky(sm)[g]),r['model'][g],R[g]@C[g]@R[g]))
        for tag,k in (('common errors halved',dict(half=.5)),('no numbers',dict(use=(0,1))),('no light',dict(use=(1,2))),('no pull',dict(use=(0,2))),('tables smoothed by a parabola',dict(smooth=True))): show(tag,t,sm,**k)
        a=fit(t,sm,sky(sm),use=(0,1)); b=fit(t,sm,sky(sm),use=(0,1),lightscale='free'); e=np.sqrt(max(a['chi2']-b['chi2'],0))
        print('  light against speeds alone: light x %.2f, %.1f errors: %s'%(b['s'],e,'AGREE' if e<2 else 'CANNOT TELL' if e<=3 else 'LIGHT SEES LESS' if b['s']<1 else 'LIGHT SEES MORE'))
    print('  halo mass light alone asks for, and the sky over the forecast there')
    for k in range(3):
        o=np.argsort(t.D[k]); L=t.L[k][o]; e=np.hypot(np.hypot(ERR['light'][k],.05),.04); D,hi,lo=[np.interp(x,L,t.D[k][o]) for x in (SKY['light'][k],SKY['light'][k]+e,SKY['light'][k]-e)]
        for sm in SH:
            v=[];p=[]
            for q in (0,.5,1): m=t.at(sm,k,np.array([D]),q); v.append(np.exp(SKY[sm][1][k]-m[2][0])); p.append(np.exp(SKY[sm][0][k]-m[1][0]))
            print('   class %d %-5s D %.3f (%.2f to %.2f): companions q=0,.5,1: %.2f %.2f %.2f; pull: %.2f %.2f %.2f'%(k+1,sm,D,lo,hi,*v,*p))
print('\n=== small choices, way A and C')
for w in 'AC':
    e=Table(w,eq=True); c=Table(w,rec=1)
    for sm in SH: show(w+' shells weighted alike',e,sm); show(w+' halo light cut at the virial radius',c,sm)
print('\n=== noise of the box: fit with one of 27 pieces left out')
for w in 'AC':
    X={sm:[] for sm in SH}
    for i in range(27):
        t=Table(w,cells=np.delete(np.arange(27),i))
        for sm in SH: r=fit(t,sm,sky(sm)); X[sm].append([r['chi2'],*r['D'],r['q']])
    for sm in SH: x=np.array(X[sm]); print(w,sm,'chi2 from %.1f to %.1f; jackknife errors chi2, D, q'%(x[:,0].min(),x[:,0].max()),np.sqrt(26*x.var(0)))
