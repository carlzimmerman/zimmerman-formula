# written by an independent reader of the page (26 December 2026); only the folder names were changed when it was copied here
import os as _o; _L = _o.path.dirname(_o.path.dirname(_o.path.abspath(__file__))); _X = _o.path.join(_o.path.dirname(_o.path.dirname(_L)), '_external_data') + '/'
import json, math
import numpy as np
D=_L + '/'
F=json.load(open(D+'cir1_forecast.json')); A=json.load(open(D+'cir1_read_A.json')); J=json.load(open(D+'cir1_own_motion.json')); B=json.load(open(D+'cir1_read_B.json'))
# limit on discs, first writer's planted table, one sided and two sided
P=[0,.05,.1,.25,.5,1]; Y=[F['wide um all']['D'][0]]+[F['wide planted %g'%p]['D'][0] for p in P[1:]]
d,e=A['wide, new pairs']['D'][:2]; s=math.hypot(e,.006)
print('first: D',d,e,'1.645:',np.interp(d+1.645*s,Y,P),'1.96:',np.interp(d+1.96*s,Y,P),'2s',np.interp(d+2*s,Y,P))
# second writer's planting: D at 0, 5, 10, 25 per cent, planted INTO the real sky (so D(0) is the reading itself)
p2=[0,.05,.1,.25]; y2=np.array([.0051,.0283,.0515,.1216]); s2=math.hypot(.0103,.006)
for nm,z in (('1.645',1.645),('1.96',1.96),('2',2.)):
    for null in (0.,.002): print('second',nm,'null',null,'limit %.4f'%np.interp(.0051+z*s2-null, y2-.0051, p2), '| with first D: %.4f'%np.interp(d+z*s-null,y2-.0051,p2))
    # limit read straight off the second writer's table as if D(0) were its null
    print('   read straight off its table: %.4f'%np.interp(.0051+z*s2,y2,p2))
# binomial
from math import comb
print('P(X<=5|12,.87)',sum(comb(12,k)*.87**k*.13**(12-k) for k in range(6)))
print('28 or fewer of 66 at .87', sum(comb(66,k)*.87**k*.13**(66-k) for k in range(29)))
# own motion at 0.22 and 0.41
bs=[0,.1,.2,.3,.4,.5,.6]; R=B['new systems']
for w in ('tng','um'):
    for n in ('0-90','60-120','90-180'):
        y=[J['%s %g'%(w,b)][n][0] for b in bs]; er=[J['%s %g'%(w,b)][n][1] for b in bs]
        for b in (0,.22,.3,.41): v=np.interp(b,bs,y); ee=np.interp(b,bs,er); print(w,n,'b',b,'%.4f +- %.4f'%(v,ee),'real %.4f +- %.4f'%tuple(R[n][:2]),'real less sky %.4f = %.2f real errors, %.2f joint errors'%(R[n][0]-v,(R[n][0]-v)/R[n][1],(R[n][0]-v)/math.hypot(R[n][1],ee)))
print('first B exact',R['0-90'],'A exact',A['claim, new pairs']['0-8'],'old',A['claim, pairs SDSS could see']['0-8'])
print('agree in errors: A',(.4412-A['claim, new pairs']['0-8'][0])/.0614,'D',(.0051-d)/.0103,'B',(R['0-90'][0]-.5912)/.0123)
q=A['wide, new pairs']; print('15-30 less 60-120: %.4f +- %.4f'%(q['15-30'][0]-q['60-120'][0],math.hypot(q['15-30'][1],q['60-120'][1])))
q=A['wide, new, hosts above 11.0']; print('  hosts above 11: %.4f +- %.4f'%(q['15-30'][0]-q['60-120'][0],math.hypot(q['15-30'][1],q['60-120'][1])))
o=A['claim, pairs SDSS could see']['0-8']; n=A['claim, new pairs']['0-8']; print('old less new, claim A: %.3f +- %.3f'%(o[0]-n[0],math.hypot(o[1],n[1])))
