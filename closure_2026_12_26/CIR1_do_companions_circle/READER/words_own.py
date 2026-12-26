# written by an independent reader of the page (26 December 2026); only the folder names were changed when it was copied here
import os as _o; _L = _o.path.dirname(_o.path.dirname(_o.path.abspath(__file__))); _X = _o.path.join(_o.path.dirname(_o.path.dirname(_L)), '_external_data') + '/'
import json, glob, math
D=_L + '/'
F=json.load(open(D+'cir1_forecast.json')); A=json.load(open(D+'cir1_read_A.json')); B=json.load(open(D+'cir1_read_B.json'))
RA={}; RB={}
for f in sorted(glob.glob(D+'cir1_rows_A_*.json')): RA.update(json.load(open(f)))
for f in sorted(glob.glob(D+'cir1_rows_B_*.json')): RB.update(json.load(open(f)))
print('rows: claim', sum(k.startswith('claim') for k in RA), 'wide', sum(k.startswith('wide') for k in RA), 'no vote', sum(k.startswith('no vote') for k in RA), 'B', len(RB))
def w(v,s,lo,hi,c,sc):
    t=math.sqrt(s*s+sc*sc)
    r=[]
    if v>hi+3*s and v>c-2*t: r.append('REPEATED')
    elif v>hi+3*s: r.append('WEAKER ABOVE')
    if v<c-3*t and v<hi+2*s: r.append('NOT REPEATED')
    if v<lo-3*s: r.append('BELOW')
    return r or ['CANNOT TELL']
m=A['claim, new pairs']['0-8']; lo=min(F['claim um all']['0-8'][0],F['claim tng all']['0-8'][0]); hi=max(F['claim um all']['0-8'][0],F['claim tng all']['0-8'][0])
print('A main',m,lo,hi,w(m[0],m[1],lo,hi,.87,.07))
for k,q in RA.items():
    if 'claim' in k: print('   ',k,[round(x,4) for x in q['0-8']],w(q['0-8'][0],q['0-8'][1],lo,hi,.87,.07))
def wd(d,e):
    s=math.sqrt(e*e+.006**2); return 'SEEN' if d>3*s else 'BACK' if d<-3*s else 'NONE' if abs(d)<2*s else 'CANNOT'
m=A['wide, new pairs']['D']; print('WIDE',m,wd(*m[:2]), 'skies', F['wide um all']['D'], F['wide tng all']['D'])
for k,q in RA.items():
    if 'wide' in k: print('   ',k,[round(x,4) for x in q['D']],wd(*q['D'][:2]), 'D/s %.2f'%(q['D'][0]/math.hypot(q['D'][1],.006)))
def b(q,key):
    kk=key if 'B %s um'%key in F else 'main'
    h=[F['B %s %s'%(kk,s)]['0-90'][0] for s in ('um','tng','tng2')]; lo,hi=min(h),max(h); c=(lo+hi)/2+.10
    v,s=q['0-90'][:2]; t=math.hypot(s,.024)
    return w(v,s,lo,hi,c,.024),kk,'v %.4f s %.4f lo %.4f hi %.4f c %.4f | hi+3s %.4f c-2t %.4f c-3t %.4f hi+2s %.4f | above hi by %.2f s'%(v,s,lo,hi,c,hi+3*s,c-2*t,c-3*t,hi+2*s,(v-hi)/s)
print('B main',b(B['new systems'],'main'))
n=0
for k,q in RB.items():
    r=b(q,k); n+=r[0]!=['CANNOT TELL']; print('   ',k,r)
print('changed',n,'of',len(RB))
