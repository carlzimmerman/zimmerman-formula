from twod import *
import model
res={}
for lab in ('gas share','colour'):
    r=Run('logmean',dict(edd='2d')); v=(r.lmhi-r.lms) if lab=='gas share' else r.x.gr.values
    regroup(r,v); r.bins=[0]*len(r.idx); q=r.go(nmock=40,nbig=160); print('== split by',lab,len(r.idx),'groups'); show(q,'big'); res[lab]=q
json.dump(res,open('twod.json','w'))
