from attack import *
r=np.load('rand.npz');z=np.load(RP+'fsk1/sky.npz')
fr=z['FRESH'][np.floor((r['ra']-120)*10).astype(int),np.floor((r['de']+7)*10).astype(int)]
print('fresh share randoms %.3f members %.3f'%(fr.mean(),p['fresh'][OK].mean()))
def Qf(sel):
    t=np.stack([np.stack([np.bincount(own[sel],RR[q,sel,b],2*n) for b in range(11)],1) for q in range(6)]);c=fold(np.bincount(own[sel],minlength=2*n)[None,:,None].astype(float))[0]
    out=fold(t)
    # normalise per group: total per member
    for g in range(3):
        k=G==g;f=2*k.sum()/c[k].sum()  # per member mean
        out[:,k]*=f/2*2; out[3,k]*=f
    return out
for nm,s,f in (('fresh',p['fresh'],fr),('old',~p['fresh'],~fr)):
    q=OK&s;QQ=Qf(f)
    # group totals over the chosen pairs replaced by mean over all pairs in group
    for g in range(3):
        k=G==g;QQ[:,k]=QQ[:,k].mean(1,keepdims=True);QQ[3,k]/=1
    print(nm,'boost',[prof(g,np.where(q&(G==g))[0],c=1,Q=QQ)[2].round(2).tolist() for g in range(3)]);print('  alpha',np.round(alpha(q,Q=QQ),3),'by group',[np.round(alpha(q,groups=(g,),Q=QQ),2).tolist() for g in range(3)])
