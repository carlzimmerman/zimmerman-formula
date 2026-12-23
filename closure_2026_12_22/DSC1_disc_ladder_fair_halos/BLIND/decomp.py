from lad import *
S=load_S();P=load_P();A=load_A(); a=budget(pd.concat([S,P,A],ignore_index=True)); a.to_pickle('base.pkl')
out={}
def terms(F,r):
    v=F.s2+r['sc'][F.idx]**2; res=F.y-F.X@r['th']; return res*res/v+np.log(v), res/np.sqrt(v), (r['th']**2/F.P**2).sum()
for foot in A0:
    L=Fit(a,mk('law',foot)); rl=L.fit(); tl,zl,pl=terms(L,rl); print('==',foot,'law prior',round(pl,1))
    for n in MODELS[1:]:
        H=Fit(a,mk(n,foot)); rh=H.fit(); th,zh,ph=terms(H,rh); d=th-tl
        o=np.argsort(-d); print(n,'G %.1f prior %.1f'%(rh['L']-rl['L'],ph-pl),{r:round(d[a.rung==r].sum(),1) for r in 'SPA'},'top5 sum',round(d[o[:5]].sum(),1),'top10',round(d[o[:10]].sum(),1),'median d %.2f'%np.median(d),'galaxies favour law %d of %d'%((d>0).sum(),len(d)))
        if foot=='canonical':
            print('   for law :',[(a.name[i],a.rung[i],round(d[i],1),round(zh[i],1),round(zl[i],1)) for i in o[:7]])
            print('   for halo:',[(a.name[i],a.rung[i],round(d[i],1),round(zh[i],1),round(zl[i],1)) for i in o[::-1][:5]])
        # each rung alone
        g={}
        for r in 'SPA':
            q=a[a.rung==r].reset_index(drop=True); g[r]=Fit(q,mk(n,foot)).fit()['L']-Fit(q,mk('law',foot)).fit()['L']
        for r in 'SPA':
            q=a[a.rung!=r].reset_index(drop=True); g['no'+r]=Fit(q,mk(n,foot)).fit()['L']-Fit(q,mk('law',foot)).fit()['L']
        print('   alone / left out:',{k:round(v,1) for k,v in g.items()}); out[foot+'_'+n]=g
json.dump(out,open('decomp.json','w'),default=float)
# overlap P with SPARC
sp=set(x.upper().replace(' ','') for x in load_S(3,0,90).name)
print('P also in SPARC:',[ (r.name,r.alt2) for r in P.itertuples() if str(r.alt2).upper() in sp or re.sub(r'^([A-Z]+)0*',r'\g<1>',str(r.alt2)) in set(re.sub(r'^([A-Z]+)0*',r'\g<1>',x) for x in sp)])
