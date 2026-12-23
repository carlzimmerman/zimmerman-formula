"""the one reading of alpha, with its rows"""
import json, hashlib; from alpha import *
for l in open(HERE+'/frozen_code.sha'): h,n=l.split(); assert hashlib.sha256(open(HERE+'/'+n,'rb').read()).hexdigest()==h,n
np.set_printoptions(precision=2,suppress=True,linewidth=170); p,L,f,q=load(); ra=p['ra'][:,0]; N=len(L.G); u=np.ones(N); out={}
main=L.setup().alpha(); jk,bs=L.errors(ra); st=max(jk,bs)
print('alpha %.4f jackknife %.4f bootstrap %.4f'%(main,jk,bs)); y,v=L.profile(2,u); yx,_=L.profile(3,u)
D=lambda a:a[:,:11]
print('chi2 of (y - alpha T) %.1f for 32'%(D((y-main*L.T)**2/v)).sum())
for g in range(3): print(GN[g],'y    ',y[g],'\n     error',v[g]**.5,'\n     model',L.T[g],'\n     cross',yx[g])
W=L.w.copy(); g=[(0,3),(3,6),(6,9),(9,10),(10,11)]
for a,b in g: k=slice(a,b); print('rings %d to %d kpc: ratio %.2f +- %.2f'%(EDGE[a],EDGE[b],(W*y)[:,k].sum()/(W*L.T)[:,k].sum(),(W*L.T)[:,k].sum()**-.5))
def row(name,**k):
    L.setup(**k); a=L.alpha(); e=max(L.errors(ra,2,300)); out[name]=(a,e,int(L.sel.sum())); print('%-34s %.3f +- %.3f  pairs %d'%(name,a,e,L.sel.sum())); return a
row('main'); row('two far bins only',bins=(2,3)); row('sources behind z + 0.3',gap=.3); nb=row('no extra-source step',boost=False)
bx=row('box redshifts',s_nz=strength(L.Z,nz(True))); row('own-mass recipe',rec=3); r1=row('concentration 9',rec=1); r2=row('hosts only',rec=2); row('model weighted by lensing weight',lensw=True)
for g in range(3): row(GN[g],sel=L.G==g)
no=(ra>=95)&(ra<285); row('north',sel=no); row('south',sel=~no); row('both red',sel=L.red,red=True); row('not both red',sel=~L.red,red=False)
row('rings within 250 kpc',rings=range(9)); row('rings beyond 160 kpc',rings=range(6,11)); row('pair distance below 200 kpc',sel=L.r<200); row('pair distance above 200 kpc',sel=L.r>=200)
md=np.median(L.l); row('light half',sel=L.l<md); row('heavy half',sel=L.l>=md); L.setup(); print('cross, main %.3f'%L.alpha(3))
t=dict(stat=st,cal=.03*main,recipes=(max(main,r1,r2)-min(main,r1,r2))/2,extra=abs(main-nb)/2,box=abs(main-bx)/2); tot=sum(x*x for x in t.values())**.5
print('error parts',{k:round(float(x),4) for k,x in t.items()}); print('ALPHA = %.3f +- %.3f (statistical) +- %.3f (total)'%(main,st,tot))
json.dump(dict(alpha=float(main),stat=float(st),total=float(tot),parts={k:float(x) for k,x in t.items()},rows=out),open(HERE+'/result.json','w'),indent=1,default=float)
