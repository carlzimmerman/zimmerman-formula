from attack import *
for nm,s in (('fresh',p['fresh']),('old',~p['fresh'])):
    q=OK&s;print(nm,np.bincount(G[q]),'alpha',np.round(alpha(q),3),'alpha_x',np.round(alpha(q,c=1),3),'by group',[np.round(alpha(q,groups=(g,)),2).tolist() for g in range(3)])
    print('   boost all groups',[prof(g,np.where(q&(G==g))[0],c=1)[2][3:].mean().round(3) for g in range(3)])
W=alpha(OK,retw=True)[2]
v=[]
for i in range(20): q=OK&(patch==i);v.append((q.sum(),*np.round(alpha(q,idx=np.arange(n),weights=W),2)))
v=np.array(v);print(v.tolist());ww=1/v[:,2]**2;m_=(ww*v[:,1]).sum()/ww.sum();print('patches: mean',m_.round(3),'chi2/19',(ww*(v[:,1]-m_)**2).sum().round(1))
print('ring row to 268 kpc',np.round(alpha(OK,rings=range(7)),3))
print('members separately (heavier, lighter) not needed')
