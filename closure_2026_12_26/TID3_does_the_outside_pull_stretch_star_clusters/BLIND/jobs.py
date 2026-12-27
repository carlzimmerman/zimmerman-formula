M=['main:'+k for k in('N','N2','A','B','C','Q')]+['P:N','E:N']
S=['s%d%d:%s'%(s,h,k) for s in(1,2,3) for h in(0,1) for k in('N','N2','A','B','C')]
X=['%s:%s'%(t,k) for t in('mass-','mass+','strangers','prob') for k in('N','N2','A','B','C')]+['thin:'+k for k in('N2','A','B','C')]+['rest:N','fast:N','probP:N','probE:N']
for i in range(4): open('jobs_%d.txt'%i,'w').write(' '.join(M[i::4]+S[i::4]+X[i::4])+'\n')
print(len(M+S+X))
