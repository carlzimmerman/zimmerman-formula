import time; from lik import *
S=sparc(); m1=dict(k='law',a=-10.); m2=dict(k='halo',rel='moster13'); m3=dict(k='halo',rel='moster13',dc=1)
for m in(m1,m2,m3):
    t=time.time(); L=[lnZ(s,m,.05) for s in S]; dt=time.time()-t; d=[np.subtract(*is_check(s,m,.05,3000)[::-1]) for s in S[::6]]
    print(m,round(sum(L),1),'s %.1f'%dt,'IS-Laplace mean %.3f sd %.3f max %.2f'%(np.mean(d),np.std(d),np.max(np.abs(d))),flush=True)
