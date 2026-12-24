import time; from model import *
torch.set_num_threads(1)
lib=wobble_lib();D_=load('near');x=np.array([.16,0,1.,1.3,.1,.1,.003,0,0]);E,ty=simulate(D_,x,FOOT['canonical'],np.random.default_rng(3),lib)
t=time.time();T=tables(E,lib);print('tab',time.time()-t); np.savez('tmpT.npz',u=E['u'],**T)
F=Fit(E,T,FOOT['canonical']);X=torch.tensor(x)
for nt in(1,2):
    torch.set_num_threads(nt)
    with torch.no_grad():
        t=time.time(); [F.per(X) for _ in range(5)]; print(nt,'eval',(time.time()-t)/5)
print(all(np.isfinite(v).all() for v in T.values()), [T['P'+k][:,4+6].mean((0,1)).round(3) for k in 'cfs'])
