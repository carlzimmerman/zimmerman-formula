import slab1d as S
for N in (600,1000,1800): print(N,S.run(1.0,'phi',1.4,N=N),flush=True)
