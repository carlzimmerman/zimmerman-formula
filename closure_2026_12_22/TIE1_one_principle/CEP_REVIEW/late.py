"""How late are we? Share of our own region's entropy made after a given time; disc clock at the usual gas-use rate."""
import numpy as np, second as s
co=s.Cos(); T=s.T; R=s.convolve(lambda t:s.MD(np.maximum(co.zt(t),-.9999)),T)
l=s.tau(T,co.tL); w=np.maximum(np.minimum(l,s.TAU0*co.tL**(1/3)-l),0)**3*R*T; w/=w.sum()
for t in (5.8,8.8,10.8,13.8): print('made after %.1f Gyr: %.3f'%(t,w[T>t].sum()))
for n,N in (('one burst',51),('exponential',41),('t exp',26)): print('%-12s kappa for N = 1/0.017 = 59: %.2f (canonical)'%(n,.456*(59/N)**(4/3)))
