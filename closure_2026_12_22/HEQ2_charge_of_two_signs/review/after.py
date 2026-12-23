"""After opening the page: growth when the two signs are free to move apart (T3 moves them as one). Page's own set-up: 1/6.41, z 1100 to 1."""
import numpy as np
e=1/6.41;C=1-e;G=1101/2
s=lambda m:-.25+np.sqrt(.0625+1.5*m)
def lock(f): return max(np.linalg.eigvals(np.array([[e,C],[e,C*(1-f*f)]])).real)
def free(f,n=1.):
    a,b=(1+f/n)/2,(1-f/n)/2   # f = mean charge per mass, charges +-n
    M=np.array([[e,C*a,C*b],[e,C*a*(1-n*n),C*b*(1+n*n)],[e,C*a*(1+n*n),C*b*(1-n*n)]])
    w,v=np.linalg.eig(M);i=np.argmax(w.real);x=v[:,i].real;return w[i].real,n*(a*x[1]-b*x[2])/(a*x[1]+b*x[2])
print("f | locked gain, behind | free signs gain, behind | share of the matter that gathers first")
for f in(0,.1,.3,.5,.7,.9,.95,.99,.995,.999,1):
    l,c=free(f);print(f,"| %.0f %.2f | %.0f %.2f | %.2f"%(G**s(lock(f)),G**(1-s(lock(f))),G**s(l),G**(1-s(l)),c))
print("charges +-2, mean 1: free gain %.0f, share gathered %.2f; locked %.0f"%(G**s(free(1,2)[0]),free(1,2)[1],G**s(lock(1))))
r=np.random.default_rng(1);bad=0
for _ in range(20000):
    N=r.integers(2,7);p=r.dirichlet(np.ones(N));n=r.normal(size=(N,3))+r.normal(size=3)*r.uniform(0,4);n/=np.linalg.norm(n,axis=1)[:,None]
    f2=((p@n)**2).sum();L=np.linalg.eigvalsh(np.sqrt(np.outer(p,p))*(1-n@n.T))[-1];bad+=not(1-f2-1e-9<=L<=np.sqrt(1-f2)+1e-9)
print("inner directions, cold alone: rate outside [1-f^2, sqrt(1-f^2)] in",bad,"of 20000 random mixes")
print("ordinary pull left at share f over the law's, at pull g/a0:")
for f in(.95,.99,.995,.999):print(f,[round((g-g/(f*(f+g)))/(g*g/(1+g)),3) for g in(.01,.03,.1,.3,1)])
