"""Attack (d): can the Galactic field change the monopole pull at Saturn? beta ~ a^k for a >> 1 (|k| < 1/2 keeps V -> a).
Same solve as blind_solver.py, with the l = 0 flux of w set to zero exactly (div w = 0) so that the monopole is not a difference of large numbers."""
from blind_solver import *
a0=9.3603e-11; n=newt(1.778e-10/a0,nu_simple); rs=9.5826*AU/np.sqrt(GM/a0); L=6
def tail(k,Nr,Nm=96):
    x=np.linspace(np.log(rs)-5,7,Nr); r=np.exp(x); R=r[:,None]; m,wt=leggauss(Nm); st=np.sqrt(1-m*m); h=x[1]-x[0]
    ar=1/R**2-n*m; at=n*st*np.ones_like(R); s=ar**2+at**2; b=(1+s)**(k/2); bs=k/2*(1+s)**(k/2-1)
    S=bs*(ar*(-4/R**5+4*n*m/R**3)+at*2*n*st/R**3); P=np.zeros((L+2,Nm)); P[0]=1; P[1]=m
    for l in range(1,L+1): P[l+1]=((2*l+1)*m*P[l]-l*P[l-1])/(l+1)
    P=P[:L+1]; dP=np.zeros_like(P)
    for l in range(1,L+1): dP[l]=-l*(P[l-1]-m*P[l])/st
    l=np.arange(L+1); f=(S*wt)@P.T*(2*l+1)/2*R**2; In=np.zeros_like(f); Ou=np.zeros_like(f); e1=np.exp(-(l+1)*h); e2=np.exp(-l*h)
    for i in range(1,Nr): In[i]=e1*In[i-1]+.5*h*(f[i]+e1*f[i-1])
    for i in range(Nr-2,-1,-1): Ou[i]=e2*Ou[i+1]+.5*h*(f[i]+e2*f[i+1])
    c=-(In+Ou)/(2*l+1); dc=((l+1)*In-l*Ou)/(2*l+1)/R; bn=(1+n*n)**(k/2); c[:,1]-=bn*n*r; dc[:,1]-=bn*n; dc[:,0]=0
    V0=(b*ar)@wt/2
    wr=dc@P-(b*ar-V0[:,None]); wth=(c/R)@dP-b*at; aw=ar*wr+at*wth; Er=-(b*wr+2*bs*aw*ar)
    i=np.argmin(abs(r-rs)); return Er[i]@wt/2,1.5*(Er[i]*m)@wt
line=6.9e-15/a0; print("Saturn at %.2e r_M, n r^2 %.1e; line %.1e a0; the law leaves +1 a0, so a rescue needs monopole -1/C^2 or, with sigma = -1, +1/C^2"%(rs,n*rs*rs,line))
for k in (-1.,-.5,-.25,.1,.25,.4,.5):
    A=tail(k,4000); B=tail(k,8000)
    print("k %+.2f monopole %+.3e (half grid %+.3e)  l=1 radial %+.3e (%+.3e) = %.1e lines  |monopole/l=1| %.1e"%(k,B[0],A[0],B[1],A[1],abs(B[1])/line,abs(B[0]/B[1])))
