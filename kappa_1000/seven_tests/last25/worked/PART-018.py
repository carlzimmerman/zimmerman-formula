import os; os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from scipy.integrate import quad
pi=np.pi; k=lambda s:np.sqrt(4*pi/s); Nc=1
print("constant left by one heavy doublet (Nc=1), two ways, for three masses")
for M in (1.,10.,1e4):
    # way 1: difference of the spectral functions, S = (1/3pi) Int ds/s [R_V-R_A]
    s0=4*M*M; h=lambda y:(lambda b:Nc/2*(b*(3-b*b)/2-b**3))(np.sqrt(1-y))/y   # y=s0/s
    S1=quad(h,0,1)[0]/(3*pi)
    # way 2: Feynman parameter, Pi_VV-Pi_AA = -(Nc/2)(M^2/2pi^2) Int ln(M^2 - x(1-x)q2)
    P=lambda q2:-(Nc/2)*M*M/(2*pi**2)*quad(lambda x:np.log1p(-x*(1-x)*q2/M**2),0,1)[0]
    d=1e-3*M*M; S2=4*pi*(P(d)-P(-d))/(2*d)
    print("  M=%g: %.6f  %.6f   1/(6 pi)=%.6f"%(M,S1,S2,1/(6*pi)))
A=8*Nc/(64*pi**2)
print("vacuum energy of the same doublet: -A M^4 ln M^2, A = 8 Nc/(64 pi^2) = %.6f = Nc/(8 pi^2)"%A)
print("ratios of the two, and the kappa each would name (canonical / alt); Nc and pi^2 drop out of the first four")
c1=1/(24*pi**2); c2=1/(96*pi**2)
for nm,s in (("A / slope of the difference (1/24 pi^2)",A/c1),("its inverse",c1/A),("A / coefficient in the action, S/16 pi",A/c2),("its inverse",c2/A),("A / S itself",A/(1/(6*pi))),("S itself / A",1/(6*pi)/A)):
    print("  %-42s s=%.4f kappa=%.3f / %.3f"%(nm,s,k(s),k(s)/1.21))
print("empty space without the charge's field: V(M)= -A M^4 ln M^2 ->", " ".join("%.1e"%(-A*M**4*np.log(M*M)) for M in (1e-1,1e-2,1e-3)))
for sg,nm in ((1,"bosons in the loop"),(-1,"fermions in the loop")):
    x=np.linspace(0,3,300001)[1:]; V=sg*A*x**4*(np.log(x*x)-.5)
    i=V.argmin(); print("  V=%+dA f^4(ln f^2 - 1/2), %s: lowest value on 0..3 is %.5f at f=%.3f; at f=1 V=%.5f"%(sg,nm,V[i],x[i],sg*A*(-.5)))
print("scale route, E_c = M^2/e, |V|=A M^4/2: s = e^2/(16 pi^2), kappa = %.2f / %.2f over e"%(k(1/(16*pi**2)),k(1/(16*pi**2))/1.21))
print("\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.")
