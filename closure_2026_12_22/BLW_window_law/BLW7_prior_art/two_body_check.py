# deep limit of the window energy, two point masses at separation d; units G a0 =1, W_M=(M/(pi R^5))*(3/4)/sqrt(M/R^2) (G=a0=1)
# W=(3/(4pi))*(2/3) M^{1.5}/R^4 = M^1.5/(2 pi R^4). U=-Int dR V: overlap volume times [ (m1+m2)^1.5 - m1^1.5 - m2^1.5 ] + const
from scipy.integrate import quad
from math import pi
def F(m1,m2,d):
    # dVlens/dd = -pi (R^2-d^2/4) for centres within R of both points
    I=quad(lambda s:(1/s**2-d*d/4)*s**4/(s*s),0,2/d)[0]  # R=1/s
    return ((m1+m2)**1.5-m1**1.5-m2**1.5)/(2*pi)*pi*I
for a in [(1,1e-7),(1,1),(1,.3),(5,2)]:
    m1,m2=a
    for d in (1,7): print(a,d,F(m1,m2,d)*d, 2/3*((m1+m2)**1.5-m1**1.5-m2**1.5))
