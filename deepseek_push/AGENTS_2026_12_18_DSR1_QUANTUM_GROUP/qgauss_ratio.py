#!/usr/bin/env python3
"""
q-Gaussian moment ratio r(q) = rms/mean for an isotropic d-dimensional
Tsallis q-Gaussian, exact via Beta functions.  r(1) = sqrt(3 pi/8) (Maxwellian).
Question: can a deformed (q != 1) measure reproduce the Maxwellian ratio exactly?
"""
from mpmath import mp, beta, gamma, sqrt, pi, mpf

mp.dps = 40

def ratio(q, d=3):
    q = mpf(q)
    if abs(q-1) < mpf('1e-30'):
        return sqrt(d*pi/8) if d == 3 else sqrt(2*gamma((d+1)/2)**2/(d*gamma(d/2)**2))
    if q < 1:
        s = 1-q
        b = 1/s + 1
        A0 = beta(d/2, b)
        A1 = (2/s)**mpf('0.5') * beta((d+1)/2, b)
        A2 = (2/s) * beta((d+2)/2, b)
    else:
        s = q-1
        # convergence needs 1/s > (d+2)/2 for the second moment
        if 1/s <= (d+2)/2:
            return float('inf')
        A0 = beta(d/2, 1/s - d/2)
        A1 = (2/s)**mpf('0.5') * beta((d+1)/2, 1/s - (d+1)/2)
        A2 = (2/s) * beta((d+2)/2, 1/s - (d+2)/2)
    return sqrt(A2/A0)/(A1/A0)

r1 = sqrt(3*pi/8)
print("r(1) =", r1)
for q in ['0.0','0.2','0.4','0.5','0.6','0.7','0.8','0.9','0.95','0.99','0.999',
          '1.0','1.001','1.01','1.05','1.1','1.2','1.3','1.39']:
    try:
        print(f"q={q:>6}  r={mp.nstr(ratio(q),18)}  r/r(1)={mp.nstr(ratio(q)/r1,12)}")
    except Exception as e:
        print(q, "ERR", e)

# exact value at the KMS quantum-group point q = exp(-2*pi) and q = exp(2*pi)
for label, q in [("exp(-2pi)", mp.e**(-2*pi)), ("exp(2pi)", mp.e**(2*pi))]:
    try:
        print(label, "q=", mp.nstr(q,12), " r=", mp.nstr(ratio(q),18), " r/r(1)=", mp.nstr(ratio(q)/r1,12))
    except Exception as e:
        print(label, "ERR", e)

# monotonicity check around q=1 (numerical derivative)
h = mpf('1e-6')
print("left slope  (r(1-h)-r(1))/h =", mp.nstr((ratio(1-h)-r1)/(-h),10))
print("right slope (r(1+h)-r(1))/h =", mp.nstr((ratio(1+h)-r1)/h,10))

# Solve r(q)=r(1) for q<1 and q>1 if a second root exists (should not)
from mpmath import findroot
for bracket in [(mpf('0.999'), mpf('1')), (mpf('1'), mpf('1.39'))]:
    pass
print("r(0.999) =", mp.nstr(ratio('0.999'),18))
print("r(1.39)  =", mp.nstr(ratio('1.39'),18))
