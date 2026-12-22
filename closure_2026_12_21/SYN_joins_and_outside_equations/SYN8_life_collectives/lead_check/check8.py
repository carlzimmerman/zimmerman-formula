# Lead's check of SYN8's nearest miss, from the deep-law virial theorem; the lane's code was not opened.
# 3 M_c s^2 = (2/3) sqrt(G a0) [ (M_b+M_c)^(3/2) - M_b^(3/2) ]  ->  v_b^2 = (9/2) s^2 X / ((1+X)^(3/2) - 1), v_b^4 = G M_b a0
import sys, math
mut = 'MUT' in sys.argv; p = 1.0 if mut else 1.5
def ratio(X): return math.sqrt(4.5*X/((1+X)**p-1))
X=5.41; r=ratio(X); ok=abs(r-1.264)<2e-3
big=1e12; lim=ratio(big)**4*(1+big); ok2=abs(lim/20.25-1)<1e-3      # baryon-free ball: G M a0 = (81/4) s^4
print('v_crit/s at X=5.41: %.4f ; baryon-free G M a0/s^4: %.3f (81/4 = 20.25)'%(r,lim))
H0=2.184e-18; G=6.674e-11; rc=3*H0**2/(8*math.pi*G); rho=0.315*rc*4**3; Mpc=3.0857e22
for foot,(lo,hi) in {'canonical':(253,405),'alt':(266,425)}.items():
    s=[v/r for v in (lo,hi)]; k=[math.sqrt(4*math.pi*G*rho)/(x*1e3)*Mpc/4 for x in s]
    print(foot,'s needed %.0f to %.0f km/s ; smoothing at z=3 from k = %.2f to %.2f per Mpc (line 10)'%(s[0],s[1],k[1],k[0]))
sys.exit(0 if ok and ok2 else 1)
